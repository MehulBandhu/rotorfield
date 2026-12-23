from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
E = ROOT / "docs/evidence"
F = ROOT / "survey_reference/explorer/demo/f450_return_study"


def save(frame, name):
    frame.to_csv(E / (name + ".csv"), index=False, float_format="%.9g")


def flight_data(terrace):
    data = pd.read_csv(terrace).iloc[:56].copy()
    data.insert(0, "row", data.index + 1)
    data["x_m"], data["y_m"] = data.index // 7, data.index % 7
    save(data[["row", "x_m", "y_m", "field_nT", "freq_Hz", "snr", "ok", "t_decay_ms"]], "terrace-grid")
    ref = pd.read_csv(E / "flight47-heldout-metrics.csv").set_index("flight")
    traces = []
    for flight, row in ref.iterrows():
        a = pd.read_csv(ROOT / f"studies/interference_study/flights_0044_0047/results/flight_{flight}_candidate_series.csv")
        a = a.loc[a.evaluation_mask & (a.height_m >= 10), ["t", "height_m", "ellipsoid38", "residual_TL_static47"]].copy()
        assert np.allclose(a.t.diff().dropna(), 0.05)
        np.testing.assert_allclose([a.ellipsoid38.std(), a.residual_TL_static47.std(), len(a)/20], row.values)
        a.insert(0, "flight", flight)
        traces.append(a)
    save(pd.concat(traces), "flight-tl-traces")
    a = pd.read_csv(F.parent / "f450_motion_evidence/results/replay_windows.csv")
    a = a[a.model == "warm_start_5s"]
    save(a[["flight", "segment", "start_fc_s", "horizon_s", "error_vs_gps_m"]], "inertial-windows")


def simulations():
    study = ROOT / "studies/short_flight_study"
    ref = pd.read_csv(study / "results/known_start_by_length.csv")
    main = pd.read_csv(study / "results/main.csv")
    main = main[main.prior == "known_start"]
    assert len(main) == main.route.nunique() == 180
    pairs = []
    for r in main.itertuples():
        with np.load(study / f"traces/{r.route}_nominal_known_start.npz") as trial:
            a = pd.DataFrame(trial["trace"], columns=trial["columns"])
        dr = np.hypot(a.true_x - a.dr_x, a.true_y - a.dr_y)
        mag = np.hypot(a.true_x - a.est_x, a.true_y - a.est_y)
        np.testing.assert_allclose([dr.iloc[-1], mag.iloc[-1]], [r.dead_reckoning_endpoint_m, r.endpoint_m])
        pairs.append(pd.DataFrame(dict(route=r.route, length_m=r.length_m, t_s=a.t,
                                       travelled_m=a.distance, inertial_m=dr, aided_m=mag)))
    frames = pd.concat(pairs)
    ends = frames.groupby("route").last().reset_index()
    np.testing.assert_allclose(ends.groupby("length_m")[["inertial_m","aided_m"]].median(), ref[["imu_only_m","magnetic_m"]])
    save(ends, "gsi-endpoints")
    by_time = frames[frames.length_m == 5000].groupby("t_s")
    med = by_time[["inertial_m", "aided_m", "travelled_m"]].median()
    med["routes"] = by_time.size()
    save(med[med.routes == 30].reset_index(), "gsi-through-time")

    source = F / "plan_matching_results"
    ref = pd.read_csv(source / "comparison.csv")
    rows = []
    for (radius, case), table in ref.groupby(["radius_m", "scenario"], sort=False):
        with np.load(source / f"{radius}_{case.replace(' ', '_')}.npz") as a:
            last = a["active"].sum(axis=0) - 1
            t = np.arange(len(a["active"]))[:, None]
            mask = a["active"] & (t >= 60) & (t <= last * 0.9)
            errors = np.linalg.norm(a["estimates"] - a["truth"][None], axis=-1)
            errors[~np.isfinite(errors)] = np.inf
            for i, (method, err, conf) in enumerate(zip(table.itertuples(), errors, a["confidence"], strict=True)):
                claims = mask & conf
                trials = [np.median(e[m]) for e, m in zip(err.T, mask.T)]
                metrics = [np.median(trials), 100*(err[mask] <= 50).mean(),
                           np.median(err[last, np.arange(len(last))]),
                           100*(err[claims] > 50).mean() if claims.any() else np.nan]
                np.testing.assert_allclose(metrics, [method.median_enroute_error_m, method.fixes_within_50_pct,
                                           method.median_endpoint_error_m, method.false_certified_pct])
                if i == 0:
                    baseline = np.array(trials)
                assert (np.array(trials) < baseline).sum() == method.paired_median_better_than_plan_count
                rows.extend([radius, case, j, method.method, v] for j, v in enumerate(trials))
    save(ref, "gsi-plan-comparison")
    save(pd.DataFrame(rows, columns=["radius_m", "scenario", "trial", "method", "median_error_m"]), "gsi-plan-pairs")
    save(pd.read_csv(F / "results/mission_summary.csv"), "gsi-closed-loop")
    save(pd.read_csv(ROOT / "studies/fixed_wing_survey/summary.csv"), "fixed-wing-survey")


def long_routes(archive):
    frames = []
    for tag, label in [("final", "airspeed"), ("set2", "ground speed")]:
        ref = pd.read_csv(archive / f"stats_{tag}.csv")
        group = ref[ref["set"] == "100 new random routes"]
        records = pd.DataFrame([json.loads(f.read_text()) for f in sorted((archive / "runs" / f"stats_{tag}").glob("random2_*.json"))])
        assert len(records) == records.seed.nunique() == 100
        for km in (10, 25, 50):
            d = records[["seed", "index", "route", "lost_lock", "excursion_200"]].copy()
            d["km"], d["motion"] = km, label
            for suffix, side in [("dr", "dead reckoning"), ("mag", "magnetic")]:
                values = records[f"{suffix}_{km}"]*1000
                check = group[(group.km == km) & (group.side == side)].iloc[0]
                np.testing.assert_allclose(values.quantile([.5,.95]), [check.median_m, check.p95_m], atol=.051)
                d[suffix + "_m"] = values
            assert d.lost_lock.mean() == check.lost_lock and d.excursion_200.mean() == check.excursion_200
            frames.append(d)
    a = pd.concat(frames)
    assert (a.groupby(["seed", "km"]).route.nunique() == 1).all()
    save(a, "gsi-long-routes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("terrace_csv", type=Path)
    parser.add_argument("presentation_archive", type=Path)
    args = parser.parse_args()
    long_routes(args.presentation_archive)
    flight_data(args.terrace_csv)
    simulations()
