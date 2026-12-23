"""Check the README and field notes against the distributed tables with Python 3.8+."""
import csv
import json
import math
from pathlib import Path
from statistics import median, quantiles, stdev

DATA = Path(__file__).resolve().parents[1] / "docs" / "evidence"


def records(filename):
    with (DATA / filename).open(newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)


def check(test, message):
    if not test:
        raise ValueError(message)


def profile():
    samples = list(records("rf-section.csv"))
    check(len(samples) == 1001, "Missing survey samples")
    for i, row in enumerate(samples):
        check(float(row["distance_km"]) == i / 100, "Unexpected survey distance")
    high, low = (float(samples[i]["anomaly_nt"]) for i in (301, 340))
    check(600 < high-low < 603, "Survey profile changed")
    print(f"Survey profile from 3.01 to 3.40 km   {high-low:.1f} nT drop")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def calibrated(v, baseline, model):
    offset = [x-b for x, b in zip(v, baseline["offset_ut"])]
    w = [dot(row, offset) for row in baseline["matrix"]]
    norm = math.sqrt(dot(w, w))
    x, y, z = (k/norm for k in w)
    features = [x, y, z, 40*(x*x-z*z), 40*(y*y-z*z), 80*x*y, 80*x*z, 80*y*z]
    centred = [a-b for a, b in zip(features, model["reference_feature_mean"])]
    return math.sqrt(dot(v, v))*1000, norm*1000, norm*1000-dot(centred, model["coefficients"])


def flights():
    package = json.loads((DATA / "flight47-calibration-package.json").read_text())
    groups = {19.65: [], 55.05: []}
    for row in records("rf-readings.csv"):
        xyz = [float(row[k]) for k in ("bx_ut", "by_ut", "bz_ut")]
        values = calibrated(xyz, package["baseline_38"], package["selected_residual_47"])
        for v, label in zip(values, ("raw_total_nt", "static_nt", "final_nt")):
            check(abs(v-float(row[label])) < 2e-6, f"Calibration differs in {label}")
        groups[float(row["pass_s"])].append(values)
    print("\nMeasured SD (nT)             Raw      First       Both")
    for duration, count, expected in [(19.65, 828, [229.2, 56.1, 25.4]),
                                      (55.05, 2329, [840.0, 22.8, 21.9])]:
        values = groups[duration]
        check(len(values) == count, "Missing sensor samples")
        spreads = [round(stdev(v), 1) for v in zip(*values)]
        check(spreads == expected, "The sensor table no longer matches the README")
        print(f"{duration:5.2f} s ({count:4d} pairs)  " + "".join(f"{v:10.1f}" for v in spreads))


def simulation():
    columns = ("dr_m", "reference_m", "short_passes_m", "moving_pass_m")
    ends, pairs = {}, set()
    for row in records("rf-drift-trials.csv"):
        route = int(row["route"][1:])
        km = float(row["km"])
        check(0 <= route < 100 and int(row["seed"]) == 121000+route, "Unexpected route")
        check(0 <= km <= 10 and round(km, 1) == km, "Unexpected distance")
        check((route, km) not in pairs, "Duplicate observation")
        pairs.add((route, km))
        values = [float(row[k]) for k in columns]
        check(all(math.isfinite(x) and x >= 0 for x in values), "Invalid error")
        if km == 10:
            ends[route] = values
    check(len(pairs) == 10100 and len(ends) == 100, "Incomplete route pairs")
    print("\nSimulated error at 10 km     Median      Improved")
    for i, (name, metres, better) in enumerate([
            ("Motion alone", 327, 0), ("Reference model", 21, 100),
            ("Short passes", 49, 93), ("Moving pass stress", 675, 23)]):
        m = round(median(r[i] for r in ends.values()))
        wins = sum(r[i] < r[0] for r in ends.values())
        check((m, wins) == (metres, better), f"Endpoint summary changed for {name}")
        comparison = f"{wins}/100" if i else "baseline"
        print(f"{name:<26}{m:7d} m    {comparison:>10}")


def expect(label, actual, expected):
    check(actual == expected, f"{label}: expected {expected}, got {actual}")


def repeatability():
    ground = [float(r["second_nT"]) - float(r["first_nT"]) for r in records("ppm-repeats.csv")]
    runs = sorted(records("ppm-simulation.csv"), key=lambda r: int(r["run"]))
    check([int(r["run"]) for r in runs] == list(range(1, 257)), "Expected consecutive runs 1–256")
    errors = [float(r["lite_error_nT"]) for r in runs]
    simulated = [b - a for a, b in zip(errors[::2], errors[1::2])]
    print("\nPPM-Lite repeatability (pooled within-pair SD)")
    for name, differences, expected in [("Stationary simulation", simulated, (128, 0.441)),
                                        ("Ground measurements", ground, (5, 0.321))]:
        n = len(differences)
        sd = math.sqrt(sum(d*d for d in differences) / (2*n))
        expect(name, (n, round(sd, 3)), expected)
        print(f"{name:<24} {n:3d} pairs   {sd:.3f} nT")


def timing():
    # ppm-speed.csv contains the constant-noise decimation test, not the design sweep.
    rows = [r for r in records("ppm-speed.csv") if float(r["speed"]) == 15]
    periods = [4.6, 1.0, 0.2]
    expect("Spacing at 15 m/s", [round(15*t, 1) for t in periods], [69, 15, 3])
    print("\n15 m/s, fixed 25 nT    Median error (m) at 4.6, 1.0, 0.2 s intervals")
    for method, horizon, expected in [("Plan", "10 km", [101, 85, 79]),
                                       ("VIO", "10 km", [54, 41, 42]),
                                       ("INS", "60 s", [192, 182, 172]),
                                       ("INS-no-tilt", "60 s", [102, 98, 102])]:
        group = sorted((r for r in rows if r["method"] == method),
                       key=lambda r: float(r["period_s"]), reverse=True)
        expect(method, [float(r["period_s"]) for r in group], periods)
        check(all(r["horizon"] == horizon and int(r["n"]) == 500 for r in group),
              f"Wrong horizon or count for {method}")
        errors = [round(float(r["median_m"])) for r in group]
        expect(method, errors, expected)
        print(f"{method:<14} {horizon:<8} " + " ".join(f"{e:6d}" for e in errors))


def terrace():
    rows = list(records("terrace-height.csv"))
    print("\nTerrace, median within-second SD near 1 m and 3 m")
    for flight, expected in [(41, [(35, 146.3), (115, 25.6)]),
                             (42, [(24, 92.5), (81, 26.3)]),
                             (43, [(61, 49.6), (11, 27.1)])]:
        bands = []
        for h in (1, 3):
            values = [float(r["sd_nt"]) for r in rows if int(r["flight"]) == flight
                      and h - 0.5 < float(r["clearance_m"]) <= h + 0.5]
            bands.append((len(values), round(median(values), 1)))
        expect(f"Terrace flight {flight}", bands, expected)
        print(f"Flight {flight}    " + "    ".join(f"{s:5.1f} nT ({n:3d} s)" for n, s in bands))


def terrace_climbs():
    rows = list(records("terrace-climbs.csv"))
    expect("Unique terrace seconds", len({(r["flight"], r["start_s"]) for r in rows}), 258)
    expect("Terrace sensor pairs", sum(int(r["n"]) for r in rows), 10942)
    print("\nTerrace climbs, mean and SD across one-second averages (nT)")
    edges = [.5, 3, 6, 10, 15, 20, 25, 30]
    for flight, counts, rise, low, high in [
        (48, [22, 52, 22, 26, 22, 32, 0], 668.6, 447.7, 19.8),
        (49, [16, 9, 9, 10, 9, 12, 17], 665.1, 423.3, 25.4),
    ]:
        values = [(float(r["clearance_m"]), float(r["mean_nt"]))
                  for r in rows if int(r["flight"]) == flight]
        bands = [[v for h, v in values if a <= h < b] for a, b in zip(edges, edges[1:])]
        expect(f"Flight {flight} seconds per band", list(map(len, bands)), counts)
        delta = sum(bands[5])/counts[5] - sum(bands[1])/counts[1]
        expect(f"Flight {flight} rise and spread",
               [round(z, 1) for z in (delta, stdev(bands[0]), stdev(bands[5]))],
               [rise, low, high])
        print(f"Flight {flight}    " + "    ".join(
            f"{sum(x)/len(x):.1f} ± {stdev(x):.1f}" for x in bands if x))


def percentile(values, p):
    # Linear interpolation between observations, including both sample extremes.
    return quantiles(values, n=100, method="inclusive")[p-1]


def inertial_drift():
    rows = list(records("inertial-windows.csv"))
    print("\nInertial replay vs GPS          Median       P90")
    for sec, expected in [(10, (73, 2.81, 6.73)), (30, (61, 42.31, 72.63)),
                          (60, (43, 254.16, 451.28))]:
        values = [float(r["error_vs_gps_m"]) for r in rows if int(r["horizon_s"]) == sec]
        mid, high = median(values), percentile(values, 90)
        expect(f"Drift at {sec} s", (len(values), round(mid, 2), round(high, 2)), expected)
        print(f"{sec} s ({len(values)} windows)         {mid:8.2f} m  {high:8.2f} m")


def paired_vio():
    rows = list(records("ppm-20km-flights.csv"))
    pairs = {(int(r["route"]), int(r["draw"])) for r in rows}
    check(len(rows) == 500 and pairs == {(i, j) for i in range(100) for j in range(5)},
          "Expected 100 routes with five paired draws each")
    print("\n500 paired replays      Median at 10 km, 20 km and final P95 (m)")
    for method, label, expected in [("VIO_none", "VIO", (70.5, 149.1, 304.5)),
                                    ("VIO_T", "VIO + PPM", (39.6, 40.7, 194.9))]:
        half = [float(r[method + "_10km_m"]) for r in rows]
        end = [float(r[method + "_20km_m"]) for r in rows]
        stats = tuple(round(x, 1) for x in (median(half), median(end), percentile(end, 95)))
        expect(method, stats, expected)
        print(f"{label:<22}" + "".join(f"{x:9.1f}" for x in stats))
    changes = [float(r["VIO_T_20km_m"]) - float(r["VIO_none_20km_m"]) for r in rows]
    better, worse = sum(x < 0 for x in changes), sum(x > 0 for x in changes)
    expect("Adding PPM to VIO", (better, worse), (438, 62))
    print(f"Adding PPM improved {better} endpoints and worsened {worse}.")


def locks():
    # Match by route and disturbance draw. Count flagged flights, not flagged seconds.
    data, stress = {}, {}
    for row in records("lock-flights.csv"):
        if row["scenario"] == "base":
            group = data.setdefault(row["method"], {})
        elif row["scenario"] == "aircraft" and row["method"] == "Plan_IMU_PPM":
            group = stress
        else:
            continue
        key = int(row["route"]), int(row["draw"])
        check(key not in group, f"Repeated flight {key} for {row['method']}")
        group[key] = float(row["end_m"]), int(row["false_lock"])
    pairs = {(route, draw) for route in range(100, 181) for draw in range(5)}
    print("\n405 matched replays        Median       P95     Over 500 m")
    for method, expected in [("Plan_IMU", (229.3, 607.1, 48)), ("Plan_PPM", (70.7, 545.3, 24)),
                             ("Plan_IMU_PPM", (54.8, 300.8, 10)), ("VIO", (151.3, 313.1, 0)),
                             ("Plan_VIO", (134.1, 332.7, 0)), ("Plan_VIO_PPM", (36.1, 141.6, 2))]:
        check(data[method].keys() == pairs, f"Unmatched flights for {method}")
        ends = [e for e, _ in data[method].values()]
        mid, high, large = median(ends), percentile(ends, 95), sum(e > 500 for e in ends)
        expect(method, (round(mid, 1), round(high, 1), large), expected)
        print(f"{method.replace('_', ' + '):<23} {mid:8.1f} m {high:8.1f} m {large:9d}")
    mag = data["Plan_IMU_PPM"]
    wins = sum(mag[k][0] < data["Plan_VIO"][k][0] for k in pairs)
    flagged = [e for e, flag in mag.values() if flag]
    close = sum(e <= 200 for e in flagged)
    expect("Plan + IMU + PPM", (wins, len(flagged), close), (299, 84, 56))
    print(f"Beat plan + VIO on {wins}/405. Of {len(flagged)} flagged flights, {close} ended within 200 m.")

    contrast = sorted(records("lock-route-contrast.csv"), key=lambda r: float(r["contrast_nt"]))
    routes = [int(r["route"]) for r in contrast]
    check(sorted(routes) == list(range(100, 181)), "Expected a contrast for each of the 81 routes")
    flags = [sum(mag[i, j][1] for i in routes[start:start+27] for j in range(5))
             for start in (0, 27, 54)]
    expect("Flags by increasing route contrast", flags, [44, 27, 13])
    print(f"Flags per 135 flights by increasing route contrast   {flags}")
    check(stress.keys() == pairs, "Unmatched aircraft interference runs")
    stress_flags = sum(flag for _, flag in stress.values())
    expect("Four times the aircraft field", stress_flags, 287)
    print(f"Quadrupling the aircraft field raised the count to {stress_flags}/405.")


def reconstruction():
    rows = list(records("reconstruction-tile_table_test.csv"))
    print("\nHalf the GSI tiles hidden    RMS error (nT) for 1.6 km and 3.2 km tiles")
    for model, label, expected in [("flat", "Mean fill", [126.4, 127.7]),
                                   ("gauss", "Gaussian", [75.4, 99.4]), ("G", "U-Net", [79.1, 103.6])]:
        table = {float(r["tile_km"]): float(r["rms_error_200m_nT"]) for r in rows
                 if r["predictor"] == model and float(r["fraction"]) == 0.5}
        errors = [round(table[km], 1) for km in (1.6, 3.2)]
        expect(label, errors, expected)
        print(f"{label:<28}" + "".join(f"{e:10.1f}" for e in errors))


if __name__ == "__main__":
    profile()
    repeatability()
    flights()
    terrace()
    terrace_climbs()
    inertial_drift()
    simulation()
    timing()
    paired_vio()
    locks()
    reconstruction()
    print("\nThis checks the saved comparisons. It does not rerun the simulator.")
