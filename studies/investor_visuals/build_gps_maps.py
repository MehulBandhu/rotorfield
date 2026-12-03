from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.spatial.distance import cdist
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, ScalarFormatter

ROOT = Path(__file__).resolve().parents[2]
RAW, TL = "#b76532", "#17678c"


def interpolate(points, values, gx, gy):
    queries = np.column_stack([gx.ravel(), gy.ravel()])
    weights = 1 / (cdist(queries, points, metric="sqeuclidean") + 1)
    field = (weights @ values) / weights.sum(axis=1)
    assert np.isfinite(field).all()
    assert field.min() >= values.min() - 1e-8 and field.max() <= values.max() + 1e-8
    return field.reshape(gx.shape)


def site_map(sites):
    transform = Transformer.from_crs(4326, 32643, always_xy=True)
    x, y = transform.transform(sites.longitude.to_numpy(), sites.latitude.to_numpy())
    points = np.column_stack([x, y])
    center = (points.min(axis=0) + points.max(axis=0)) / 2
    low, high = center - 1000, center + 1000
    assert (points >= low).all() and (points <= high).all()
    good = sites.qualifies.to_numpy()
    assert good.sum() == 3
    gx, gy = np.meshgrid(np.linspace(low[0], high[0], 500), np.linspace(low[1], high[1], 500))
    values = sites.tl_mean_nt.to_numpy()
    field = interpolate(points, values, gx, gy)
    fig, ax = plt.subplots(figsize=(10, 11.6), facecolor="#fbfcfb")
    fig.subplots_adjust(left=.11, right=.95, top=.86, bottom=.17)
    ax.set_title("Four flight sites · 2 × 2 km", loc="left", fontsize=22, pad=42)
    ax.text(0, 1.035, "Average corrected field in each selected high-altitude interval", transform=ax.transAxes, fontsize=10.5)
    mesh = ax.pcolormesh((gx-center[0])/1000, (gy-center[1])/1000, field,
                         cmap="RdBu_r", norm=Normalize(values.min(), values.max()), shading="auto")
    local = (points - center) / 1000
    outline = np.vstack([local, local[0]])
    ax.plot(outline[:, 0], outline[:, 1], color="#3c5260", ls=(0, (4, 4)), lw=.9, alpha=.7)
    ax.scatter(local[good, 0], local[good, 1], c=values[good], cmap="RdBu_r", norm=mesh.norm,
               s=110, edgecolors="white", linewidths=2, zorder=4)
    ax.scatter(local[~good, 0], local[~good, 1], c=values[~good], cmap="RdBu_r", norm=mesh.norm,
               marker="D", s=95, edgecolors="white", linewidths=2, zorder=4)
    labels = {44: (.045, .70), 45: (.045, .91), 46: (.65, .77), 47: (.53, .12)}
    for i, row in sites.iterrows():
        reading = f"{row.tl_mean_nt:,.1f} nT at {row.height_m:.1f} m"
        status = "" if row.qualifies else " · moving interval"
        text = f"Flight {row.flight}{status}\n{reading}\n{row.latitude:.5f}° N, {row.longitude:.5f}° E"
        ax.annotate(text, xy=local[i], xytext=labels[row.flight], textcoords="axes fraction",
                    fontsize=9, va="top", ha="left", linespacing=1.5,
                    bbox=dict(boxstyle="round,pad=.5", facecolor="white", edgecolor="#c7d0d3", alpha=.96),
                    arrowprops=dict(arrowstyle="-", color="#415762", lw=.9), zorder=5)
    ax.set(xlim=(-1, 1), ylim=(-1, 1), xlabel="East from map centre (km)", ylabel="North from map centre (km)")
    ax.set_aspect("equal")
    ax.set_xticks(np.arange(-1, 1.01, .5)); ax.set_yticks(np.arange(-1, 1.01, .5))
    ax.grid(color="white", alpha=.4, ls=":", lw=.7)
    ax.annotate("N", xy=(.93, .94), xytext=(.93, .82), xycoords="axes fraction",
                ha="center", arrowprops=dict(arrowstyle="-|>", color="#344d5b", lw=1.2))
    bar = fig.colorbar(mesh, ax=ax, orientation="horizontal", fraction=.035, pad=.09, aspect=35)
    bar.set_label("Average corrected field (nT) · blue lower, red higher", fontsize=10)
    fig.legend(handles=[Line2D([], [], marker="o", color="none", markerfacecolor="#547b90", markersize=7, label="Qualifying site mean"),
                        Line2D([], [], marker="D", color="none", markerfacecolor="#547b90", markersize=7, label="Moving interval; speed gate failed")],
               loc="lower center", bbox_to_anchor=(.5, .082), ncol=2, frameon=False, fontsize=9)
    fig.text(.5, .052, "Four site averages support the colour fill; heights differ and Flight 46 was moving.", ha="center", fontsize=9)
    fig.text(.5, .033, "Dashed outline: supporting sites. Outside it, the full-square fill is extrapolated.", ha="center", fontsize=9)
    fig.text(.5, .014, "Illustrative spatial estimate · only the dots were measured · no regional survey claimed", ha="center", fontsize=9, color="#62747b")
    fig.savefig(ROOT / "docs/figures/flight44-47-site-map.png", dpi=210, facecolor=fig.get_facecolor())
    plt.close(fig)


def flight_comparisons(sites, samples):
    fig = plt.figure(figsize=(14, 11), facecolor="#fbfcfb")
    outer = fig.add_gridspec(2, 2, left=.075, right=.965, bottom=.10, top=.85, wspace=.26, hspace=.65)
    fig.text(.075, .965, "Raw and calibrated readings at altitude", fontsize=23)
    fig.text(.075, .929, "Raw and calibrated native samples · absolute field axes · distributions on the right", fontsize=11, color="#62747b")
    for position, row in zip(outer, sites.itertuples(index=False)):
        s = samples[samples.flight == row.flight]
        assert len(s) == row.n and s.qualifies.eq(row.qualifies).all()
        grid = position.subgridspec(2, 2, width_ratios=[4, 1], hspace=.16, wspace=.07)
        first = None
        for j, (column, label, color) in enumerate([("raw_total_nt", "Raw", RAW), ("native_corrected_total_nt", "Static + TL", TL)]):
            ax = fig.add_subplot(grid[j, 0], sharex=first)
            hist = fig.add_subplot(grid[j, 1], sharey=ax)
            if first is None:
                first = ax
            values = s[column].to_numpy()
            ax.plot(s.t, values, color=color, marker="o", ms=2.2, lw=.75)
            ax.axhline(values.mean(), color=color, ls="--", lw=.8, alpha=.6)
            ax.set_ylabel("Field (nT)", fontsize=8)
            ax.text(.02, .94, f"{label} · mean {values.mean():,.1f} · SD {values.std(ddof=1):.1f} nT",
                    transform=ax.transAxes, va="top", fontsize=7.8,
                    bbox=dict(facecolor="white", edgecolor="none", alpha=.88, pad=2))
            ax.margins(y=.28, x=.025)
            ax.grid(color="#d5dddf", lw=.5, alpha=.65)
            ax.yaxis.set_major_locator(MaxNLocator(4))
            formatter = ScalarFormatter(useOffset=False); formatter.set_scientific(False)
            ax.yaxis.set_major_formatter(formatter)
            ax.tick_params(labelsize=8)
            hist.hist(values, bins=10, orientation="horizontal", color=color, alpha=.65, edgecolor="white", linewidth=.5)
            hist.tick_params(axis="y", left=False, labelleft=False)
            hist.tick_params(axis="x", labelsize=7)
            hist.xaxis.set_major_locator(MaxNLocator(2, integer=True))
            hist.grid(axis="x", color="#d5dddf", lw=.5, alpha=.6)
            if j == 0:
                status = "highest stable window" if row.qualifies else "highest candidate · SCREEN FAILED"
                ax.set_title(f"Flight {row.flight} · {row.height_m:.1f} m\n{row.start_s:.0f}–{row.end_s:.0f} s · {status}",
                             loc="left", fontsize=11, pad=14, linespacing=1.7)
                hist.set_title("Distribution", fontsize=8, pad=14)
                ax.tick_params(labelbottom=False)
            else:
                ax.set_xlabel("Recording time (s)", fontsize=8)
                hist.set_xlabel("Count", fontsize=8)
        if not row.qualifies:
            first.text(0, 1.57, "Flight 46: GPS speed 0.99 m/s exceeded the 0.35 m/s gate.",
                       transform=first.transAxes, fontsize=8, color="#98502f")
    fig.text(.5, .043, "Each row has its own absolute nT axis; no smoothing, detrending, or mean alignment. Dashed line = row mean.", ha="center", fontsize=9)
    fig.text(.5, .023, "Blue includes both Flight 38 static calibration and Flight 47 residual TL. Flight 47 is a calibration-source flight; Flight 46 is diagnostic only.", ha="center", fontsize=9, color="#62747b")
    fig.savefig(ROOT / "docs/figures/flight44-47-high-altitude.png", dpi=210, facecolor=fig.get_facecolor())
    plt.close(fig)


def main():
    sites = pd.read_csv(ROOT / "docs/evidence/flight44-47-sites.csv")
    samples = pd.read_csv(ROOT / "docs/evidence/flight44-47-high-altitude-samples.csv")
    assert list(sites.flight) == [44, 45, 46, 47] and len(samples) == 334
    assert sites.qualifies.tolist() == [True, True, False, True]
    assert np.isfinite(samples.select_dtypes(include="number")).all().all()
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": "#263f4b",
                         "axes.labelcolor": "#435b66", "axes.edgecolor": "#becacf", "axes.linewidth": .7,
                         "xtick.color": "#52656d", "ytick.color": "#52656d"})
    site_map(sites)
    flight_comparisons(sites, samples)
    print("Rendered 2 km site overview and four raw/TL flight comparisons; all 334 selected native samples retained.")


if __name__ == "__main__":
    main()
