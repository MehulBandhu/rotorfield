"""Replot the recorded F450 field and lidar clearance using the Site B survey window."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import numpy as np
import pandas as pd


DOCS = Path(__file__).resolve().parents[2] / "docs"
DATA = DOCS / "evidence"


def site_b():
    bins = pd.read_csv(DATA / "flight45-scalar-1s.csv")
    selected = pd.read_csv(DATA / "flight44-47-sites.csv").set_index("flight").loc[45]
    samples = pd.read_csv(DATA / "flight44-47-high-altitude-samples.csv")
    samples = samples.loc[samples.flight.eq(45)]
    site = pd.read_csv(DATA / "vector-sites.csv").set_index("site").loc["B"]
    start, end = selected.start_s, selected.end_s
    assert selected.qualifies and end - start == 2
    assert bins.complete.all() and (bins.height_valid_fraction == 1).all()
    assert np.all(np.diff(bins.t) == 1)
    window = bins.loc[(bins.start_s >= start) & (bins.end_s <= end)]
    assert samples.t.between(start, end, inclusive="left").all()
    assert len(samples) == window.n.sum() == site.pairs
    for mean in (np.average(window.mean_nt, weights=window.n),
                 samples.native_corrected_total_nt.mean(), selected.tl_mean_nt):
        np.testing.assert_allclose(mean, site.drone_nt, rtol=0, atol=1e-6)
    np.testing.assert_allclose(selected.height_m, site.clearance_m, rtol=0, atol=1e-6)
    print(f"{start:g}–{end:g} s, {len(samples)} pairs, {site.drone_nt:,.1f} nT, {site.clearance_m:.1f} m")
    return bins, start, end


def draw(bins, start, end):
    bg, ink, grid = "#0d1117", "#c1d1e1", "#283544"
    blue, red, gold = "#88b9ec", "#ec9488", "#efc47b"
    fig, (field, height) = plt.subplots(
        2, 1, figsize=(11, 5.3), sharex=True, height_ratios=(1.6, 1),
        facecolor=bg, gridspec_kw=dict(left=.132, right=.974, bottom=.158, top=.962, hspace=.115))
    for ax in (field, height):
        ax.set_facecolor(bg)
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=ink, labelsize=12, length=0, pad=8)
        ax.set_axisbelow(True)
        ax.grid(True, color=grid, lw=.65)
        ax.axvspan(start, end, color=gold, alpha=.19, lw=0)
        ax.vlines([start, end], 0, 1, transform=ax.get_xaxis_transform(),
                  color=gold, alpha=.85, lw=.8)
    field.vlines(bins.t, bins.mean_nt - bins.sd_nt, bins.mean_nt + bins.sd_nt,
                 color=blue, alpha=.41, lw=1.1)
    field.plot(bins.t, bins.mean_nt, ".-", color=blue, ms=5, lw=1.6)
    field.set(ylim=(41910, 42040), yticks=[41920, 41950, 41980, 42010, 42040])
    field.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    field.set_ylabel(r"$B$ (nT)", color=ink, fontsize=14, labelpad=9)
    height.plot(bins.t, bins.height_m, ".-", color=red, ms=4, lw=1.8)
    height.set(xlim=(30, 126), ylim=(0, 18), yticks=[0, 5, 10, 15],
               xticks=range(30, 121, 10))
    height.set_ylabel(r"$h$ (m)", color=ink, fontsize=14, labelpad=9)
    height.set_xlabel(r"$t$ (s)", color=ink, fontsize=14, labelpad=6)
    fig.align_ylabels()
    fig.savefig(DOCS / "assets" / "f450-site-b.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    draw(*site_b())
