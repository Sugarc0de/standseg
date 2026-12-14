"""Figures for the temporal segmentation (temporal.py).

    python temporal_figures.py
"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import rasterio
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paper_common as pc
import smooth
import temporal as tp
from make_figures import map_axes, panel_label

FULL_W = 7.2
OUT = tp.OUT
WIN = 200   # 6 x 6 km at 30 m


def read(p):
    with rasterio.open(p) as d:
        return d.read(1)


def run_dates():
    ds = tp.dates()
    return ds[ds.index(tp.T1):]


def loss_history():
    """Per pixel: index of the date of first loss (or -1), and any change."""
    ds = run_dates()
    first = None
    for k, d in enumerate(ds[1:], 1):
        c = read(OUT / "change" / f"change_{d}.tif")
        if first is None:
            first = np.full(c.shape, -1, np.int16)
        first[(c == 1) & (first < 0)] = k
    return first


def pick_window(first):
    """6 km window with the most loss, spread over several dates."""
    h, w = first.shape
    best, at = -1, (0, 0)
    for r in range(0, h - WIN, WIN // 4):
        for c in range(0, w - WIN, WIN // 4):
            f = first[r:r + WIN, c:c + WIN]
            score = (f > 0).sum() * len(np.unique(f[f > 0]))
            if score > best:
                best, at = score, (r, c)
    return at


def fig_evolution():
    ds = run_dates()
    first = loss_history()
    r, c = pick_window(first)
    win = (slice(r, r + WIN), slice(c, c + WIN))
    f = first[win]
    ks = np.unique(f[f > 0])
    # T1, just before the main loss, just after it, and the last date
    main = ks[np.argmax([(f == k).sum() for k in ks])]
    picks = [0, max(main - 1, 1), min(main + 2, len(ds) - 1), len(ds) - 1]
    cmap = LinearSegmentedColormap.from_list("agb", ["#f4f3ee", "#9fc9a8", "#3f8f5a", "#16452b"])

    fig, axes = plt.subplots(1, 4, figsize=(FULL_W, FULL_W * 0.33), gridspec_kw=dict(wspace=0.04))
    for ax, k, s in zip(axes, picks, "abcd"):
        d = ds[k]
        agb = read(OUT / "inputs" / f"agb_p1_{d}.tif")[win].astype(float)
        agb[agb == 0] = np.nan
        ax.imshow(agb * tp.AGB_MAX / 255, cmap=cmap, vmin=0, vmax=220, extent=(0, WIN, WIN, 0),
                  interpolation="nearest")
        seg = np.ascontiguousarray(read(OUT / "maps" / f"seg_{d}.tif")[win])
        # area lost by this date, as a light fill under the segment lines
        lost = (f > 0) & (f <= k)
        over = np.zeros(lost.shape + (4,))
        over[lost] = (*matplotlib.colors.to_rgb(pc.ORANGE), 0.55)
        ax.imshow(over, extent=(0, WIN, WIN, 0), interpolation="nearest")
        lines = [p for p, _ in smooth.smooth_lines(seg, nodata_edges=True)]
        ax.add_collection(LineCollection(lines, colors=pc.INK, linewidths=0.35, capstyle="round"))
        ax.set_xlim(0, WIN), ax.set_ylim(WIN, 0), ax.set_aspect("equal")
        n = len(np.unique(seg[seg > 0]))
        ax.set_title(d[:7], loc="left", fontsize=8)
        ax.text(0.97, 0.03, f"{n} segments", transform=ax.transAxes, ha="right", va="bottom",
                fontsize=6.5, color=pc.INK, bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))
        map_axes(ax, 1 / (WIN * 30 / 20))
        panel_label(ax, s)
    sm = plt.cm.ScalarMappable(matplotlib.colors.Normalize(0, 220), cmap)
    cb = fig.colorbar(sm, ax=axes, orientation="horizontal", fraction=0.05, pad=0.04, aspect=50)
    cb.set_label("AGB (Mg/ha), one-year median", fontsize=7, color=pc.INK2)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2, labelsize=6.5)
    fig.text(0.5, -0.12, "Black: segments.  Orange: area with detected AGB loss up to that date.",
             ha="center", fontsize=6.5, color=pc.INK2)
    pc.save(fig, "figT1_segment_evolution")


def fig_stats():
    rows = list(csv.DictReader(open(OUT / "stats.csv")))
    groups = [("undisturbed", pc.BLUE, "Undisturbed"), ("post-disturbance", pc.ORANGE, "Post-disturbance"),
              ("non-treed", pc.NEUTRAL, "Non-treed")]
    ds = sorted({r["date"] for r in rows})
    x = np.array([np.datetime64(d) for d in ds])
    fig, axes = plt.subplots(1, 3, figsize=(FULL_W, FULL_W * 0.3), gridspec_kw=dict(wspace=0.35))
    for ax, (col, title) in zip(axes, [("segments", "Segments"), ("mean_area_ha", "Mean area (ha)"),
                                       ("mean_shape_index", "Mean shape index")]):
        for g, colour, label in groups:
            v = {r["date"]: float(r[col]) for r in rows if r["group"] == g}
            y = np.array([v.get(d, np.nan) for d in ds])
            ax.plot(x, y, color=colour, lw=1.4, label=label)
        ax.set_title(title, loc="left")
        ax.grid(axis="y", color=pc.GRIDLINE, lw=0.5)
        ax.set_axisbelow(True)
        ax.xaxis.set_major_locator(matplotlib.dates.YearLocator(2))
        ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%Y"))
        if col == "segments":
            ax.set_yscale("log")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=7, ncol=3, loc="upper center",
               bbox_to_anchor=(0.5, 0.0))
    for ax, s in zip(axes, "abc"):
        panel_label(ax, s)
    pc.save(fig, "figT2_segment_stats")


if __name__ == "__main__":
    pc.style()
    fig_evolution()
    fig_stats()
