"""Study-area map and workflow diagram for the temporal paper.

    python method_figures.py [area] [workflow]     # default: both
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import numpy as np
import rasterio
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from pyproj import Transformer
from rasterio.features import rasterize
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paper_common as pc
import temporal as tp
import temporal_figures as tf
import validate as vl
import validate_change as vc
from make_figures import map_axes, panel_label

FULL_W = 7.2
BLOCK = 3                    # px of the 30 m grid per map pixel
YEARS = list(range(2017, 2024))
TIMMINS = (-81.3305, 48.4758)
BOUNDARY = pc.HERE / "inputs" / "rmf_boundary_30m.tif"


def forest_unit():
    """All inventory polygons burned onto the 30 m grid, holes filled: the
    management unit, drawn as an outline."""
    if not BOUNDARY.exists():
        t, crs, shape = tp.grid()
        shapes = ({"type": "Polygon", "coordinates": rings}
                  for rings in pc.read_shp_polygons(pc.FRI) if rings)
        a = rasterize(((g, 1) for g in shapes), out_shape=shape, transform=t, fill=0, dtype="uint8")
        a = ndimage.binary_fill_holes(ndimage.binary_closing(a, iterations=2)).astype("uint8")
        with rasterio.open(BOUNDARY, "w", driver="GTiff", width=shape[1], height=shape[0], count=1,
                           dtype="uint8", crs=crs, transform=t, compress="deflate") as o:
            o.write(a, 1)
    return tp.read(BOUNDARY).astype(bool)


def landsat_rgb():
    """SWIR1 / NIR / red of the 2016 Landsat proxy, on the AGB grid at BLOCK px."""
    from rasterio.warp import Resampling, reproject
    t, crs, (h, w) = tp.grid()
    out = np.full((3, h // BLOCK, w // BLOCK), np.nan, np.float32)
    t2 = t * rasterio.Affine.scale(BLOCK)
    with rasterio.open(tp.LANDSAT) as d:
        print("Landsat bands:", d.descriptions)
        for i, band in enumerate((5, 4, 3)):
            src = d.read(band).astype(np.float32)
            src[src == 65535] = np.nan
            reproject(src, out[i], src_transform=d.transform, src_crs=d.crs, src_nodata=np.nan,
                      dst_transform=t2, dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.average)
    ok = np.isfinite(out).all(0)
    rgb = np.zeros(out.shape[1:] + (4,))
    for i in range(3):
        lo, hi = np.percentile(out[i][ok], [1, 99])
        rgb[..., i] = np.clip((np.nan_to_num(out[i]) - lo) / (hi - lo), 0, 1) ** 0.85
    rgb[..., 3] = ok
    return rgb


def first_year_blocks(first):
    """Earliest loss year in each block, so small patches survive the reduction."""
    h, w = first.shape[0] // BLOCK, first.shape[1] // BLOCK
    a = first[:h * BLOCK, :w * BLOCK].reshape(h, BLOCK, w, BLOCK).astype(float)
    a[a == 0] = np.inf
    a = a.min((1, 3))
    a[np.isinf(a)] = np.nan
    return a


def calm_window():
    """The Fig. 4 window, chosen as in validate.py."""
    calm = ~ndimage.binary_dilation(vl.changed_between("2016-07-01", "2023-07-09"), iterations=2)
    forest = tp.read(tp.OUT / "inputs" / "forest.tif") > 0
    w0 = tf.WIN
    h, w = calm.shape
    best, at = -1, (0, 0)
    for r in range(w0, h - 2 * w0, w0 // 2):
        for c in range(w0, w - 2 * w0, w0 // 2):
            f = forest[r:r + w0, c:c + w0]
            score = (f & calm[r:r + w0, c:c + w0]).mean()
            if f.mean() > 0.85 and score > best:
                best, at = score, (r, c)
    return at


def graticule(ax, t, crs, h, w, left=True):
    """Geographic lines every half degree, labelled where they meet the frame."""
    to_map = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    to_px = lambda x, y: ((x - t.c) / t.a, (y - t.f) / t.e)
    style = dict(color="white", lw=0.35, alpha=0.5, zorder=2)
    xt, xl, yt, yl = [], [], [], []
    for lon in np.arange(-84, -79, 0.5):
        la = np.linspace(46, 51, 400)
        px, py = to_px(*to_map.transform(np.full_like(la, lon), la))
        ax.plot(px, py, **style)
        x = np.interp(h, py[::-1], px[::-1])
        if 0 < x < w:
            xt.append(x), xl.append(f"{abs(lon):.1f}°W")
    for lat in np.arange(46, 51, 0.5):
        lo = np.linspace(-85, -78, 400)
        px, py = to_px(*to_map.transform(lo, np.full_like(lo, lat)))
        ax.plot(px, py, **style)
        y = np.interp(0, px, py)
        if 0 < y < h:
            yt.append(y), yl.append(f"{lat:.1f}°N")
    ax.set_xticks(xt, xl)
    ax.set_yticks(yt, yl if left else [""] * len(yt))
    ax.tick_params(length=2, labelsize=6, pad=1.5, color=pc.AXIS)


def fig_area():
    t, crs, (h, w) = tp.grid()
    first = vc.ours(tp.OUT)
    forest = tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool)
    unit = forest_unit()
    rgb = landsat_rgb()
    yrs = first_year_blocks(first)
    print(f"loss 2017-2023: {(first > 0).sum() * 0.09:,.0f} ha; forest {forest.sum() * 0.09:,.0f} ha; "
          f"unit {unit.sum() * 0.09:,.0f} ha")

    # Evolution (Fig. 7) and calm (Fig. 4) windows.
    r7, c7 = tf.pick_window(tf.loss_history())
    r4, c4 = calm_window()
    print(f"Fig. 7 window {r7},{c7} ({tf.WIN} px); Fig. 4 window {r4},{c4} ({tf.WIN} px)")

    ext = (0, w, h, 0)
    fig, axes = plt.subplots(1, 2, figsize=(FULL_W, FULL_W * 0.62), gridspec_kw=dict(wspace=0.05))
    ax = axes[0]
    ax.imshow(rgb, extent=ext, interpolation="antialiased", zorder=1)
    ax.set_title("2016 Landsat composite (SWIR1, NIR, red)", loc="left")

    ax = axes[1]
    fh, fw = forest.shape[0] // BLOCK, forest.shape[1] // BLOCK
    fb = forest[:fh * BLOCK, :fw * BLOCK].reshape(fh, BLOCK, fw, BLOCK).mean((1, 3)) >= 0.5
    ax.imshow(np.where(fb, 1.0, np.nan), cmap=ListedColormap(["#e4e3dd"]), extent=ext,
              interpolation="nearest", zorder=1)
    ramp = LinearSegmentedColormap.from_list("year", pc.ORANGE_RAMP[1:])
    cols = ListedColormap([ramp(i / 6) for i in range(7)])
    bounds = np.arange(2016.5, 2024.5)
    norm = BoundaryNorm(bounds, 7)
    im = ax.imshow(yrs, cmap=cols, norm=norm, extent=ext, interpolation="nearest", zorder=1.5)
    ax.set_title("Detected forest loss by year, 2017–2023", loc="left")

    to_map = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    tx, ty = to_map.transform(*TIMMINS)
    tpx, tpy = (tx - t.c) / t.a, (ty - t.f) / t.e
    for i, ax in enumerate(axes):
        u = unit[::BLOCK, ::BLOCK].astype(float)
        ax.contour(np.arange(u.shape[1]) * BLOCK, np.arange(u.shape[0]) * BLOCK, u, levels=[0.5],
                   colors=[pc.INK], linewidths=0.6, zorder=3)
        ax.set_xlim(0, w), ax.set_ylim(h, 0), ax.set_aspect("equal")
        map_axes(ax, 1 / (w * 30 / 20), scalebar_km=20)
        graticule(ax, t, crs, h, w, left=i == 0)
        ax.plot(tpx, tpy, "o", ms=3.5, mfc="white", mec=pc.INK, mew=0.7, zorder=6)
        halo = [pe.withStroke(linewidth=1.8, foreground="white")]
        ax.text(tpx + 55, tpy, "Timmins", fontsize=6.5, va="center", color=pc.INK, path_effects=halo, zorder=6)
    ax = axes[1]
    for (r, c, n, s) in ((r4, c4, tf.WIN, "Fig. 4"), (r7, c7, tf.WIN, "Fig. 7")):
        ax.add_patch(Rectangle((c, r), n, n, fill=False, ec=pc.BLUE, lw=1.0, zorder=5))
        ax.text(c + n / 2, r - 28, s, ha="center", va="bottom", fontsize=6.5, color=pc.INK,
                path_effects=[pe.withStroke(linewidth=1.8, foreground="white")], zorder=6)
    for a, s in zip(axes, "ab"):
        panel_label(a, s)
    cb = fig.colorbar(im, ax=axes[1], orientation="horizontal", fraction=0.04, pad=0.06, aspect=30,
                      ticks=YEARS)
    cb.ax.set_xticklabels([str(y) for y in YEARS])
    cb.ax.tick_params(length=0, labelsize=6.5)
    cb.outline.set_visible(False)
    cb.set_label("Year of first detected loss", fontsize=7, color=pc.INK2)
    # keep the two maps the same size
    p0, p1 = axes[0].get_position(), axes[1].get_position()
    axes[0].set_position([p0.x0, p1.y0, p0.width, p1.height])
    pc.save(fig, "figM1_study_area")


def fig_workflow():
    """Static version of the workflow diagram (same layout as the draft's)."""
    W, H = 128, 72
    c1, c2, c3, c4, c5 = 88, 233, 378, 523, 668
    ya, yb, yc = 70, 198, 310
    fig, ax = plt.subplots(figsize=(FULL_W, FULL_W * 330 / 760))
    ax.set_xlim(14, 746), ax.set_ylim(372, 44), ax.axis("off")
    fs_name, fs_body = 7.5, 6.5

    def box(cx, y0, name, *lines, main=False, w=W, h=H):
        ax.add_patch(FancyBboxPatch((cx - w / 2 + 6, y0 + 6), w - 12, h - 12, boxstyle="round,pad=0,rounding_size=2",
                                    mutation_scale=3, fc=(*matplotlib.colors.to_rgb(pc.BLUE), 0.12) if main else "white",
                                    ec=pc.BLUE if main else pc.AXIS, lw=1.2 if main else 0.8, zorder=2))
        if lines:
            ax.text(cx, y0 + 24, name, ha="center", va="center", fontsize=fs_name, fontweight="bold",
                    color=pc.INK, zorder=3)
            for k, s in enumerate(lines):
                ax.text(cx, y0 + 42 + 15 * k, s, ha="center", va="center", fontsize=fs_body,
                        color=pc.INK if main else pc.INK2, zorder=3)
        else:
            ax.text(cx, y0 + h / 2, name, ha="center", va="center", fontsize=fs_name, fontweight="bold",
                    color=pc.INK, zorder=3)

    def arrow(pts):
        xy = np.array(pts, float)
        if len(xy) > 2:
            ax.plot(xy[:-1, 0], xy[:-1, 1], color=pc.MUTED, lw=0.8, zorder=1, solid_capstyle="butt")
        ax.add_patch(FancyArrowPatch(tuple(xy[-2]), tuple(xy[-1]), arrowstyle="-|>", mutation_scale=6,
                                     color=pc.MUTED, lw=0.8, shrinkA=0, shrinkB=0, zorder=1))

    ax.text(24, 60, "First date (July 2016)", fontsize=fs_body, fontweight="bold", color=pc.INK2, va="center")
    ax.text(24, 188, "Each later quarter (Tn)", fontsize=fs_body, fontweight="bold", color=pc.INK2, va="center")
    gap = 6
    for a, b in ((c1, c2), (c2, c3), (c3, c4), (c4, c5)):
        arrow([(a + W / 2 - gap, ya + H / 2), (b - W / 2 + gap, ya + H / 2)])
        arrow([(a + W / 2 - gap, yb + H / 2), (b - W / 2 + gap, yb + H / 2)])
    arrow([(c5, ya + H - gap), (c5, 170), (c4, 170), (c4, yb + gap)])
    arrow([(c5, yb + H - gap), (c5, yc + gap)])
    arrow([(610, yc + 30), (c4, yc + 30), (c4, yb + H - gap)])
    ax.text(595, 163, "start map", ha="center", fontsize=fs_body, color=pc.INK2)
    ax.text(c4 - 8, yc + 30, "next quarter", ha="right", va="center", fontsize=fs_body, color=pc.INK2)

    box(c1, ya, "Landsat 2016", "6 bands, 30 m")
    box(c2, ya, "Phase 1", "micro-segments", "Landsat, t = 50")
    box(c3, ya, "Phase 2", "on 4 attributes", "floor 2 ha")
    box(c4, ya, "Ward merge", "whole map", "global-score cut")
    box(c5, ya, "Map, Jul 2016", "44,763 segments", main=True)
    box(c1, yb, "Attributes, Tn", "AGB, height,", "cover, density")
    box(c2, yb, "Change mask", "1-yr medians,", "confirmed, ≥1 ha")
    box(c3, yb, "Phase 1", "inside the mask", "4 attributes")
    box(c4, yb, "Overlay", "replace, keep,", "split remainders")
    box(c5, yb, "Develop, merge", "phase 2, then", "merge new only")
    box(c5, yc, "Map at Tn", main=True, h=60)
    pc.save(fig, "figM2_workflow")


if __name__ == "__main__":
    pc.style()
    which = sys.argv[1:] or ["area", "workflow"]
    if "area" in which:
        fig_area()
    if "workflow" in which:
        fig_workflow()
