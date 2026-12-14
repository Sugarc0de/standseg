"""Paper figures: volume, top height and species stands from one Sentinel-2
phase 1.

    python make_figures.py [1 2 3 4 5]     # default: all
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import rasterio
from matplotlib.cm import ScalarMappable
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.colors import BoundaryNorm, ListedColormap, LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.patches import Patch, Rectangle
from matplotlib.transforms import offset_copy
import matplotlib.patheffects as pe
import matplotlib.ticker as mticker
from rasterio.transform import Affine
from rasterio.warp import Resampling, reproject
from shapely.plotting import patch_from_polygon

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paper_common as pc
import smooth
from paper_common import INK, INK2, MUTED, SURFACE, BLUE, ORANGE, NEUTRAL

S2 = pc.DATA / "rmf_s2_rgb_cloud_free_comp.tif"   # legacy: no longer on disk
FULL_W, COL_W = 7.2, 3.5  # inches: two-column and one-column widths
WIN = 250                 # window: 250 px = 5 x 5 km


def window():
    r, c = pc.pick_window(WIN)
    return (slice(r, r + WIN), slice(c, c + WIN)), (r, c)


def true_colour(r0, c0, h, w, res):
    """Sentinel-2 B4/B3/B2 warped onto a block of the grid at `res` metres."""
    t20, crs, _, _ = pc.grid()
    k = 20 / res
    t = t20 * Affine.translation(c0, r0) * Affine.scale(1 / k)
    out = np.full((3, int(h * k), int(w * k)), np.nan, np.float32)
    with rasterio.open(S2) as d:
        for i, band in enumerate((3, 2, 1)):
            reproject(rasterio.band(d, band), out[i], src_nodata=np.nan, dst_transform=t,
                      dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.average)
    lo, hi = np.nanpercentile(out, [0.5, 99.8])
    rgb = np.clip((out - lo) / (hi - lo), 0, 1) ** 0.9
    alpha = np.isfinite(out).all(0)
    rgb = np.nan_to_num(np.moveaxis(rgb, 0, -1))
    return np.dstack([rgb, alpha.astype(float)])


def map_axes(ax, extent_px, scalebar_km=1):
    ax.set_xticks([]), ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    # Scale bar, lower left, in pixel units of the axes' own image.
    px = scalebar_km * 1000 / 20 * extent_px
    x0, y0 = 0.04, 0.05
    ax.add_patch(Rectangle((x0 - 0.02, y0 - 0.025), px + 0.04, 0.09, transform=ax.transAxes,
                           color="white", alpha=0.85, lw=0, zorder=5))
    ax.add_patch(Rectangle((x0, y0), px, 0.012, transform=ax.transAxes,
                           color=INK, lw=0, clip_on=False, zorder=6))
    ax.text(x0 + px / 2, y0 + 0.03, f"{scalebar_km} km", transform=ax.transAxes,
            ha="center", va="bottom", fontsize=6.5, color=INK, zorder=6)


def boundary_lines(ax, lab, color, lw, alpha=1.0, z=3):
    segs = pc.segments(*pc.edges(lab))
    ax.add_collection(LineCollection(segs, colors=color, linewidths=lw, alpha=alpha,
                                     capstyle="butt", zorder=z))


def panel_label(ax, s, pad=6):
    """Bold panel letter on the title's baseline, the title shifted right of it."""
    title = ax._left_title
    ax.set_title("      " + title.get_text(), loc="left", fontsize=title.get_fontsize(), pad=pad)
    ax.text(0, 1, s, transform=offset_copy(ax.transAxes, fig=ax.figure, y=pad, units="points"),
            fontsize=title.get_fontsize() + 0.5, fontweight="bold", va="baseline", ha="left", color=INK)


# ---- bivariate height x volume ---------------------------------------------

# [volume class][height class]: height runs to blue, volume to orange, both
# high to deep indigo. Corners from the palette's blue and orange.
BIV = [["#ececea", "#a9c6ec", "#3987e5"],
       ["#f3bd9f", "#b3a6b4", "#4a6fb8"],
       ["#eb6834", "#b4614d", "#33417f"]]


def bivariate_colours():
    return np.array([[to_rgb(c) for c in row] for row in BIV])


def bivariate_image(lab, breaks):
    h = pc.stand_image(lab, pc.attribute("height"))
    v = pc.stand_image(lab, pc.attribute("volume"))
    hc = np.digitize(h, breaks["height"])
    vc = np.digitize(v, breaks["volume"])
    rgb = bivariate_colours()[np.clip(vc, 0, 2), np.clip(hc, 0, 2)]
    alpha = np.isfinite(h) & np.isfinite(v)
    return np.dstack([rgb, alpha.astype(float)])


def bivariate_breaks():
    """Terciles of stand means over the whole area, area-weighted."""
    lab = pc.stands("height")
    out = {}
    for k in ("height", "volume"):
        img = pc.stand_image(lab, pc.attribute(k))
        out[k] = np.nanpercentile(img[::4, ::4], [100 / 3, 200 / 3])
    return out


def bivariate_legend(ax, breaks):
    c = bivariate_colours()
    ax.imshow(c, origin="lower", extent=(0, 3, 0, 3))
    ax.set_xticks([0, 1, 2, 3], ["", f"{breaks['height'][0]:.0f}", f"{breaks['height'][1]:.0f}", ""])
    ax.set_yticks([0, 1, 2, 3], ["", f"{breaks['volume'][0]:.0f}", f"{breaks['volume'][1]:.0f}", ""])
    ax.set_xlabel("Top height (m) →", fontsize=6.5, labelpad=1)
    ax.set_ylabel("Volume (m³/ha) →", fontsize=6.5, labelpad=1)
    ax.tick_params(length=0, labelsize=6, pad=1)
    for s in ax.spines.values():
        s.set_visible(False)


# ---- figures ---------------------------------------------------------------

def fig1():
    """Study area: Sentinel-2 and height x volume of the top-height stands."""
    _, _, (h, w), _ = pc.grid()
    (_, _), (r, c) = window()
    rgb = true_colour(0, 0, h, w, 100)
    breaks = bivariate_breaks()
    biv = bivariate_image(pc.stands("height"), breaks)

    fig, axes = plt.subplots(1, 2, figsize=(FULL_W, FULL_W * 0.58),
                             gridspec_kw=dict(wspace=0.04))
    axes[0].imshow(rgb, extent=(0, w, h, 0), interpolation="antialiased")
    axes[0].add_patch(Rectangle((c, r), WIN, WIN, fill=False, ec=INK, lw=1.0))
    axes[0].text(c + WIN + 40, r + WIN / 2, "Figs 2–4\nwindow", fontsize=6.5, va="center", color=INK,
                 path_effects=[pe.withStroke(linewidth=2, foreground="white")])
    axes[0].set_title("Sentinel-2 composite (B4/B3/B2), forest only", loc="left")
    panel_label(axes[0], "a")
    axes[1].imshow(biv, extent=(0, w, h, 0), interpolation="antialiased")
    axes[1].add_patch(Rectangle((c, r), WIN, WIN, fill=False, ec=INK, lw=1.0))
    axes[1].set_title("Top-height stands: height × volume", loc="left")
    panel_label(axes[1], "b")
    for ax in axes:
        ax.set_xlim(0, w), ax.set_ylim(h, 0)
        map_axes(ax, 1 / w, scalebar_km=20)
    leg = axes[1].inset_axes([0.05, 0.74, 0.16, 0.16 * w / h])
    bivariate_legend(leg, breaks)
    pc.save(fig, "fig1_study_area")


def fig2():
    """Which stand boundaries volume, top height and species agree on."""
    win, (r, c) = window()
    labs = {k: pc.stands(k) for k in ("volume", "height", "species")}
    e = {k: pc.edges(v) for k, v in labs.items()}
    # An edge counts only where all three layers have stands on both sides.
    lab_ok = np.minimum(np.minimum(labs["volume"], labs["height"]), labs["species"]) > 0
    ok_e = (lab_ok[:, :-1] & lab_ok[:, 1:], lab_ok[:-1, :] & lab_ok[1:, :])
    cats = {k: [] for k in ("all", "structure", "species", "partial")}
    for i in (0, 1):  # right edges, then lower edges
        V, H, S = (e[k][i] & ok_e[i] for k in ("volume", "height", "species"))
        cats["all"].append(V & H & S)
        cats["structure"].append(V & H & ~S)
        cats["species"].append(S & ~V & ~H)
        cats["partial"].append(V ^ H)
    style_of = {
        "all": (INK, 1.1, "All three layers"),
        "structure": (BLUE, 0.9, "Volume + height only"),
        "species": (ORANGE, 0.9, "Species only"),
        "partial": (MUTED, 0.45, "One structural layer (± species)"),
    }
    km = {k: (v[0].sum() + v[1].sum()) * 0.02 for k, v in cats.items()}

    fig = plt.figure(figsize=(FULL_W, FULL_W * 0.62))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 0.62], wspace=0.12)
    ax = fig.add_subplot(gs[0])
    rgb = true_colour(r, c, WIN, WIN, 10)
    grey = rgb[..., :3].mean(-1, keepdims=True)
    faded = np.dstack([0.78 + 0.22 * np.repeat(grey, 3, -1), rgb[..., 3:]])
    ax.imshow(faded, extent=(0, WIN, WIN, 0), interpolation="antialiased")
    # Smoothed lines: overlay the three stand maps so every arc of the overlay
    # separates the same pair of stands in each layer along its whole length,
    # then classify each smoothed arc by which layers change across it.
    trip = np.stack([labs[k][win] for k in ("volume", "height", "species")], -1)
    _, overlay = np.unique(trip.reshape(-1, 3), axis=0, return_inverse=True)
    overlay = (overlay.reshape(WIN, WIN) + 1).astype(np.uint32)
    overlay[~lab_ok[win]] = 0
    first = {}
    for o, t in zip(overlay.ravel().tolist(), trip.reshape(-1, 3).tolist()):
        first.setdefault(o, t)
    lines = {k: [] for k in style_of}
    for pts, (a, b) in smooth.smooth_lines(overlay):
        dV, dH, dS = (x != y for x, y in zip(first[a], first[b]))
        k = ("all" if dV and dH and dS else "structure" if dV and dH else
             "species" if dS and not (dV or dH) else "partial")
        lines[k].append(pts)
    for k in ("partial", "structure", "species", "all"):
        col, lw, _ = style_of[k]
        ax.add_collection(LineCollection(lines[k], colors=col, linewidths=lw, capstyle="round",
                                         joinstyle="round",
                                         zorder={"partial": 2, "structure": 3, "species": 3, "all": 4}[k]))
    ax.set_xlim(0, WIN), ax.set_ylim(WIN, 0)
    map_axes(ax, 1 / WIN)
    ax.set_title("Stand boundaries by the layers that draw them", loc="left")
    panel_label(ax, "a")
    ax.legend(handles=[plt.Line2D([], [], color=style_of[k][0], lw=style_of[k][1] * 1.6,
                                  label=style_of[k][2]) for k in ("all", "structure", "species", "partial")],
              loc="upper left", bbox_to_anchor=(0.0, -0.02), ncol=2, frameon=False,
              handlelength=1.6, columnspacing=1.2)

    bx = fig.add_subplot(gs[1])
    order = ["all", "structure", "species", "partial"]
    vals = [km[k] for k in order]
    total = sum(vals)
    y = np.arange(len(order))[::-1]
    bx.barh(y, vals, color=[style_of[k][0] for k in order], height=0.62)
    for yi, v in zip(y, vals):
        bx.text(v + total * 0.01, yi, f"{v:,.0f} km  ({v / total:.0%})", va="center",
                fontsize=7, color=INK2)
    for yi, k in zip(y, order):
        bx.text(0, yi + 0.42, style_of[k][2], fontsize=7, color=INK, va="bottom")
    bx.set_yticks([])
    bx.set_ylim(-0.5, len(order) - 0.1)
    bx.xaxis.set_major_formatter(mticker.StrMethodFormatter("{x:,.0f}"))
    bx.spines["left"].set_visible(False)
    bx.set_xlim(0, max(vals) * 1.45)
    bx.set_xlabel("Boundary length along pixel edges, whole forest (km)")
    bx.grid(axis="x", color=pc.GRIDLINE, lw=0.5)
    bx.set_axisbelow(True)
    bx.tick_params(axis="y", length=0)
    bx.set_title("Share of all boundary length", loc="left")
    panel_label(bx, "b")
    pc.save(fig, "fig2_boundary_agreement")
    return km


def draw_smoothed(ax, lab, colour_of):
    """Stands as smoothed vector polygons (see smooth.py), white boundaries."""
    faces, lines = smooth.smooth_stands(np.ascontiguousarray(lab))
    patches, colours = [], []
    for poly, label in faces:
        col = colour_of(label) if label > 0 else None
        if col is not None:
            patches.append(patch_from_polygon(poly))
            colours.append(col)
    # Stroke each face in its own colour so antialiasing leaves no seams.
    ax.add_collection(PatchCollection(patches, facecolors=colours, edgecolors=colours,
                                      linewidths=0.25, zorder=1))
    ax.add_collection(LineCollection(lines, colors=SURFACE, linewidths=0.45,
                                     capstyle="round", joinstyle="round", zorder=3))


def fig3():
    """The three stand maps over the window, boundaries smoothed for display."""
    win, (r, c) = window()
    fig, axes = plt.subplots(1, 3, figsize=(FULL_W, FULL_W * 0.43),
                             gridspec_kw=dict(wspace=0.05))
    specs = [
        ("volume", "Volume stands", "Mean volume (m³/ha)", pc.BLUE_RAMP),
        ("height", "Top-height stands", "Mean top height (m)", pc.ORANGE_RAMP),
    ]
    for ax, (k, title, unit, ramp) in zip(axes, specs):
        lab = pc.stands(k)
        mean = pc.stand_mean(lab, pc.attribute(k))
        lo, hi = np.nanpercentile(pc.stand_image(lab, pc.attribute(k))[::4, ::4], [2, 98])
        cmap = LinearSegmentedColormap.from_list(k, ramp)
        norm = Normalize(lo, hi)
        draw_smoothed(ax, lab[win],
                      lambda l: cmap(norm(mean[l])) if np.isfinite(mean[l]) else None)
        cb = fig.colorbar(ScalarMappable(norm, cmap), ax=ax, orientation="horizontal",
                          fraction=0.05, pad=0.03, aspect=30)
        cb.set_label(unit, fontsize=7, color=INK2)
        cb.outline.set_visible(False)
        cb.ax.tick_params(length=2, labelsize=6.5)
        ax.set_title(title, loc="left", fontsize=8)

    lab = pc.stands("species")
    lw = lab[win]
    lead_px = pc.leading_group_image(lab)[win]
    lead = dict(zip(lw[lw > 0].tolist(), lead_px[lw > 0].tolist()))
    draw_smoothed(axes[2], lw,
                  lambda l: pc.GROUP_COLOURS[lead[l]] if lead.get(l, -1) >= 0 else None)
    axes[2].set_title("Species stands", loc="left", fontsize=8)
    # Same space as the other panels' colour bars, so the maps line up.
    cb = fig.colorbar(ScalarMappable(Normalize(0, 1), "Greys"), ax=axes[2],
                      orientation="horizontal", fraction=0.05, pad=0.03, aspect=30)
    cb.ax.set_visible(False)
    axes[2].legend(handles=[Patch(color=col, label=name.replace(" (", "\n(")) for name, col in
                            zip(pc.GROUPS, pc.GROUP_COLOURS)],
                   title="Leading group", title_fontsize=6.5, alignment="left",
                   loc="upper left", bbox_to_anchor=(0.0, -0.005), ncol=2, frameon=False,
                   handlelength=1.0, handleheight=0.8, fontsize=6, borderaxespad=0.2,
                   columnspacing=0.8, labelspacing=0.3)
    for ax, s in zip(axes, "abc"):
        ax.set_xlim(0, WIN), ax.set_ylim(WIN, 0)
        ax.set_aspect("equal")
        map_axes(ax, 1 / WIN)
        panel_label(ax, s)
    pc.save(fig, "fig3_stand_maps")


def fig4():
    """Height x volume of the top-height stands, species boundaries on top."""
    win, (r, c) = window()
    breaks = bivariate_breaks()
    lab = pc.stands("height")
    h = pc.stand_mean(lab, pc.attribute("height"))
    v = pc.stand_mean(lab, pc.attribute("volume"))
    colours = bivariate_colours()

    def colour_of(label):
        if not (np.isfinite(h[label]) and np.isfinite(v[label])):
            return None
        return colours[min(np.digitize(v[label], breaks["volume"]), 2),
                       min(np.digitize(h[label], breaks["height"]), 2)]

    fig, ax = plt.subplots(figsize=(COL_W, COL_W * 1.08))
    draw_smoothed(ax, lab[win], colour_of)
    species = [p for p, _ in smooth.smooth_lines(np.ascontiguousarray(pc.stands("species")[win]))]
    ax.add_collection(LineCollection(species, colors=INK, linewidths=0.7, capstyle="round",
                                     joinstyle="round", zorder=4))
    ax.set_xlim(0, WIN), ax.set_ylim(WIN, 0)
    ax.set_aspect("equal")
    map_axes(ax, 1 / WIN)
    ax.set_title("Top-height stands coloured by height × volume;\n"
                 "species-stand boundaries in black", loc="left", fontsize=8)
    leg = ax.inset_axes([0.0, -0.30, 0.22, 0.22])
    bivariate_legend(leg, breaks)
    ax.text(0.33, -0.19, "White: top-height stand boundaries\nBlack: species stand boundaries",
            transform=ax.transAxes, fontsize=6.5, color=INK2, va="center")
    pc.save(fig, "fig4_bivariate_species")


def r_squared(lab, values):
    """Share of pixel variance between stands (1 - within / total)."""
    vals = values if values.ndim == 3 else values[None]
    ok = (lab > 0) & np.isfinite(vals).all(0)
    l = lab[ok]
    n = np.bincount(l)
    keep = n > 0
    tot = within = 0.0
    for b in vals:
        x = b[ok].astype(np.float64)
        s = np.bincount(l, weights=x)
        s2 = np.bincount(l, weights=x * x)
        tot += ((x - x.mean()) ** 2).sum()
        within += (s2[keep] - s[keep] ** 2 / n[keep]).sum()
    return 1 - within / tot


def fig5():
    """Stand sizes against the inventory, and variance explained."""
    sets = ["fri", "volume", "height", "species"]
    colours = {"fri": NEUTRAL, "volume": BLUE, "height": ORANGE, "species": pc.AQUA}
    sizes = {}
    for k in sets:
        n = np.bincount(pc.stands(k).ravel())[1:]
        sizes[k] = n[n > 0] * pc.PIX_HA

    fig = plt.figure(figsize=(FULL_W, FULL_W * 0.36))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.15], wspace=0.42)
    bins = np.logspace(np.log10(0.04), np.log10(600), 36)
    mids = np.sqrt(bins[:-1] * bins[1:])
    for j, (weight, title) in enumerate([(False, "Share of polygons"), (True, "Share of forest area")]):
        ax = fig.add_subplot(gs[j])
        for k in sets:
            hst, _ = np.histogram(sizes[k], bins, weights=sizes[k] if weight else None)
            hst = hst / hst.sum()
            if k == "fri":
                ax.fill_between(mids, hst, step="mid", color=NEUTRAL, alpha=0.6, lw=0,
                                label=pc.LABEL[k])
            else:
                ax.step(mids, hst, where="mid", color=colours[k], lw=1.4, label=pc.LABEL[k])
        ax.set_xscale("log")
        ax.set_xlabel("Polygon size (ha)")
        ax.set_title(title, loc="left")
        ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, decimals=0))
        ax.set_xticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
        ax.grid(axis="y", color=pc.GRIDLINE, lw=0.5)
        ax.set_axisbelow(True)
        panel_label(ax, "ab"[j])
        ax.yaxis.set_major_locator(mticker.MultipleLocator(0.05))
        if j == 0:
            ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
            ax.legend(frameon=False, loc="upper left", handlelength=1.4, fontsize=6.5)

    rows = ["phase1", "volume", "height", "species", "fri"]
    cols = [("volume", "Volume"), ("height", "Top\nheight"), ("species", "Species\nmix")]
    m = np.array([[r_squared(pc.stands(rk), pc.attribute(ck)) for ck, _ in cols] for rk in rows])
    ax = fig.add_subplot(gs[2])
    cmap = LinearSegmentedColormap.from_list("b", pc.BLUE_RAMP)
    ax.imshow(m, cmap=cmap, vmin=0.55, vmax=0.9, aspect="auto")
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            # Bold: the best of the three phase-2 stand sets for this attribute.
            best = i in (1, 2, 3) and m[i, j] == m[1:4, j].max()
            ax.text(j, i, f"{m[i, j]:.2f}", ha="center", va="center", fontsize=7,
                    fontweight="bold" if best else "regular",
                    color="white" if m[i, j] > 0.75 else INK)
    ax.set_xticks(range(len(cols)), [c[1] for c in cols])
    ax.set_yticks(range(len(rows)), [f"{pc.LABEL[r]}\n({len(sizes.get(r, np.bincount(pc.stands(r).ravel())[1:].nonzero()[0])):,})"
                                     for r in rows], fontsize=6.5)
    ax.tick_params(length=0)
    ax.xaxis.tick_top()
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title("Variance explained by polygons (R²)", loc="left")
    panel_label(ax, "c", pad=24)
    pc.save(fig, "fig5_sizes_variance")
    return m


if __name__ == "__main__":
    pc.style()
    which = sys.argv[1:] or ["1", "2", "3", "4", "5"]
    for w in which:
        out = globals()[f"fig{w}"]()
        if out is not None:
            print(out)
