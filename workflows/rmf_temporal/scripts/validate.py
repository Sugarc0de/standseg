"""Validation of the temporal segmentation.

2. Baseline: segment each date independently (full phase 1 + phase 2 on AGB)
   and compare boundary stability in unchanged forest against the
   temporally consistent run.
3. Homogeneity against attributes never used to build the segments (2018
   lidar ABA, species composition), for the temporal segments, an independent
   segmentation, the inventory polygons and random tessellations.

    python validate.py baseline     # independent segmentations
    python validate.py metrics      # tables
    python validate.py figure
"""
import csv
import sys
from pathlib import Path

import numpy as np
import rasterio
from rasterio.features import rasterize
from rasterio.warp import Resampling, reproject
from rasterio.windows import Window
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
import inventory_sizes as inv
import paper_common as pc
import temporal as tp

V = tp.OUT / "validate"
INDEP = ["2016-07-01", "2018-07-14", "2019-07-13", "2023-04-02", "2023-07-09"]
LIDAR_DATE = "2018-07-14"
PAIRS = [("2016-07-01", "2019-07-13"), ("2016-07-01", "2023-07-09"), ("2023-04-02", "2023-07-09")]
ABA = {"Top height": "top_height", "Lorey's height": "lor", "Basal area": "ba_ha"}


def seg_temporal(d):
    return tp.read(tp.OUT / "maps" / f"seg_{d}.tif")


def seg_indep(d):
    return tp.read(V / f"indep_{d}.tif")


# ---- 2. baseline ------------------------------------------------------------

def baseline():
    """Full AGB segmentation at each date, as if no earlier map existed."""
    V.mkdir(parents=True, exist_ok=True)
    forest = tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool)
    for d in INDEP:
        work = V / f"work_{d}"
        work.mkdir(exist_ok=True)
        micro = tp.phase1_masked(tp.OUT / "inputs" / f"attr_p1_{d}.tif", forest, d, work, tp.P1_ATTR)
        seg, _ = tp.phase2(micro, d, work)
        seg, _ = tp.similarity_merge(seg, d, None)   # same pipeline as the temporal T1
        tp.write_tif(V / f"indep_{d}.tif", seg, "uint32", nodata=0)
        print(f"independent {d}: {len(np.unique(seg)) - 1:,} segments")


def changed_between(d0, d1):
    ds = tp.dates()
    run = ds[ds.index(tp.T1):]
    ever = np.zeros(tp.grid()[2], bool)
    for d in run[run.index(d0) + 1:run.index(d1) + 1]:
        ever |= tp.read(tp.OUT / "change" / f"change_{d}.tif") > 0
    return ever


def edges(s):
    return ((s[:, :-1] != s[:, 1:]) & (s[:, :-1] > 0) & (s[:, 1:] > 0),
            (s[:-1] != s[1:]) & (s[:-1] > 0) & (s[1:] > 0))


def stability(a, b, calm):
    ok = (calm[:, :-1] & calm[:, 1:], calm[:-1] & calm[1:])
    ea, eb = edges(a), edges(b)
    both = sum((x & y & o).sum() for x, y, o in zip(ea, eb, ok))
    either = sum(((x | y) & o).sum() for x, y, o in zip(ea, eb, ok))
    return both / either


# ---- 3. independent attributes ----------------------------------------------

def on_grid(src_path, bands=None, nodata=None):
    """Average a 20 m layer onto the 30 m AGB grid. The ABA files carry a
    wrong CRS tag and the species file says WGS 84; all are UTM 17N on the
    same lattice family, so the grid's own CRS is used for the source."""
    t, crs, (h, w) = tp.grid()
    with rasterio.open(src_path) as d:
        idx = bands or list(range(1, d.count + 1))
        out = np.full((len(idx), h, w), np.nan, np.float32)
        for k, b in enumerate(idx):
            a = d.read(b).astype(np.float32)
            if nodata is not None:
                a[a == nodata] = np.nan
            if d.nodata is not None:
                a[a == d.nodata] = np.nan
            a[a < -1e30] = np.nan
            reproject(a, out[k], src_transform=d.transform, src_crs=crs, src_nodata=np.nan,
                      dst_transform=t, dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.average)
    return out


def attributes():
    cache = V / "attributes.npz"
    if cache.exists():
        z = np.load(cache)
        return {k: z[k] for k in z.files}
    out = {name: on_grid(pc.ABA / f"RMF_20m_T130cm_{f}_FOR.tif")[0] for name, f in ABA.items()}
    sp = on_grid(pc.SPCOMP, nodata=0)
    sp[:, ~(np.nansum(sp, 0) > 0.5)] = np.nan
    out["Species composition"] = sp
    np.savez_compressed(cache, **out)
    return out


def fri_30m():
    path = V / "fri_30m.tif"
    if not path.exists():
        t, crs, shape = tp.grid()
        polytype = inv.read_dbf(Path(f"{pc.FRI}.dbf"), ["POLYTYPE"])["POLYTYPE"]
        shapes = (({"type": "Polygon", "coordinates": rings}, i + 1)
                  for i, rings in enumerate(pc.read_shp_polygons(pc.FRI))
                  if rings and polytype[i] == "FOR")
        a = rasterize(shapes, out_shape=shape, transform=t, fill=0, dtype="uint32")
        tp.write_tif(path, a, "uint32", nodata=0)
    return tp.read(path)


def random_tessellation(n, forest, seed):
    """Voronoi cells around n random forest pixels, clipped to the forest."""
    rng = np.random.default_rng(seed)
    idx = rng.choice(np.flatnonzero(forest), n, replace=False)
    seeds = np.zeros(forest.shape, np.uint32)
    seeds.ravel()[idx] = np.arange(1, n + 1, dtype=np.uint32)
    _, (iy, ix) = ndimage.distance_transform_edt(seeds == 0, return_indices=True)
    lab = seeds[iy, ix]
    lab[~forest] = 0
    return lab


def r_squared(lab, values):
    vals = values if values.ndim == 3 else values[None]
    ok = (lab > 0) & np.isfinite(vals).all(0)
    l = lab[ok]
    n = np.bincount(l)
    keep = n > 0
    tot = within = 0.0
    for b in vals:
        x = b[ok].astype(np.float64)
        s, s2 = np.bincount(l, weights=x), np.bincount(l, weights=x * x)
        tot += ((x - x.mean()) ** 2).sum()
        within += (s2[keep] - s[keep] ** 2 / n[keep]).sum()
    return 1 - within / tot


def morans_i(lab, values):
    """Moran's I of segment means over segment adjacency, weighted by shared
    boundary length (mean over bands for a multi-band attribute). Low or
    negative: neighbouring segments differ, i.e. not over-split."""
    vals = values if values.ndim == 3 else values[None]
    ok = (lab > 0) & np.isfinite(vals).all(0)
    l = np.where(ok, lab, 0)
    n = np.bincount(l.ravel())
    pairs = []
    for a, b in ((l[:, :-1], l[:, 1:]), (l[:-1], l[1:])):
        m = (a != b) & (a > 0) & (b > 0)
        pairs.append(np.stack([np.minimum(a[m], b[m]), np.maximum(a[m], b[m])], 1))
    pairs = np.concatenate(pairs).astype(np.int64)
    key = pairs[:, 0] * (int(l.max()) + 1) + pairs[:, 1]
    key, w = np.unique(key, return_counts=True)
    i, j = key // (int(l.max()) + 1), key % (int(l.max()) + 1)
    out = []
    for b in vals:
        s = np.bincount(l.ravel(), weights=np.where(ok, b, 0).ravel(), minlength=len(n))
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = s / n
        ids = np.flatnonzero(n[1:] > 0) + 1
        z = mean - mean[ids].mean()
        num = (w * z[i] * z[j]).sum() * 2
        den = (z[ids] ** 2).sum()
        out.append(len(ids) / (2 * w.sum()) * num / den)
    return float(np.mean(out))


def metrics():
    V.mkdir(parents=True, exist_ok=True)
    forest = tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool)

    # 2. stability, temporal vs independent
    rows2 = []
    for d0, d1 in PAIRS:
        calm = ~ndimage.binary_dilation(changed_between(d0, d1), iterations=2) & forest
        st = stability(seg_temporal(d0), seg_temporal(d1), calm)
        si = stability(seg_indep(d0), seg_indep(d1), calm)
        rows2.append((d0, d1, st, si))
        print(f"{d0} -> {d1}: boundaries unchanged away from change  temporal {st:.1%}  independent {si:.1%}")
    agb = {}
    for d in INDEP:
        with rasterio.open(tp.OUT / "inputs" / f"attr_p1_{d}.tif") as src:
            agb[d] = src.read().astype(np.float32)
    rows2b = []
    for d in INDEP:
        a = np.where(forest, agb[d], np.nan)   # all four attributes
        t_, i_ = seg_temporal(d), seg_indep(d)
        rows2b.append((d, len(np.unique(t_)) - 1, len(np.unique(i_)) - 1, r_squared(t_, a), r_squared(i_, a)))
        print(f"{d}: AGB R2 temporal {rows2b[-1][3]:.3f} ({rows2b[-1][1]:,})  independent {rows2b[-1][4]:.3f} ({rows2b[-1][2]:,})")
    with open(V / "baseline_stability.csv", "w", newline="") as f:
        csv.writer(f).writerows([("from", "to", "temporal_unchanged", "independent_unchanged"), *rows2])
    with open(V / "baseline_agb_r2.csv", "w", newline="") as f:
        csv.writer(f).writerows([("date", "n_temporal", "n_independent", "r2_temporal", "r2_independent"), *rows2b])

    # 3. homogeneity against independent attributes, at the lidar date
    att = attributes()
    t_seg, i_seg, fri = seg_temporal(LIDAR_DATE), seg_indep(LIDAR_DATE), fri_30m()
    fri[~forest] = 0
    sets = {
        "Temporal segments": t_seg,
        "Independent segmentation": i_seg,
        "Inventory polygons": fri,
        "Random, same count as temporal": random_tessellation(len(np.unique(t_seg)) - 1, forest, 1),
        "Random, same count as inventory": random_tessellation(len(np.unique(fri)) - 1, forest, 2),
    }
    rows3 = []
    for name, lab in sets.items():
        n = len(np.unique(lab[lab > 0]))
        for an, a in att.items():
            r2, mi = r_squared(lab, a), morans_i(lab, a)
            rows3.append((name, n, an, r2, mi))
            print(f"{name:32s} {n:7,d}  {an:20s} R2 {r2:.3f}  Moran's I {mi:+.3f}")
    with open(V / "homogeneity.csv", "w", newline="") as f:
        csv.writer(f).writerows([("polygons", "n", "attribute", "r2", "morans_i"), *rows3])


# ---- figures ------------------------------------------------------------------

def figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    import smooth
    from make_figures import map_axes, panel_label
    from temporal_figures import WIN, loss_history, pick_window

    pc.style()
    stab = list(csv.DictReader(open(V / "baseline_stability.csv")))
    r2a = list(csv.DictReader(open(V / "baseline_agb_r2.csv")))
    hom = list(csv.DictReader(open(V / "homogeneity.csv")))

    # Fig V1: charts
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6), gridspec_kw=dict(wspace=0.45, hspace=0.6))
    ax = axes[0, 0]
    lab = [f"{r['from'][:7]} → {r['to'][:7]}" for r in stab]
    y = np.arange(len(stab))[::-1]
    ax.barh(y + 0.18, [100 * float(r["temporal_unchanged"]) for r in stab], 0.34, color=pc.BLUE, label="Temporal (this method)")
    ax.barh(y - 0.18, [100 * float(r["independent_unchanged"]) for r in stab], 0.34, color=pc.ORANGE, label="Independent per date")
    for yi, r in zip(y, stab):
        ax.text(100 * float(r["temporal_unchanged"]) + 1, yi + 0.18, f"{100 * float(r['temporal_unchanged']):.1f}%", va="center", fontsize=6.5, color=pc.INK2)
        ax.text(100 * float(r["independent_unchanged"]) + 1, yi - 0.18, f"{100 * float(r['independent_unchanged']):.1f}%", va="center", fontsize=6.5, color=pc.INK2)
    ax.set_yticks(y, lab, fontsize=6.5)
    ax.set_xlim(0, 118)
    ax.set_xlabel("Boundaries unchanged away from change (%)")
    ax.set_title("Boundary stability", loc="left")
    ax.legend(frameon=False, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=2)
    ax.tick_params(axis="y", length=0)

    ax = axes[0, 1]
    x = [np.datetime64(r["date"]) for r in r2a]
    ax.plot(x, [float(r["r2_temporal"]) for r in r2a], "o-", color=pc.BLUE, ms=4, lw=1.4)
    ax.plot(x, [float(r["r2_independent"]) for r in r2a], "s-", color=pc.ORANGE, ms=4, lw=1.4)
    ax.set_ylim(0.75, 0.97)
    ax.set_ylabel("R², four attributes")
    ax.set_title("Attribute variance explained, same date", loc="left")
    ax.grid(axis="y", color=pc.GRIDLINE, lw=0.5)
    ax.xaxis.set_major_locator(matplotlib.dates.YearLocator(2))
    ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%Y"))

    sets = ["Temporal segments", "Independent segmentation", "Inventory polygons",
            "Random, same count as temporal", "Random, same count as inventory"]
    style = {sets[0]: (pc.BLUE, "o", True), sets[1]: (pc.ORANGE, "s", True), sets[2]: (pc.AQUA, "D", True),
             sets[3]: (pc.MUTED, "o", False), sets[4]: (pc.MUTED, "^", False)}
    atts = ["Top height", "Lorey's height", "Basal area", "Species composition"]
    for ax, col, title, lim in ((axes[1, 0], "r2", "Variance explained (R²), 2018", (0.58, 0.88)),
                                (axes[1, 1], "morans_i", "Moran's I of neighbouring segment means", (0.55, 0.85))):
        yy = np.arange(len(atts))[::-1]
        for s in sets:
            c, m, filled = style[s]
            v = [float(next(r[col] for r in hom if r["polygons"] == s and r["attribute"] == a)) for a in atts]
            ax.scatter(v, yy, marker=m, s=26, facecolors=c if filled else "white", edgecolors=c, lw=1.1, zorder=3,
                       label=f"{s} ({int(next(r['n'] for r in hom if r['polygons'] == s)):,})")
        ax.set_yticks(yy, atts, fontsize=6.8)
        ax.set_xlim(*lim)
        ax.grid(axis="x", color=pc.GRIDLINE, lw=0.5)
        ax.set_title(title, loc="left")
        ax.tick_params(axis="y", length=0)
    axes[1, 0].legend(frameon=False, fontsize=6.2, loc="upper center", bbox_to_anchor=(1.15, -0.2), ncol=2)
    for ax, s in zip(axes.ravel(), "abcd"):
        panel_label(ax, s)
    pc.save(fig, "figV1_validation")

    # Fig V2: boundary change 2016 -> 2023 away from detected change, both methods
    d0, d1 = "2016-07-01", "2023-07-09"
    calm = ~ndimage.binary_dilation(changed_between(d0, d1), iterations=2)
    forest_all = tp.read(tp.OUT / "inputs" / "forest.tif") > 0
    # A well-forested window with little detected change: the point is what
    # happens to boundaries where nothing happened.
    h, w = calm.shape
    best, (r, c) = -1, (0, 0)
    for rr in range(WIN, h - 2 * WIN, WIN // 2):
        for cc in range(WIN, w - 2 * WIN, WIN // 2):
            f = forest_all[rr:rr + WIN, cc:cc + WIN]
            score = (f & calm[rr:rr + WIN, cc:cc + WIN]).mean()
            if f.mean() > 0.85 and score > best:
                best, (r, c) = score, (rr, cc)
    win = (slice(r, r + WIN), slice(c, c + WIN))
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.0), gridspec_kw=dict(wspace=0.05))
    for ax, (name, get) in zip(axes, (("Temporal (this method)", seg_temporal), ("Independent per date", seg_indep))):
        a, b = get(d0)[win], get(d1)[win]
        ea, eb = edges(a), edges(b)
        cw = calm[win]
        okm = (cw[:, :-1] & cw[:, 1:], cw[:-1] & cw[1:])
        kept = [x & y & o for x, y, o in zip(ea, eb, okm)]
        gone = [x & ~y & o for x, y, o in zip(ea, eb, okm)]
        new = [~x & y & o for x, y, o in zip(ea, eb, okm)]
        bg = np.ones((WIN, WIN, 3))
        bg[tp.read(tp.OUT / "inputs" / "forest.tif")[win] > 0] = (0.93, 0.93, 0.91)
        bg[~cw & (tp.read(tp.OUT / "inputs" / "forest.tif")[win] > 0)] = (0.98, 0.86, 0.80)
        ax.imshow(bg, extent=(0, WIN, WIN, 0), interpolation="nearest")
        for (rt, dn), colr, lw in ((kept, pc.MUTED, 0.4), (gone, pc.ORANGE, 0.7), (new, pc.BLUE, 0.7)):
            ax.add_collection(LineCollection(pc.segments(rt, dn), colors=colr, linewidths=lw))
        st = stability(get(d0), get(d1), calm & tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool))
        ax.set_title(f"{name}: {st:.1%} unchanged", loc="left", fontsize=8)
        ax.set_xlim(0, WIN), ax.set_ylim(WIN, 0), ax.set_aspect("equal")
        map_axes(ax, 1 / (WIN * 30 / 20))
    for ax, s in zip(axes, "ab"):
        panel_label(ax, s)
    fig.legend(handles=[plt.Line2D([], [], color=pc.MUTED, lw=1, label="boundary in both 2016 and 2023"),
                        plt.Line2D([], [], color=pc.ORANGE, lw=1.5, label="2016 only (removed)"),
                        plt.Line2D([], [], color=pc.BLUE, lw=1.5, label="2023 only (new)"),
                        matplotlib.patches.Patch(color=(0.98, 0.86, 0.80), label="detected change (excluded)")],
               loc="lower center", ncol=4, frameon=False, fontsize=6.5, bbox_to_anchor=(0.5, -0.02))
    pc.save(fig, "figV2_boundary_stability_map")


if __name__ == "__main__":
    {"baseline": baseline, "metrics": metrics, "figure": figure}[sys.argv[1]]()
