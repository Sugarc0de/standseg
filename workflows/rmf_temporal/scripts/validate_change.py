"""Validate the AGB-derived change and the post-harvest segments against
NTEMS C2C harvesting (annual, Landsat-based, independent of the AGB series).

Reference: C2C attribution Harvesting or Harvesting (low-confidence), dated by
the greatest-change year. Ours: loss (code 1) in the quarterly change masks,
dated by the calendar year of the quarter it was detected in.

    python validate_change.py           # tables + figure
"""
import csv
import sys
from pathlib import Path

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paper_common as pc
import temporal as tp

C2C = tp.DATA / "rasters"
OUT = tp.OUT / "validate"
RUNS = {"AGB only": tp.HERE / "temporal_agb", "Four attributes": tp.OUT}
YEARS = range(2017, 2024)
HARVEST = (2, 6)


def on_grid(path):
    """Nearest-neighbour onto the AGB grid (C2C sits half a pixel off it)."""
    t, crs, (h, w) = tp.grid()
    out = np.zeros((h, w), np.int32)
    with rasterio.open(path) as d:
        a = d.read(1).astype(np.int32)
        reproject(a, out, src_transform=d.transform, src_crs=crs, dst_transform=t, dst_crs=crs,
                  resampling=Resampling.nearest, src_nodata=None, dst_nodata=0)
    return out


def reference():
    att = on_grid(C2C / "change_attribution" / "Attribution_UTM17S_v2.dat")
    yr = on_grid(C2C / "change_metrics" / "SRef_17S_Greatest_Change_Year.dat")
    # -1 is C2C "no change", which must stay in the area: detected loss on it
    # is a false positive. Only 255 is nodata.
    valid = att != 255
    harvest = np.isin(att, HARVEST)
    return harvest, yr, valid


def ours(root):
    """Year of first detected loss per pixel (0 none)."""
    ds = tp.dates()
    run = ds[ds.index(tp.T1):]
    first = np.zeros(tp.grid()[2], np.int32)
    for d in run[1:]:
        c = tp.read(root / "change" / f"change_{d}.tif") == 1
        first[c & (first == 0)] = int(d[:4])
    return first


def patches(mask, min_px=11):
    lab, n = ndimage.label(mask, structure=np.ones((3, 3)))
    if n:
        size = np.bincount(lab.ravel())
        lab[(size < min_px)[lab]] = 0
    return lab


def patch_scores(ref_lab, det, det_lab, ref):
    """Share of reference patches at least half detected, and of detected
    patches at least half on reference."""
    n_ref = np.bincount(ref_lab.ravel())
    hit_ref = np.bincount(ref_lab.ravel(), weights=det.ravel(), minlength=len(n_ref))
    ids = np.flatnonzero(n_ref[1:] > 0) + 1
    recall = np.mean(hit_ref[ids] >= 0.5 * n_ref[ids])
    n_det = np.bincount(det_lab.ravel())
    hit_det = np.bincount(det_lab.ravel(), weights=ref.ravel(), minlength=len(n_det))
    ids = np.flatnonzero(n_det[1:] > 0) + 1
    precision = np.mean(hit_det[ids] >= 0.5 * n_det[ids])
    return precision, recall


def boundary_px(lab):
    b = np.zeros(lab.shape, bool)
    b[:, :-1] |= lab[:, :-1] != lab[:, 1:]
    b[:, 1:] |= lab[:, :-1] != lab[:, 1:]
    b[:-1] |= lab[:-1] != lab[1:]
    b[1:] |= lab[:-1] != lab[1:]
    return b


def block_fit(seg, blocks, forest):
    """Share of block outline within 30 m of a segment boundary, share of
    block area in segments at least 80% inside the block, segments per block."""
    nb = np.bincount(blocks.ravel())
    ids = np.flatnonzero(nb[1:] > 0) + 1
    bb = boundary_px(blocks) & (blocks > 0) & forest
    outline = (bb & ndimage.binary_dilation(boundary_px(seg))).sum() / bb.sum()
    m = int(seg.max()) + 1
    key = blocks.astype(np.int64) * m + seg
    k, c = np.unique(key[(blocks > 0) & (seg > 0)], return_counts=True)
    b, sg = k // m, k % m
    inside = c >= 0.8 * np.bincount(seg.ravel())[sg]
    cov = np.bincount(b[inside], weights=c[inside], minlength=len(nb))[ids] / nb[ids]
    per = np.bincount(b[inside], minlength=len(nb))[ids]
    return outline, np.average(cov, weights=nb[ids]), float(np.median(per[per > 0]))


def block_iou(seg, blocks):
    """For each harvest block, IoU with the segment that overlaps it most."""
    ok = blocks > 0
    pairs = blocks[ok].astype(np.int64) * (int(seg.max()) + 1) + seg[ok]
    key, inter = np.unique(pairs, return_counts=True)
    b, s = key // (int(seg.max()) + 1), key % (int(seg.max()) + 1)
    nb = np.bincount(blocks.ravel())
    ns = np.bincount(seg.ravel())
    iou = inter / (nb[b] + ns[s] - inter)
    best = np.zeros(len(nb))
    np.maximum.at(best, b, np.where(s > 0, iou, 0))
    ids = np.flatnonzero(nb[1:] > 0) + 1
    return best[ids], nb[ids]


def main():
    forest = tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool)
    harvest, ryear, valid = reference()
    area = forest & valid
    ref = harvest & area & np.isin(ryear, list(YEARS))
    # A C2C 2016 harvest may only show in our first confirmable quarter
    # (2017-01): counted as correct for precision, not required for recall.
    ref16 = harvest & area & (ryear == 2016)
    print(f"C2C harvesting {min(YEARS)}-{max(YEARS)} in our forest: {ref.sum() * 0.09:,.0f} ha")
    rows, timing, byyear = [], {}, {}
    for name, root in RUNS.items():
        oy = ours(root)
        det = (oy > 0) & area
        tp_ = (det & (ref | ref16)).sum()
        precision = tp_ / det.sum()
        recall = (det & ref).sum() / ref.sum()
        f1 = 2 * precision * recall / (precision + recall)
        pp, pr = patch_scores(patches(ref), det, patches(det), ref | ref16)
        both = det & ref
        dy = oy[both] - ryear[both]
        within1 = np.mean(np.abs(dy) <= 1)
        timing[name] = np.bincount(np.clip(dy + 3, 0, 6), minlength=7)
        byyear[name] = [(det & ref & (ryear == y)).sum() / max((ref & (ryear == y)).sum(), 1) for y in YEARS]
        rows.append((name, det.sum() * 0.09, precision, recall, f1, pp, pr, within1, np.median(dy)))
        print(f"{name:16s} detected {det.sum() * 0.09:8,.0f} ha  pixel P {precision:.2f} R {recall:.2f} F1 {f1:.2f}  "
              f"patch P {pp:.2f} R {pr:.2f}  dated within 1 yr {within1:.0%} (median offset {np.median(dy):+.0f} yr)")
        print("   recall by C2C year: " + "  ".join(f"{y} {r:.0%}" for y, r in zip(YEARS, byyear[name])))
    with open(OUT / "change_vs_c2c.csv", "w", newline="") as f:
        csv.writer(f).writerows([("run", "detected_ha", "pixel_precision", "pixel_recall", "pixel_f1",
                                  "patch_precision", "patch_recall", "dated_within_1yr", "median_year_offset"), *rows])

    # Do the segments outline the harvest blocks? Blocks: C2C harvest
    # 2017-2022 patches >= 2 ha (2023 too late to be in our last map).
    blocks = patches(harvest & area & np.isin(ryear, range(2017, 2023)), min_px=22)
    segsets = {
        "Final map 2023 (temporal + merge)": tp.read(tp.OUT / "maps" / "seg_2023-07-09.tif"),
        "Independent 2023": tp.read(OUT / "indep_2023-07-09.tif"),
        "Start map 2016 (before harvest)": tp.read(tp.OUT / "maps" / f"seg_{tp.T1}.tif"),
    }
    iou_rows, ious = [], {}
    for name, seg in segsets.items():
        best, nb = block_iou(seg, blocks)
        outline, fill, per = block_fit(seg, blocks, forest)
        ious[name] = (outline, fill)
        iou_rows.append((name, len(best), np.median(best), outline, fill, per))
        print(f"{name:34s} blocks {len(best):4d}  best-segment IoU {np.median(best):.2f}  outline on boundary {outline:.0%}  "
              f"area in segments >=80% inside {fill:.0%}  segments/block {per:.0f}")
    with open(OUT / "blocks_vs_segments.csv", "w", newline="") as f:
        csv.writer(f).writerows([("segments", "blocks", "median_best_iou", "outline_on_boundary",
                                  "area_in_inside_segments", "segments_per_block"), *iou_rows])
    figure(rows, timing, byyear, ious)


def figure(rows, timing, byyear, ious):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from make_figures import panel_label
    pc.style()
    cols = {"AGB only": pc.ORANGE, "Four attributes": pc.BLUE}
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.5), gridspec_kw=dict(wspace=0.55, width_ratios=[1.2, 1, 1, 1]))
    ax = axes[0]
    labels = ["Pixel\nP", "Pixel\nR", "Patch\nP", "Patch\nR"]
    x = np.arange(4)
    for k, r in enumerate(rows):
        v = [r[2], r[3], r[5], r[6]]
        ax.bar(x + (k - 0.5) * 0.38, v, 0.36, color=cols[r[0]], label=r[0])
    ax.set_xticks(x, labels, fontsize=6)
    ax.set_ylim(0, 1)
    ax.set_title("Against C2C harvesting", loc="left")
    ax.legend(frameon=False, fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=2)
    ax.grid(axis="y", color=pc.GRIDLINE, lw=0.5); ax.set_axisbelow(True)

    ax = axes[1]
    xs = np.arange(-3, 4)
    for k, (name, t) in enumerate(timing.items()):
        ax.bar(xs + (k - 0.5) * 0.4, t / t.sum(), 0.38, color=cols[name])
    ax.set_xticks(xs, ["≤-3", "", "-1", "0", "+1", "", "≥+3"], fontsize=6)
    ax.set_xlabel("Our year − C2C year")
    ax.set_title("Timing", loc="left")
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, decimals=0))
    ax.grid(axis="y", color=pc.GRIDLINE, lw=0.5); ax.set_axisbelow(True)

    ax = axes[2]
    for name, r in byyear.items():
        ax.plot(list(YEARS), r, "o-", color=cols[name], ms=3, lw=1.3)
    ax.set_ylim(0, 1)
    ax.set_title("Recall by C2C year", loc="left")
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, decimals=0))
    ax.set_xticks([2017, 2019, 2021, 2023])
    ax.grid(axis="y", color=pc.GRIDLINE, lw=0.5); ax.set_axisbelow(True)

    ax = axes[3]
    names = list(ious)
    short = ["Final\n2023", "Indep.\n2023", "Start\n2016"]
    fills = [ious[n][1] for n in names]
    ax.bar(range(3), fills, 0.6, color=[pc.BLUE, pc.MUTED, pc.NEUTRAL])
    for i, v in enumerate(fills):
        ax.text(i, v + 0.02, f"{v:.0%}", ha="center", fontsize=6.5, color=pc.INK2)
    ax.set_xticks(range(3), short, fontsize=6)
    ax.set_ylim(0, 1)
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, decimals=0))
    ax.set_title("Harvest blocks filled", loc="left")
    ax.grid(axis="y", color=pc.GRIDLINE, lw=0.5); ax.set_axisbelow(True)
    for a, s in zip(axes, "abcd"):
        panel_label(a, s)
    pc.save(fig, "figV4_change_vs_c2c")


if __name__ == "__main__":
    main()
