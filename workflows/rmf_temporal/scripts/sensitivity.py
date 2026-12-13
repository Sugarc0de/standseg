"""Analyses asked for in the co-author review of the JAG draft.

1. Sensitivity to the change-detection thresholds, one at a time around
   the published setting (VARIANTS), and the T1 map built as the
   independent baseline builds it.
2. The update module started from the inventory (FRI) polygons instead of a
   segmentation at T1.
3. Current practice: static FRI polygons, and FRI polygons with the C2C
   harvest areas overlaid as they are cut.
4. One table of the same metrics for all of them.

Every variant runs into sensitivity/<name>/ with its own change/ maps/ work/;
inputs/ holds hard links to temporal/inputs (re-written only where a variant
changes them). temporal/ itself is never written.

    python sensitivity.py cache            # filtered series, once (~10 min)
    python sensitivity.py check            # base change masks == temporal/change
    python sensitivity.py masks            # stage 1: change masks for the 3 x 3 grid
    python sensitivity.py run NAME [...]   # stage 2: full runs of chosen variants, or 'all'
    python sensitivity.py fri              # update module from the FRI polygons
    python sensitivity.py overlay          # static FRI, FRI + harvest overlay
    python sensitivity.py metrics          # -> sensitivity/metrics.csv, strategies.csv
"""
import csv
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
import temporal as tp
import validate as vl          # imported while tp.OUT is the published run:
import validate_change as vc   # their paths are fixed at import

ROOT = tp.HERE / "sensitivity"
CACHE = ROOT / "cache"
BASE = tp.OUT
CONFIRM_VARS = ("lor", "cover", "dens")
LIDAR_DATE = "2018-07-14"
DATES = ["2016-07-01", "2018-07-14", "2019-07-13", "2023-04-02", "2023-07-09"]
FINAL = "2023-10-01"

# Change-detection thresholds, one at a time around the published 50 Mg/ha
# or 50% (a loss/gain must exceed max(LOSS_ABS, LOSS_REL x level)); and
# "t1_attr", the published setting with phase 1 at T1 on the four attributes
# instead of Landsat, so its T1 map is the independent 2016 map.
VARIANTS = {
    "abs_30": {"LOSS_ABS": 30.0},
    "abs_70": {"LOSS_ABS": 70.0},
    "rel_30": {"LOSS_REL": 0.3},
    "rel_70": {"LOSS_REL": 0.7},
    "t1_attr": {},
}
# Stage 1: every combination of these, change masks only.
GRID_ABS = (30.0, 50.0, 70.0)    # Mg/ha
GRID_REL = (0.3, 0.5, 0.7)
for a in GRID_ABS:
    for r in GRID_REL:
        VARIANTS.setdefault(f"grid_{a:.0f}_{r * 100:.0f}", {"LOSS_ABS": a, "LOSS_REL": r})
DEFAULTS = {k: getattr(tp, k) for v in VARIANTS.values() for k in v}


def configure(name, out):
    """Reset temporal.py to the published setting, then apply the variant."""
    for k, v in DEFAULTS.items():
        setattr(tp, k, v)
    for k, v in VARIANTS.get(name, {}).items():
        setattr(tp, k, v)
    tp.OUT = out


def run_dates():
    ds = tp.dates()
    return ds[ds.index(tp.T1):]


def forest():
    return tp.read(BASE / "inputs" / "forest.tif").astype(bool)


# ---- 1. cache ---------------------------------------------------------------

def cache():
    """Spatially filtered series from T1 on, as detect_change sees them."""
    CACHE.mkdir(parents=True, exist_ok=True)
    f = forest()
    i1 = tp.dates().index(tp.T1)
    for var in ("agb", *CONFIRM_VARS):
        if (CACHE / f"{var}.npy").exists() and np.load(CACHE / f"{var}.npy", mmap_mode="r").dtype == np.float32:
            continue
        t0 = time.time()
        st = tp.spatial_median(tp.load_series(var), f)[i1:]
        np.save(CACHE / f"{var}.npy", st.astype(np.float32))
        print(f"{var}: {st.shape} in {time.time() - t0:.0f} s", flush=True)


def detect(out):
    """tp.detect_change for the current constants, from the cache."""
    run = run_dates()
    f = forest()
    h, w = f.shape
    drop = np.zeros((len(run), h, w), bool)
    rise = np.zeros((len(run), h, w), bool)
    for var in CONFIRM_VARS:
        tp.confirm_shifts(np.load(CACHE / f"{var}.npy").astype(np.float32), 0, run, drop, rise)
    tp.detect_change(np.load(CACHE / "agb.npy"), 0, run, f, (drop, rise))


def check():
    """The cache path must reproduce the published change masks exactly."""
    out = ROOT / "check"
    configure("base", out)
    link_inputs(out)
    detect(out)
    bad = 0
    for d in run_dates()[1:]:
        a, b = tp.read(out / "change" / f"change_{d}.tif"), tp.read(BASE / "change" / f"change_{d}.tif")
        bad += int((a != b).sum())
    print(f"pixels differing from temporal/change: {bad:,}")


def masks():
    """Stage 1. Change masks for every threshold pair, and what they would do
    to the published T1 map (the thresholds do not change it): area flagged,
    agreement with C2C harvesting, T1 polygons touched (re-drawn at least once)
    and untouched (kept as they are: the persistence the design guarantees)."""
    harvest, ryear, valid = vc.reference()
    f = forest()
    area = f & valid
    ref_ = (harvest, ryear, area, harvest & area & np.isin(ryear, list(vc.YEARS)),
            harvest & area & (ryear == 2016))
    s0 = tp.read(BASE / "maps" / f"seg_{tp.T1}.tif")
    n0 = np.bincount(s0.ravel())
    ids = np.flatnonzero(n0[1:] > 0) + 1
    rows = []
    for a in GRID_ABS:
        for r in GRID_REL:
            name = f"grid_{a:.0f}_{r * 100:.0f}"
            out = ROOT / name
            t0 = time.time()
            if not (out / "change" / f"change_{FINAL}.tif").exists():
                configure(name, out)
                detect(out)
                configure("base", BASE)
            ever = np.zeros(f.shape, bool)
            kinds = np.zeros(4)
            for d in run_dates()[1:]:
                c = tp.read(out / "change" / f"change_{d}.tif")
                ever |= c > 0
                kinds += np.bincount(c.ravel(), minlength=4)[:4]
            touched = np.zeros(len(n0), bool)
            touched[np.unique(s0[ever & (s0 > 0)])] = True
            row = {"loss_abs": a, "loss_rel": r, **change_metrics(out, ref_),
                   "changed_ha_ever": ever.sum() * 0.09, "loss_ha": kinds[1] * 0.09, "gain_ha": kinds[2] * 0.09,
                   "regrowth_ha": kinds[3] * 0.09, "t1_polygons_updated": int(touched[ids].sum()),
                   "t1_polygons_untouched_share": 1 - touched[ids].mean(),
                   "t1_area_untouched_share": n0[ids][~touched[ids]].sum() / n0[ids].sum()}
            rows.append(row)
            print(f"{name}: {time.time() - t0:.0f} s  " + "  ".join(
                f"{k} {v:,.3f}" if isinstance(v, float) else f"{k} {v}" for k, v in row.items()), flush=True)
    write(ROOT / "masks.csv", rows)


# ---- variant runs -------------------------------------------------------------

def link_inputs(out):
    """inputs/ as hard links to the published inputs (no copy, no admin)."""
    dst = out / "inputs"
    dst.mkdir(parents=True, exist_ok=True)
    for p in (BASE / "inputs").iterdir():
        q = dst / p.name
        if not q.exists():
            os.link(p, q)


def segment(out, t1_map=None, t1_attr=False):
    """tp.run, with the T1 map optionally given (FRI) or from the attributes."""
    run = run_dates()
    work, maps = out / "work", out / "maps"
    work.mkdir(parents=True, exist_ok=True)
    maps.mkdir(exist_ok=True)
    f = forest()
    t0 = time.time()
    if t1_map is None:
        image, args = ((out / "inputs" / f"attr_p1_{run[0]}.tif", tp.P1_ATTR) if t1_attr
                       else (out / "inputs" / "landsat_2016.tif", tp.P1_LANDSAT))
        micro = tp.phase1_masked(image, f, run[0], work, args)
        seg, nontreed = tp.phase2(micro, run[0], work)
        seg, nontreed = tp.similarity_merge(seg, run[0], None)
    else:
        seg, nontreed = t1_map, tp.nontreed_ids(t1_map, run[0])
    tp.save(maps, run[0], seg, nontreed, None)
    print(f"  {run[0]}: T1 {len(np.unique(seg)) - 1:,} segments ({time.time() - t0:.0f} s)", flush=True)
    for d in run[1:]:
        mask = tp.read(out / "change" / f"change_{d}.tif") > 0
        if mask.any():
            micro = tp.phase1_masked(out / "inputs" / f"attr_p1_{d}.tif", mask, d, work, tp.P1_ATTR)
            seg, nontreed = tp.phase2(tp.overlay(seg, micro, mask), d, work)
            seg, nontreed = tp.similarity_merge(seg, d, mask)
        tp.save(maps, d, seg, nontreed, None)
    print(f"  {run[-1]}: {len(np.unique(seg)) - 1:,} segments ({time.time() - t0:.0f} s total)", flush=True)


def run_variant(name):
    out = ROOT / name
    configure(name, out)
    t0 = time.time()
    link_inputs(out)
    detect(out)
    print(f"{name}: change masks in {time.time() - t0:.0f} s", flush=True)
    segment(out, t1_attr=name == "t1_attr")
    configure("base", BASE)


# ---- 2. update module from the FRI polygons --------------------------------------

def fri_t1():
    """FRI productive-forest polygons on the 30 m grid, inside the forest.
    Forest the FRI does not cover: gaps under 2 ha join the nearest polygon,
    larger ones become polygons of their own (connected parts)."""
    f = forest()
    fri = vl.fri_30m().astype(np.uint32)
    fri[~f] = 0
    gap = f & (fri == 0)
    lab, n = ndimage.label(gap, structure=np.ones((3, 3)))
    size = np.bincount(lab.ravel())
    small = (size < 22)[lab] & gap
    _, (iy, ix) = ndimage.distance_transform_edt(fri == 0, return_indices=True)
    fri[small] = fri[iy[small], ix[small]]
    big = gap & ~small
    fri[big] = lab[big].astype(np.uint32) + fri.max()
    _, fri = np.unique(fri, return_inverse=True)   # dense ids, 0 stays 0
    fri = fri.reshape(f.shape).astype(np.uint32)
    print(f"FRI T1: {len(np.unique(fri)) - 1:,} polygons; uncovered forest {gap.sum() * 0.09:,.0f} ha "
          f"({small.sum() * 0.09:,.0f} ha joined to neighbours, {big.sum() * 0.09:,.0f} ha as own polygons)")
    return fri


def fri_run():
    out = ROOT / "fri_init"
    configure("base", out)
    link_inputs(out)
    (out / "change").mkdir(parents=True, exist_ok=True)
    for d in run_dates()[1:]:   # same change masks as the published run
        q = out / "change" / f"change_{d}.tif"
        if not q.exists():
            os.link(BASE / "change" / f"change_{d}.tif", q)
    segment(out, t1_map=fri_t1())
    configure("base", BASE)


# ---- 3. current practice ---------------------------------------------------------

def overlay_maps():
    """Static FRI, and FRI with C2C harvesting since 2015 (after the newest
    FRI photography) overlaid up to each evaluation year."""
    out = ROOT / "fri_overlay" / "maps"
    out.mkdir(parents=True, exist_ok=True)
    fri = fri_t1()
    harvest, ryear, valid = vc.reference()
    f = forest()
    for d in DATES + [FINAL]:
        cut = harvest & valid & f & (ryear >= 2015) & (ryear <= int(d[:4]))
        lab, n = ndimage.label(cut, structure=np.ones((3, 3)))
        size = np.bincount(lab.ravel())
        lab[(size < tp.MIN_PATCH)[lab]] = 0   # as small as our change patches
        cut = lab > 0
        seg = tp.overlay(fri, lab, cut)
        tp.write_tif(out / f"seg_{d}.tif", seg, "uint32", nodata=0)
        print(f"FRI + harvest {d}: {cut.sum() * 0.09:,.0f} ha overlaid, {len(np.unique(seg)) - 1:,} polygons")
    tp.write_tif(ROOT / "fri_overlay" / "fri_static.tif", fri, "uint32", nodata=0)


# ---- 4. metrics -------------------------------------------------------------------

def attr_stack(d):
    import rasterio
    with rasterio.open(BASE / "inputs" / f"attr_p1_{d}.tif") as src:
        a = src.read().astype(np.float32)
    a[:, ~forest()] = np.nan
    return a


def persistent_share(s0, s1):
    """Share of T1 segments (and of their area) with identical pixels later."""
    m = s0 > 0
    a, b = s0[m].astype(np.int64), s1[m].astype(np.int64)
    n0, n1 = np.bincount(a), np.bincount(b)
    key = a * (int(b.max()) + 1) + b
    k, c = np.unique(key, return_counts=True)
    i, j = k // (int(b.max()) + 1), k % (int(b.max()) + 1)
    same = (c == n0[i]) & (c == n1[j])
    ids = np.flatnonzero(n0[1:] > 0) + 1
    return same.sum() / len(ids), c[same].sum() / m.sum()


def change_metrics(root, ref_):
    harvest, ryear, area, ref, ref16 = ref_
    oy = vc.ours(root)
    det = (oy > 0) & area
    p = (det & (ref | ref16)).sum() / det.sum()
    r = (det & ref).sum() / ref.sum()
    pp, pr = vc.patch_scores(vc.patches(ref), det, vc.patches(det), ref | ref16)
    both = det & ref
    return {"detected_ha": det.sum() * 0.09, "pixel_P": p, "pixel_R": r, "pixel_F1": 2 * p * r / (p + r),
            "patch_R": pr, "dated_1yr": np.mean(np.abs(oy[both] - ryear[both]) <= 1)}


def seg_metrics(get, root=None, att=None):
    """Counts, fit to the four attributes at the evaluation dates, and at the
    lidar date the fit to the reference attributes. `get(d)` returns a map."""
    f = forest()
    row = {}
    for d in DATES:
        s = get(d)
        row[f"n_{d[:7]}"] = len(np.unique(s)) - 1
        row[f"r2_{d[:7]}"] = vl.r_squared(s, attr_stack(d))
    s18 = get(LIDAR_DATE)
    for an, a in att.items():
        key = {"Lorey's height": "lor", "Basal area": "ba", "Species composition": "sp"}[an]
        row[f"r2_ref_{key}"] = vl.r_squared(s18, a)
        row[f"mi_ref_{key}"] = vl.morans_i(s18, a)
    if root is not None:
        s0, s1 = get(DATES[0]), tp.read(root / "maps" / f"seg_{FINAL}.tif")
        row["persist_segs"], row["persist_area"] = persistent_share(s0, s1)
        ever = np.zeros(f.shape, bool)
        for d in run_dates()[1:run_dates().index("2023-07-09") + 1]:
            ever |= tp.read(root / "change" / f"change_{d}.tif") > 0
        calm = ~ndimage.binary_dilation(ever, iterations=2) & f
        row["boundary_stable"] = vl.stability(s0, get("2023-07-09"), calm)
        row["n_final"] = len(np.unique(s1)) - 1
    return row


def metrics():
    harvest, ryear, valid = vc.reference()
    f = forest()
    area = f & valid
    ref_ = (harvest, ryear, area, harvest & area & np.isin(ryear, list(vc.YEARS)),
            harvest & area & (ryear == 2016))
    att = {k: v for k, v in vl.attributes().items() if k != "Top height"}
    for k in att:
        if att[k].ndim == 3:
            att[k][:, ~f] = np.nan
        else:
            att[k][~f] = np.nan

    rows = []
    names = ["published"] + [n for n in VARIANTS if (ROOT / n / "maps" / f"seg_{FINAL}.tif").exists()]
    for name in names:
        root = BASE if name == "published" else ROOT / name
        t0 = time.time()
        row = {"run": name, **{k: v for k, v in VARIANTS.get(name, {}).items() if not k.startswith("P1")}}
        row.update(change_metrics(root, ref_))
        row.update(seg_metrics(lambda d, r=root: tp.read(r / "maps" / f"seg_{d}.tif"), root, att))
        rows.append(row)
        print(f"{name}: {time.time() - t0:.0f} s  " + "  ".join(
            f"{k} {v:.3f}" if isinstance(v, float) else f"{k} {v}" for k, v in row.items() if k != "run"), flush=True)
    write(ROOT / "metrics.csv", rows)

    strat = []
    sets = {"Temporal (published)": lambda d: tp.read(BASE / "maps" / f"seg_{d}.tif"),
            "Independent per date": lambda d: tp.read(BASE / "validate" / f"indep_{d}.tif")}
    if (ROOT / "t1_attr" / "maps" / f"seg_{FINAL}.tif").exists():
        sets["Temporal, T1 from attributes"] = lambda d: tp.read(ROOT / "t1_attr" / "maps" / f"seg_{d}.tif")
    if (ROOT / "fri_init" / "maps" / f"seg_{FINAL}.tif").exists():
        sets["Temporal, T1 = FRI polygons"] = lambda d: tp.read(ROOT / "fri_init" / "maps" / f"seg_{d}.tif")
    if (ROOT / "fri_overlay" / "fri_static.tif").exists():
        static = tp.read(ROOT / "fri_overlay" / "fri_static.tif")
        sets["FRI, static"] = lambda d: static
        sets["FRI + harvest overlay"] = lambda d: tp.read(ROOT / "fri_overlay" / "maps" / f"seg_{d}.tif")
    # harvest blocks to outline: C2C harvesting 2017-2022, patches >= 2 ha
    blocks = vc.patches(harvest & area & np.isin(ryear, range(2017, 2023)), min_px=22)
    for name, get in sets.items():
        row = {"strategy": name, **seg_metrics(get, None, att)}
        s0, s1 = get(DATES[0]), get(FINAL) if name != "Independent per date" else None
        if s1 is not None:
            segs, area_share = persistent_share(s0, s1)
            row["t1_polygons_modified"] = int(round((1 - segs) * (len(np.unique(s0)) - 1)))
            row["t1_area_modified_ha"] = (1 - area_share) * (s0 > 0).sum() * 0.09
        s23 = get("2023-07-09")
        best, nb = vc.block_iou(s23, blocks)
        outline, fill, per = vc.block_fit(s23, blocks, f)
        row.update({"blocks_median_iou": float(np.median(best)), "blocks_outline_on_boundary": outline,
                    "blocks_area_in_inside_segments": fill})
        strat.append(row)
        print(f"{name}: " + "  ".join(f"{k} {v:.3f}" if isinstance(v, float) else f"{k} {v}"
                                      for k, v in row.items() if k != "strategy"), flush=True)
    write(ROOT / "strategies.csv", strat)


def write(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, keys)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path}")


if __name__ == "__main__":
    cmd, *rest = sys.argv[1:]
    if cmd == "run":
        for n in ([n for n in VARIANTS if not n.startswith("grid_")] if rest == ["all"] else rest):
            if (ROOT / n / "maps" / f"seg_{FINAL}.tif").exists():
                print(f"{n}: done already")
                continue
            run_variant(n)
    else:
        {"cache": cache, "check": check, "masks": masks, "fri": fri_run, "overlay": overlay_maps, "metrics": metrics}[cmd]()
