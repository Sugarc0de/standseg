"""Temporally consistent stand segmentation from quarterly forest attributes.

After Ye et al. (2025, IEEE GRSL 22:2506005), adapted to what is available
here: one Landsat image at time 1 (2016), and quarterly structure layers
2016-2023 (AGB, Lorey's height, canopy cover, stem density) with no change
product, so change is detected from the series itself.

  T1 (2016-07-01): phase 1 on Landsat 2016 (6 bands), phase 2 on the four
                   attributes.
  Each later date Tn:
    1. change mask: persistent, spatially coherent AGB loss or gain that at
       least one other attribute confirms, plus regrowth back into treed
       (see detect_change)
    2. phase 1 on the attributes at Tn, inside the mask only (standseg -M)
    3. overlay on the Tn-1 map: covered segments replaced, uncovered kept,
       the uncovered parts of partly covered segments split off as their own
    4. phase 2 on the attributes at Tn over the combined map (standseg --rmap)
  Segments with under half their pixels treed (AGB >= 20 Mg/ha) are labelled
  non-treed.

Everything is on the 30 m AGB grid.

    python temporal.py prep      # inputs + change masks
    python temporal.py run       # the segmentation loop
    python temporal.py stats     # per-date summary
"""
import csv
import glob
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject
from scipy import ndimage

# Working folder: inputs under data/, every output beside it (see the README).
# Set RMF_WORKDIR to put it outside the repository; the default, work/, is
# gitignored. The engine is this repository's release build unless
# STANDSEG_EXE names another.
REPO = Path(__file__).resolve().parents[3]
HERE = Path(os.environ.get("RMF_WORKDIR") or Path(__file__).resolve().parents[1] / "work")
DATA = HERE / "data"
EXE = Path(os.environ.get("STANDSEG_EXE") or REPO / "target" / "release"
           / ("standseg.exe" if os.name == "nt" else "standseg"))
SERIES = DATA / "rasters"
LANDSAT = SERIES / "proxies_fitted" / "SRef_UTM17S_2016_fitted_proxy_v2.dat"
OUT = HERE / "temporal"
T1 = "2016-07-01"

# Attributes and their fixed scaling (value -> DN 255), the same at every
# date, so a DN means the same thing every time. Equal weight in the
# distances: each is stretched over its own range.
ATTRS = {"agb": 300.0,    # Mg/ha
         "lor": 30.0,     # m
         "cover": 100.0,  # %
         "dens": 3000.0}  # stems/ha
AGB_MAX = ATTRS["agb"]
NONTREED = 20.0          # Mg/ha; below this a pixel counts as non-treed

# Change detection
WINDOW = 4               # dates (one year) either side of a candidate change
MIN_WINDOW = 2           # need at least this many dates on each side
LOSS_ABS, LOSS_REL = 50.0, 0.5   # shift must exceed max(abs, rel * level)
MIN_PATCH = 11           # pixels (~1 ha at 30 m), 8-connected
SPATIAL_MEDIAN = 3       # px; spatial median on every AGB date (1 = off)
HOLE_MAX = 11            # px; holes up to this size inside a change patch are filled
REGROW_TO = 35.0         # Mg/ha; regrowth must reach this (hysteresis above NONTREED)
REGROW_RISE = 15.0       # Mg/ha; and rise by at least this
CONFIRM_REL = 0.25       # an AGB loss/gain must be matched by a >=25% shift
                         # in the same direction in at least one other attribute

# Segmentation, scaled from the 20 m runs to 30 m pixels
P1_LANDSAT = ["-t", "50", "-m", "1", "-n", "3,3,36"]  # 6 bands at 1-255; 36 px = 3.24 ha cap
P1_ATTR = ["-t", "40", "-m", "1", "-n", "3,3,36"]    # 4 bands at 1-255 (sqrt 4 x the 1-band 20)
N2 = "22,5556"                                       # 2 ha floor, 500 ha ceiling
# Similarity merge after phase 2 (merge.py): Ward cost threshold in DN^2 x px
# of the four scaled attributes, chosen by the Johnson & Xie global score on
# the T1 map (merge.py sweep). 0 turns the step off.
MERGE_COST = 17636.0


def dates():
    ds = sorted(Path(f).stem[4:] for f in glob.glob(str(SERIES / "agb-*.tif")))
    return ds


def grid():
    with rasterio.open(SERIES / f"agb-{T1}.tif") as d:
        return d.transform, d.crs, (d.height, d.width)


def write_tif(path, arr, dtype, nodata=None):
    t, crs, (h, w) = grid()
    with rasterio.open(path, "w", driver="GTiff", width=w, height=h, count=1 if arr.ndim == 2 else arr.shape[0],
                       dtype=dtype, crs=crs, transform=t, nodata=nodata,
                       compress="none" if dtype == "uint8" else "deflate") as o:
        if arr.ndim == 2:
            o.write(arr.astype(dtype), 1)
        else:
            o.write(arr.astype(dtype))


def read(path):
    with rasterio.open(path) as d:
        return d.read(1)


def scale(x, vmax=AGB_MAX):
    return np.round(1 + 254 * np.clip(x / vmax, 0, 1)).astype(np.uint8)


def load_series(var):
    return np.stack([read(SERIES / f"{var}-{d}.tif") for d in dates()]).astype(np.float32)


# ---- prep ------------------------------------------------------------------

def prep():
    ds = dates()
    i1 = ds.index(T1)
    run = ds[i1:]
    (OUT / "inputs").mkdir(parents=True, exist_ok=True)
    t, crs, (h, w) = grid()

    # Forest: valid in every attribute at every date.
    forest = np.ones((h, w), bool)
    for var in ATTRS:
        forest &= np.isfinite(load_series(var)).all(0)
    write_tif(OUT / "inputs" / "forest.tif", forest, "uint8")
    print(f"grid {w} x {h} at 30 m, forest {forest.mean():.1%}; {len(run)} dates from {T1}")

    # Each attribute's "state" at each date: median of this and the next
    # WINDOW-1 dates. The products jump between imputed values from quarter to
    # quarter; the median keeps a level that persists and drops the flips.
    u8 = {}
    drop = np.zeros((len(run), h, w), bool)
    rise = np.zeros((len(run), h, w), bool)
    for var, vmax in ATTRS.items():
        stack = spatial_median(load_series(var), forest)
        u8[var] = np.zeros((len(run), h, w), np.uint8)
        for k in range(len(run)):
            j = i1 + k
            st = np.median(stack[j:min(len(ds), j + WINDOW)], 0)
            u8[var][k] = np.where(forest, scale(np.nan_to_num(st), vmax), 0)
            if var == "agb":
                p2 = u8[var][k].copy()
                p2[st < NONTREED] = 0   # the treed / non-treed label
                write_tif(OUT / "inputs" / f"agb_p2_{run[k]}.tif", p2, "uint8", nodata=0)
                write_tif(OUT / "inputs" / f"agb_p1_{run[k]}.tif", u8[var][k], "uint8", nodata=0)
        if var == "agb":
            agb_stack = stack
        else:
            confirm_shifts(stack, i1, run, drop, rise)
        print(f"  {var}: done")
    for k, d in enumerate(run):
        write_tif(OUT / "inputs" / f"attr_p1_{d}.tif", np.stack([u8[v][k] for v in ATTRS]), "uint8", nodata=0)

    detect_change(agb_stack, i1, run, forest, (drop, rise))
    prep_landsat(forest)


def confirm_shifts(stack, i1, run, drop, rise):
    """OR into drop / rise where this attribute's one-year level shifts by at
    least CONFIRM_REL, with the same windows detect_change uses."""
    st = stack[i1:]
    n = st.shape[0]
    for k in range(1, len(run)):
        before = np.median(st[max(0, k - WINDOW):k], 0)
        after = np.median(st[k:min(n, k + WINDOW)], 0)
        with np.errstate(invalid="ignore", divide="ignore"):
            rel = (after - before) / np.maximum(np.maximum(before, after), 1e-6)
        drop[k] |= rel <= -CONFIRM_REL
        rise[k] |= rel >= CONFIRM_REL


def spatial_median(stack, forest):
    """SPATIAL_MEDIAN x SPATIAL_MEDIAN median of every date. Non-forest pixels
    are first filled from the nearest forest pixel, so water and roads do not
    bleed into stand edges. The imputed layers are noisy pixel to pixel as
    well as quarter to quarter."""
    if SPATIAL_MEDIAN <= 1:
        return stack
    _, (iy, ix) = ndimage.distance_transform_edt(~forest, return_indices=True)
    out = np.empty_like(stack)
    for t in range(stack.shape[0]):
        out[t] = ndimage.median_filter(stack[t][iy, ix], size=SPATIAL_MEDIAN)
        out[t][~forest] = np.nan
    return out


def clean_mask(code, forest):
    """Close one-pixel gaps and fill holes up to HOLE_MAX inside change
    patches; filled pixels take the change type of the nearest change pixel.
    Larger unchanged areas enclosed by change are left alone."""
    m = code > 0
    if not m.any():
        return code
    closed = ndimage.binary_closing(m, structure=np.ones((3, 3)))
    filled = ndimage.binary_fill_holes(closed)
    holes, n = ndimage.label(filled & ~closed)
    if n:
        big = np.bincount(holes.ravel()) > HOLE_MAX
        big[0] = False
        filled &= ~big[holes]
    add = filled & ~m & forest
    if add.any():
        _, (iy, ix) = ndimage.distance_transform_edt(~m, return_indices=True)
        code = code.copy()
        code[add] = code[iy[add], ix[add]]
    return code


def detect_change(stack, i1, run, forest, confirm=None):
    """Per date: 0 none, 1 loss, 2 gain, 3 regrowth into treed.

    `stack` is AGB. With `confirm` (drop, rise per date, from the other
    attributes), an AGB loss or gain counts only where another attribute
    shifts the same way: a harvest drops height, cover and density too, an
    imputation flip in AGB alone does not.

    Only dates from T1 on are used: the first quarters of 2016 shift across
    the whole area (the product spinning up), which reads as change. A date
    needs MIN_WINDOW dates on each side, so the first update that can carry
    change is T1 + 2 quarters and the last date cannot be confirmed."""
    (OUT / "change").mkdir(parents=True, exist_ok=True)
    stack, i1 = stack[i1:], 0
    ds_all = stack.shape[0]
    deltas, levels = [], []
    for k in range(len(run)):
        j = i1 + k
        before = np.median(stack[max(0, j - WINDOW):j], 0) if j > 0 else np.full(stack.shape[1:], np.nan)
        after = np.median(stack[j:min(ds_all, j + WINDOW)], 0)
        deltas.append(after - before)
        levels.append((before, after))
    deltas = np.stack(deltas)
    absd = np.nan_to_num(np.abs(deltas), nan=0)
    rows = []
    # Regrowth only where there is something to regrow: land non-treed at T1,
    # or a loss detected earlier. Without this, stands that sit near the
    # non-treed line read as regrowth whenever they wobble across it.
    eligible = (levels[0][1] < NONTREED) & forest
    for k, d in enumerate(run):
        if k == 0:
            continue
        before, after = levels[k]
        code = np.zeros(forest.shape, np.uint8)
        if min(k, ds_all - k) < MIN_WINDOW:
            write_tif(OUT / "change" / f"change_{d}.tif", code, "uint8")
            rows.append((d, 0, 0, 0))
            print(f"{d}: too close to the series end to confirm change")
            continue
        thr = np.maximum(LOSS_ABS, LOSS_REL * np.maximum(before, after))
        # Date each event once: where the shift peaks among neighbouring dates.
        peak = absd[k] >= absd[k - 1]
        if k + 1 < len(run):
            peak &= absd[k] >= absd[k + 1]
        loss = (deltas[k] <= -thr) & peak & forest
        gain = (deltas[k] >= thr) & peak & forest
        if confirm is not None:
            loss &= confirm[0][k]
            gain &= confirm[1][k]
        regrow = (eligible & (before < NONTREED) & (after >= REGROW_TO)
                  & (after - before >= REGROW_RISE) & forest & ~gain)
        code[gain], code[regrow], code[loss] = 2, 3, 1
        code = clean_mask(code, forest)
        # Keep only spatially coherent patches: disturbance comes in patches,
        # imputation noise in single pixels.
        lab, n = ndimage.label(code > 0, structure=np.ones((3, 3)))
        if n:
            size = np.bincount(lab.ravel())
            small = size < MIN_PATCH
            small[0] = True
            code[small[lab]] = 0
        eligible |= code == 1
        write_tif(OUT / "change" / f"change_{d}.tif", code, "uint8")
        n_f = forest.sum()
        rows.append((d, *(int((code == c).sum()) for c in (1, 2, 3))))
        print(f"{d}: loss {rows[-1][1] / n_f:.2%}  gain {rows[-1][2] / n_f:.2%}  regrowth {rows[-1][3] / n_f:.2%}")
    with open(OUT / "change" / "change_summary.csv", "w", newline="") as f:
        csv.writer(f).writerows([("date", "loss_px", "gain_px", "regrowth_px"), *rows])


def prep_landsat(forest):
    """Landsat 2016 (6 bands, reflectance x 10000) onto the AGB grid, each band
    stretched to 1-255 over the forest. The two grids are offset by half a
    pixel, hence bilinear."""
    t, crs, (h, w) = grid()
    out = np.full((6, h, w), np.nan, np.float32)
    with rasterio.open(LANDSAT) as d:
        for i in range(6):
            src = d.read(i + 1).astype(np.float32)
            src[src == 65535] = np.nan
            reproject(src, out[i], src_transform=d.transform, src_crs=d.crs, src_nodata=np.nan,
                      dst_transform=t, dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.bilinear)
    ok = forest & np.isfinite(out).all(0)
    u8 = np.zeros(out.shape, np.uint8)
    for i in range(6):
        lo, hi = np.percentile(out[i][ok], [1, 99])
        u8[i][ok] = np.round(1 + 254 * np.clip((out[i][ok] - lo) / (hi - lo), 0, 1))
    write_tif(OUT / "inputs" / "landsat_2016.tif", u8, "uint8", nodata=0)
    print(f"Landsat 2016 on the AGB grid: {ok.sum() / forest.sum():.1%} of forest covered")
    if ok.sum() < forest.sum():
        print(f"  {forest.sum() - ok.sum():,} forest pixels have no Landsat data; phase 1 leaves them unsegmented")


# ---- region-map I/O for standseg --------------------------------------------

def write_rmap(path, lab):
    """ENVI uint32 region map with map info, as standseg --rmap reads it."""
    t, crs, (h, w) = grid()
    lab.astype("<u4").tofile(path)
    wkt = crs.to_wkt(version="WKT1_GDAL")
    Path(f"{path}.hdr").write_text(
        "ENVI\n"
        f"samples = {w}\nlines   = {h}\nbands   = 1\nheader offset = 0\n"
        "file type = ENVI Standard\ndata type = 13\ninterleave = bsq\nbyte order = 0\n"
        "data ignore value = 0\n"
        f"map info = {{UTM, 1, 1, {t.c}, {t.f}, {t.a}, {-t.e}, 17, North, NAD83, units=Meters}}\n"
        f"coordinate system string = {{{wkt}}}\n")


def read_rmap(path):
    """Region map as uint32, whatever width standseg wrote it at (it picks
    the narrowest that holds the ids: ENVI data type 1, 12 or 13)."""
    _, _, shape = grid()
    hdr = Path(f"{path}.hdr").read_text()
    code = int(hdr.split("data type")[1].split("=")[1].split()[0])
    dtype = {1: "u1", 12: "<u2", 13: "<u4"}[code]
    return np.fromfile(path, dtype).reshape(shape).astype(np.uint32)


def standseg(args, log):
    with open(log, "w") as f:
        r = subprocess.run([str(EXE), *args], stdout=f, stderr=subprocess.STDOUT)
    if r.returncode:
        raise RuntimeError(f"standseg failed, see {log}")


def newest(pattern):
    hits = [p for p in glob.glob(pattern) if not p.endswith(".hdr")]
    return max(hits, key=lambda p: Path(p).stat().st_mtime)


# ---- the loop ---------------------------------------------------------------

def phase2(combined, d, work):
    """Segment development on AGB(d), then labelling; returns (labels,
    nontreed ids).

    As in the paper: every segment is developed, treed or not, and a segment
    is labelled non-treed afterwards if under half its pixels are treed. So
    phase 2 is given the attribute stack with no zeros (attr_p1), not AGB
    with non-treed zeroed, which standseg would drop before developing."""
    write_rmap(work / "combined.rmap", combined)
    for p in work.glob("p2.armap.*"):
        p.unlink()
    standseg(["--rmap", str(work / "combined.rmap"), "--stage2", str(OUT / "inputs" / f"attr_p1_{d}.tif"),
              "--n2", N2, "-o", "p2", "--outdir", str(work)], work / f"phase2_{d}.log")
    out = read_rmap(newest(str(work / "p2.armap.[0-9]*")))
    lost = (out == 0) & (combined > 0)   # should not happen inside the forest
    out[lost] = combined[lost]
    treed = read(OUT / "inputs" / f"agb_p2_{d}.tif") > 0
    n = np.bincount(out.ravel())
    t = np.bincount(out.ravel(), weights=treed.ravel(), minlength=len(n))
    ids = np.flatnonzero(n)
    ids = ids[ids > 0]
    nontreed = ids[t[ids] < 0.5 * n[ids]].astype(np.uint32)
    return out, nontreed


def phase1_masked(image, mask, d, work, args):
    """Micro-segments inside mask only; labels 0 outside."""
    write_tif(work / "mask.tif", mask, "uint8")
    for p in work.glob("p1.*map.*"):
        p.unlink()
    standseg([*args, "-M", str(work / "mask.tif"), "-o", "p1", "--outdir", str(work), str(image)],
             work / f"phase1_{d}.log")
    lab = read_rmap(newest(str(work / "p1.armap.[0-9]*")))
    lab[~mask] = 0
    return lab


def overlay(prev, micro, mask):
    """The paper's three rules. Covered segments are replaced by the new
    micro-segments; uncovered ones kept; the uncovered remainder of a partly
    covered segment split into its connected parts, each its own segment."""
    out = prev.copy()
    nxt = int(prev.max()) + 1
    m = micro > 0
    out[m] = micro[m].astype(np.uint32) + nxt
    nxt = int(out.max()) + 1
    touched = np.unique(prev[mask & (prev > 0)])
    remain = np.where(mask, 0, prev)
    objs = ndimage.find_objects(remain)
    for sid in touched:
        sl = objs[sid - 1] if sid - 1 < len(objs) else None
        if sl is None:
            continue
        part = remain[sl] == sid
        lab, n = ndimage.label(part)
        if n > 1:
            # largest part keeps the id, the others get new ones
            sizes = np.bincount(lab.ravel())[1:]
            keep = sizes.argmax() + 1
            sub = out[sl]
            for k in range(1, n + 1):
                if k != keep:
                    sub[lab == k] = nxt
                    nxt += 1
    return out


def run():
    ds = dates()
    run_ds = ds[ds.index(T1):]
    work = OUT / "work"
    maps = OUT / "maps"
    work.mkdir(parents=True, exist_ok=True)
    maps.mkdir(exist_ok=True)
    forest = read(OUT / "inputs" / "forest.tif").astype(bool)

    # T1: Landsat phase 1 over the whole forest, then phase 2 on AGB.
    micro = phase1_masked(OUT / "inputs" / "landsat_2016.tif", forest, run_ds[0], work, P1_LANDSAT)
    seg, nontreed = phase2(micro, run_ds[0], work)
    seg, nontreed = similarity_merge(seg, run_ds[0], None)
    save(maps, run_ds[0], seg, nontreed, np.zeros_like(forest))
    print(f"{run_ds[0]}: T1  {len(np.unique(seg)) - 1:,} segments")

    for d in run_ds[1:]:
        change = read(OUT / "change" / f"change_{d}.tif")
        mask = change > 0
        if not mask.any():
            seg_new, nontreed_new = seg, nontreed
        else:
            micro = phase1_masked(OUT / "inputs" / f"attr_p1_{d}.tif", mask, d, work, P1_ATTR)
            combined = overlay(seg, micro, mask)
            seg_new, nontreed_new = phase2(combined, d, work)
            seg_new, nontreed_new = similarity_merge(seg_new, d, mask)
        seg, nontreed = seg_new, nontreed_new
        save(maps, d, seg, nontreed, mask)
        print(f"{d}: changed {mask.sum():,} px  ->  {len(np.unique(seg)) - 1:,} segments")


def similarity_merge(seg, d, mask):
    """Ward merge of similar neighbours (merge.py); with `mask`, only merges
    that involve a segment re-drawn this date. Returns (labels, nontreed)."""
    if MERGE_COST <= 0:
        return seg, nontreed_ids(seg, d)
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import merge
    with rasterio.open(OUT / "inputs" / f"attr_p1_{d}.tif") as src:
        feats = src.read().astype(np.float64)
    treed = (read(OUT / "inputs" / f"agb_p2_{d}.tif") > 0).astype(np.float64)
    seg = merge.ward_merge(seg, feats, treed, MERGE_COST, mask)
    return seg, nontreed_ids(seg, d)


def nontreed_ids(seg, d):
    treed = read(OUT / "inputs" / f"agb_p2_{d}.tif") > 0
    n = np.bincount(seg.ravel())
    t = np.bincount(seg.ravel(), weights=treed.ravel(), minlength=len(n))
    ids = np.flatnonzero(n)
    ids = ids[ids > 0]
    return ids[t[ids] < 0.5 * n[ids]].astype(np.uint32)


def save(maps, d, seg, nontreed, mask):
    write_tif(maps / f"seg_{d}.tif", seg, "uint32", nodata=0)
    np.save(maps / f"nontreed_{d}.npy", nontreed)


# ---- stats ------------------------------------------------------------------

def stats():
    ds = dates()
    run_ds = ds[ds.index(T1):]
    ever = None
    rows = []
    for d in run_ds:
        seg = read(OUT / "maps" / f"seg_{d}.tif")
        if d != run_ds[0]:
            c = read(OUT / "change" / f"change_{d}.tif") > 0
            ever = c if ever is None else ever | c
        n = np.bincount(seg.ravel())
        ids = np.flatnonzero(n)
        ids = ids[ids > 0]
        # perimeter in pixel edges (staircase), for the shape index p / (4 sqrt a)
        edges = np.zeros_like(n)
        for a_, b_ in ((seg[:, :-1], seg[:, 1:]), (seg[:-1, :], seg[1:, :])):
            diff = a_ != b_
            np.add.at(edges, a_[diff], 1)
            np.add.at(edges, b_[diff], 1)
        # segment touching the raster edge undercounts its perimeter; minor
        area_px = n[ids]
        si = edges[ids] / (4 * np.sqrt(area_px))
        nontreed = set(np.load(OUT / "maps" / f"nontreed_{d}.npy").tolist())
        treed = np.array([i not in nontreed for i in ids])
        if ever is not None:
            dist_share = np.bincount(seg.ravel(), weights=ever.ravel(), minlength=len(n))[ids] / area_px
        else:
            dist_share = np.zeros(len(ids))
        post = dist_share > 0.5
        for grp, sel in (("undisturbed", treed & ~post), ("post-disturbance", treed & post),
                         ("non-treed", ~treed)):
            if sel.any():
                rows.append((d, grp, int(sel.sum()), float(area_px[sel].mean() * 0.09),
                             float(si[sel].mean()), float(area_px[sel].sum() * 0.09)))
    with open(OUT / "stats.csv", "w", newline="") as f:
        csv.writer(f).writerows([("date", "group", "segments", "mean_area_ha", "mean_shape_index",
                                  "total_ha"), *rows])
    for r in rows:
        print(f"{r[0]}  {r[1]:17s} {r[2]:7,d} segs  mean {r[3]:6.1f} ha  SI {r[4]:.2f}  total {r[5]:9,.0f} ha")


def change_only():
    ds = dates()
    i1 = ds.index(T1)
    run = ds[i1:]
    forest = read(OUT / "inputs" / "forest.tif").astype(bool)
    h, w = forest.shape
    drop = np.zeros((len(run), h, w), bool)
    rise = np.zeros((len(run), h, w), bool)
    for var in ATTRS:
        if var != "agb":
            confirm_shifts(spatial_median(load_series(var), forest), i1, run, drop, rise)
    detect_change(spatial_median(load_series("agb"), forest), i1, run, forest, (drop, rise))


if __name__ == "__main__":
    {"prep": prep, "change": change_only, "run": run, "stats": stats,
     "landsat": lambda: prep_landsat(read(OUT / "inputs" / "forest.tif").astype(bool))}[sys.argv[1]]()
