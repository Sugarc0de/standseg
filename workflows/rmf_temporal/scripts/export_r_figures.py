"""Export the data behind each paper figure for the R versions.

One directory per figure under workflows/rmf_temporal/figures/<fig>/data,
next to the R script that draws it (gitignored). Rasters are GeoTIFF on the 30 m grid (EPSG:26917) or a 90 m
block of it, tables are CSV, boundary lines are CSV of vertices in map
coordinates (line, x, y).

    python export_r_figures.py [fig1 fig3 ...]     # default: all
"""
import csv
import shutil
import sys
from pathlib import Path

import numpy as np
import rasterio
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
import method_figures as mf
import smooth
import temporal as tp
import temporal_figures as tf
import validate as vl
import validate_change as vc

R = Path(__file__).resolve().parents[1] / "figures"
DIRS = {"fig1": "fig1_study_area", "fig1s": "fig1_study_area_structure", "fig2": "fig2_workflow", "fig3": "fig3_change_vs_c2c",
        "fig4": "fig4_boundary_stability_map", "fig5": "fig5_validation",
        "fig6": "fig6_oversplitting_tradeoff", "fig7": "fig7_segment_evolution",
        "fig8": "fig8_segment_stats"}


def data_dir(fig):
    d = R / DIRS[fig] / "data"
    d.mkdir(parents=True, exist_ok=True)
    return d


def write_tif(path, arr, dtype, transform, nodata=None, names=None):
    _, crs, _ = tp.grid()
    arr = arr if arr.ndim == 3 else arr[None]
    with rasterio.open(path, "w", driver="GTiff", width=arr.shape[2], height=arr.shape[1], count=arr.shape[0],
                       dtype=dtype, crs=crs, transform=transform, nodata=nodata, compress="deflate") as o:
        o.write(arr.astype(dtype))
        for i, n in enumerate(names or []):
            o.set_band_description(i + 1, n)


def window_transform(r, c, block=1):
    t, _, _ = tp.grid()
    return t * rasterio.Affine.translation(c, r) * rasterio.Affine.scale(block)


def write_csv(path, header, rows):
    with open(path, "w", newline="") as f:
        csv.writer(f).writerows([header, *rows])


def copy(src, fig):
    shutil.copy(src, data_dir(fig) / Path(src).name)


# ---- figures ------------------------------------------------------------------

def fig1():
    d = data_dir("fig1")
    t, crs, (h, w) = tp.grid()
    B = mf.BLOCK
    hb, wb = h // B, w // B
    t90 = t * rasterio.Affine.scale(B)

    # Landsat SWIR1, NIR, red averaged to 90 m, reflectance x 10000, unstretched.
    from rasterio.warp import Resampling, reproject
    out = np.full((3, hb, wb), np.nan, np.float32)
    with rasterio.open(tp.LANDSAT) as src:
        for i, band in enumerate((5, 4, 3)):
            a = src.read(band).astype(np.float32)
            a[a == 65535] = np.nan
            reproject(a, out[i], src_transform=src.transform, src_crs=src.crs, src_nodata=np.nan,
                      dst_transform=t90, dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.average)
    write_tif(d / "landsat2016_swir1_nir_red_90m.tif", out, "float32", t90, nodata=np.nan,
              names=["SWIR1", "NIR", "red"])

    first = vc.ours(tp.OUT)
    yrs = mf.first_year_blocks(first)
    write_tif(d / "first_loss_year_90m.tif", np.nan_to_num(yrs, nan=0), "int16", t90, nodata=0)

    forest = tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool)
    fb = forest[:hb * B, :wb * B].reshape(hb, B, wb, B).mean((1, 3)) >= 0.5
    write_tif(d / "forest_90m.tif", fb, "uint8", t90)
    unit = mf.forest_unit()[::B, ::B][:hb, :wb]
    write_tif(d / "management_unit_90m.tif", unit, "uint8", t90)

    r7, c7 = tf.pick_window(tf.loss_history())
    r4, c4 = mf.calm_window()
    rows = []
    for name, (r, c) in (("Fig. 4", (r4, c4)), ("Fig. 7", (r7, c7))):
        x0, y1 = t * (c, r)
        x1, y0 = t * (c + tf.WIN, r + tf.WIN)
        rows.append((name, x0, x1, y0, y1))
    write_csv(d / "windows.csv", ("label", "xmin", "xmax", "ymin", "ymax"), rows)
    write_csv(d / "places.csv", ("name", "lon", "lat"), [("Timmins", *mf.TIMMINS)])


def fig1s():
    """Fig. 1, structure version: the image panel's data as in fig1, plus the
    2016 segments painted with their mean Lorey's height and volume."""
    d = data_dir("fig1s")
    for f in ("landsat2016_swir1_nir_red_90m.tif", "management_unit_90m.tif", "windows.csv", "places.csv"):
        shutil.copy(data_dir("fig1") / f, d / f)
    t, crs, (h, w) = tp.grid()
    B = mf.BLOCK
    hb, wb = h // B, w // B
    t90 = t * rasterio.Affine.scale(B)
    seg = tp.read(tp.OUT / "maps" / f"seg_{tp.T1}.tif").astype(np.int64)
    out = []
    for var in ("lor", "vol"):
        x = tp.read(tp.SERIES / f"{var}-{tp.T1}.tif").astype(np.float64)
        ok = (seg > 0) & np.isfinite(x)
        n = np.bincount(seg[ok], minlength=seg.max() + 1)
        s_ = np.bincount(seg[ok], weights=x[ok], minlength=seg.max() + 1)
        with np.errstate(invalid="ignore", divide="ignore"):
            img = (s_ / n)[seg]
        img[seg == 0] = np.nan
        # each 90 m block takes the segment at its centre: segment means are
        # constant within a segment, so this keeps boundaries sharp
        out.append(img[B // 2:hb * B:B, B // 2:wb * B:B])
    write_tif(d / "segment_structure_90m.tif", np.stack(out), "float32", t90, nodata=np.nan,
              names=["Lorey's height (m)", "Volume (m3/ha)"])


def fig3():
    d = data_dir("fig3")
    forest = tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool)
    harvest, ryear, valid = vc.reference()
    area = forest & valid
    ref = harvest & area & np.isin(ryear, list(vc.YEARS))
    timing, byyear = [], []
    for name, root in vc.RUNS.items():
        oy = vc.ours(root)
        det = (oy > 0) & area
        both = det & ref
        n = np.bincount(np.clip(oy[both] - ryear[both] + 3, 0, 6), minlength=7)
        for k, c in enumerate(n):
            timing.append((name, k - 3, int(c), c / n.sum()))
        for y in vc.YEARS:
            byyear.append((name, y, (det & ref & (ryear == y)).sum() / max((ref & (ryear == y)).sum(), 1)))
    write_csv(d / "timing.csv", ("run", "offset_years", "pixels", "share"), timing)
    write_csv(d / "recall_by_year.csv", ("run", "c2c_year", "recall"), byyear)
    copy(vc.OUT / "change_vs_c2c.csv", "fig3")
    copy(vc.OUT / "blocks_vs_segments.csv", "fig3")


def fig4():
    d = data_dir("fig4")
    r, c = mf.calm_window()
    win = (slice(r, r + tf.WIN), slice(c, c + tf.WIN))
    tw = window_transform(r, c)
    d0, d1 = "2016-07-01", "2023-07-09"
    for name, get in (("temporal", vl.seg_temporal), ("independent", vl.seg_indep)):
        for dd in (d0, d1):
            write_tif(d / f"segments_{name}_{dd[:4]}.tif", get(dd)[win], "uint32", tw, nodata=0)
    calm = ~ndimage.binary_dilation(vl.changed_between(d0, d1), iterations=2)
    write_tif(d / "change_buffer.tif", ~calm[win], "uint8", tw)
    write_tif(d / "forest.tif", tp.read(tp.OUT / "inputs" / "forest.tif")[win] > 0, "uint8", tw)
    copy(vl.V / "baseline_stability.csv", "fig4")


def fig5():
    for f in ("baseline_stability.csv", "baseline_agb_r2.csv", "homogeneity.csv"):
        copy(vl.V / f, "fig5")


def fig6():
    copy(tp.OUT / "merge" / "sweep.csv", "fig6")
    copy(tp.OUT / "merge" / "inventory.csv", "fig6")


def fig7():
    d = data_dir("fig7")
    ds = tf.run_dates()
    first = tf.loss_history()
    r, c = tf.pick_window(first)
    win = (slice(r, r + tf.WIN), slice(c, c + tf.WIN))
    tw = window_transform(r, c)
    f = first[win]
    ks = np.unique(f[f > 0])
    main = ks[np.argmax([(f == k).sum() for k in ks])]
    picks = [0, max(main - 1, 1), min(main + 2, len(ds) - 1), len(ds) - 1]

    agb, panels, lines = [], [], []
    for p, k in enumerate(picks, 1):
        dd = ds[k]
        a = tf.read(tp.OUT / "inputs" / f"agb_p1_{dd}.tif")[win].astype(np.float32)
        a = np.where(a == 0, np.nan, a * tp.AGB_MAX / 255)
        agb.append(a)
        seg = np.ascontiguousarray(tf.read(tp.OUT / "maps" / f"seg_{dd}.tif")[win])
        panels.append((p, dd, k, len(np.unique(seg[seg > 0]))))
        for i, (pts, _) in enumerate(smooth.smooth_lines(seg, nodata_edges=True), 1):
            for x, y in pts:
                mx, my = tw * (x, y)
                lines.append((p, i, round(mx, 2), round(my, 2)))
    write_tif(d / "agb_mg_ha.tif", np.stack(agb), "float32", tw, nodata=np.nan, names=[ds[k] for k in picks])
    # Date index of first detected loss (0 none); a panel at date index k
    # shows loss where 0 < value <= k.
    write_tif(d / "first_loss_index.tif", np.maximum(f, 0), "int16", tw)
    write_csv(d / "dates.csv", ("index", "date"), list(enumerate(ds)))
    write_csv(d / "panels.csv", ("panel", "date", "date_index", "segments"), panels)
    write_csv(d / "segment_lines.csv", ("panel", "line", "x", "y"), lines)


def fig8():
    copy(tp.OUT / "stats.csv", "fig8")


if __name__ == "__main__":
    which = sys.argv[1:] or ["fig1", "fig3", "fig4", "fig5", "fig6", "fig7", "fig8"]
    for name in which:
        globals()[name]()
        print(f"{name}: {data_dir(name)}")
    (R / DIRS["fig2"]).mkdir(parents=True, exist_ok=True)
