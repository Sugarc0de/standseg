"""Shared data and style for the paper figures.

Everything is on the 20 m forest-masked ABA grid (EPSG:2958). Attribute values
are the original physical units (m, m3/ha, proportions), not the 1-255 values
standseg was given.
"""
import os
import struct
from functools import lru_cache
from pathlib import Path

import matplotlib as mpl
import numpy as np
import rasterio
from rasterio.features import rasterize
from rasterio.windows import Window

HERE = Path(os.environ.get("RMF_WORKDIR") or Path(__file__).resolve().parents[1] / "work")  # as in temporal.py
DATA = HERE / "data"
ABA = DATA / "ABA layers SPL 2018"
SPCOMP = DATA / "species" / "rmf_spcomp.tif"
FRI = DATA / "FRI" / "RMF_PolygonForest"
GRID = HERE / "inputs" / "s2_rgb_20m.tif"
FRI_RASTER = HERE / "inputs" / "fri_for_20m.tif"
FIGS = HERE / "figures" / "paper"
PIX_HA = 0.04

STANDS = {
    "phase1": HERE / "phase1_min5" / "s2_min5.rmap",
    "volume": HERE / "phase2_min5" / "raster" / "V_ha.armap.23",
    "height": HERE / "phase2_min5" / "raster" / "top_height.armap.24",
    "species": HERE / "phase2_min5" / "raster" / "spcomp.armap.23",
}
LABEL = {"phase1": "Phase 1 segments", "volume": "Volume stands",
         "height": "Top-height stands", "species": "Species stands",
         "fri": "Inventory polygons"}

# Species bands: BF BW CE LA PJ PO PT SB SW. Folded to three groups plus
# "other" so a map never needs more than three categorical hues.
SPECIES = ["BF", "BW", "CE", "LA", "PJ", "PO", "PT", "SB", "SW"]
GROUPS = {"Black spruce": [7], "Hardwoods (BW, PO, PT)": [1, 5, 6],
          "Jack pine": [4], "Other conifers (BF, CE, LA, SW)": [0, 2, 3, 8]}

# Validated reference palette (dataviz skill, light mode).
INK, INK2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRIDLINE, AXIS, SURFACE = "#e1e0d9", "#c3c2b7", "#fcfcfb"
BLUE, ORANGE, AQUA, NEUTRAL = "#2a78d6", "#eb6834", "#1baf7a", "#c3c2b7"
GROUP_COLOURS = [BLUE, ORANGE, AQUA, NEUTRAL]
BLUE_RAMP = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
ORANGE_RAMP = ["#fde3d6", "#f9bfa3", "#f39770", "#eb6834", "#c94f1e", "#9c3a12", "#6e270a"]


def style():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Segoe UI", "Arial", "DejaVu Sans"],
        "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
        "axes.edgecolor": AXIS, "axes.linewidth": 0.6, "axes.labelcolor": INK2,
        "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
        "axes.titlecolor": INK, "axes.titleweight": "regular",
        "axes.spines.top": False, "axes.spines.right": False,
        "figure.facecolor": "white", "savefig.facecolor": "white",
        "pdf.fonttype": 42, "svg.fonttype": "none",
    })


def save(fig, name):
    FIGS.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIGS / f"{name}.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.03)
    print(f"wrote {FIGS / name}.pdf/.png")


@lru_cache
def grid():
    with rasterio.open(GRID) as d:
        return d.transform, d.crs, (d.height, d.width), d.read(1) > 0


@lru_cache
def attribute(name):
    """volume (m3/ha), height (m), or species (9 x H x W proportions)."""
    t, _, (h, w), valid = grid()
    if name == "species":
        with rasterio.open(SPCOMP) as d:
            col, row = int((t.c - d.transform.c) / 20), int((d.transform.f - t.f) / 20)
            sp = d.read(window=Window(col, row, w, h), boundless=True, fill_value=0)
        sp[:, ~valid | (sp.sum(0) == 0)] = np.nan
        return sp
    f = {"volume": "V_ha", "height": "top_height"}[name]
    with rasterio.open(ABA / f"RMF_20m_T130cm_{f}_FOR.tif") as d:
        a = d.read(1, masked=True).filled(np.nan).astype(np.float32)
    a[~valid] = np.nan
    return a


@lru_cache
def stands(name):
    _, _, shape, _ = grid()
    if name == "fri":
        return fri_raster()
    return np.fromfile(STANDS[name], np.uint32).reshape(shape)


def stand_mean(lab, values):
    """Per-stand mean of a 2-D value array, ignoring NaN; index = stand id."""
    ok = (lab > 0) & np.isfinite(values)
    n = np.bincount(lab[ok], minlength=lab.max() + 1)
    s = np.bincount(lab[ok], weights=values[ok], minlength=lab.max() + 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return s / n


def stand_image(lab, values):
    """Each pixel painted with its stand's mean."""
    m = stand_mean(lab, values)
    out = m[lab]
    out[lab == 0] = np.nan
    return out


def group_shares(sp):
    """Species proportions folded to GROUPS: len(GROUPS) x ..."""
    return np.stack([np.nansum(sp[i], axis=0) if len(i) > 1 else sp[i[0]]
                     for i in GROUPS.values()])


def leading_group_image(lab):
    """Each pixel painted with its stand's leading species group (0..3, -1 none)."""
    g = group_shares(attribute("species"))
    g[:, np.isnan(attribute("species")[0])] = np.nan
    means = np.stack([stand_mean(lab, gi) for gi in g])
    lead = np.where(np.isfinite(means).all(0), np.nanargmax(np.nan_to_num(means, nan=-1), 0), -1)
    out = lead[lab]
    out[lab == 0] = -1
    return out


# ---- inventory -------------------------------------------------------------

def read_shp_polygons(stem):
    """Yield the rings of each record of a polygon shapefile (no GDAL here)."""
    raw = Path(f"{stem}.shp").read_bytes()
    pos = 100
    while pos < len(raw):
        _, length = struct.unpack(">ii", raw[pos:pos + 8])
        rec = raw[pos + 8:pos + 8 + 2 * length]
        pos += 8 + 2 * length
        if struct.unpack("<i", rec[:4])[0] != 5:  # null shape
            yield []
            continue
        nparts, npts = struct.unpack("<ii", rec[36:44])
        parts = list(struct.unpack(f"<{nparts}i", rec[44:44 + 4 * nparts])) + [npts]
        pts = np.frombuffer(rec, "<f8", 2 * npts, 44 + 4 * nparts).reshape(-1, 2)
        yield [pts[parts[k]:parts[k + 1]].tolist() for k in range(nparts)]


def fri_raster():
    """FOR polygons burned onto the grid, value = dbf record index + 1."""
    if not FRI_RASTER.exists():
        import inventory_sizes as inv
        polytype = inv.read_dbf(Path(f"{FRI}.dbf"), ["POLYTYPE"])["POLYTYPE"]
        t, crs, shape, _ = grid()
        # Even-odd fill across all rings handles holes and multipart records.
        shapes = ((({"type": "Polygon", "coordinates": rings}), i + 1)
                  for i, rings in enumerate(read_shp_polygons(FRI))
                  if rings and polytype[i] == "FOR")
        a = rasterize(shapes, out_shape=shape, transform=t, fill=0, dtype="uint32")
        with rasterio.open(FRI_RASTER, "w", driver="GTiff", width=shape[1], height=shape[0],
                           count=1, dtype="uint32", crs=crs, transform=t, compress="deflate") as o:
            o.write(a, 1)
    with rasterio.open(FRI_RASTER) as d:
        return d.read(1)


# ---- boundaries as vector segments -----------------------------------------

def edges(lab):
    """Boolean right-edge (H x W-1) and lower-edge (H-1 x W) stand boundaries
    between two labelled pixels."""
    a, b = lab[:, :-1], lab[:, 1:]
    right = (a != b) & (a > 0) & (b > 0)
    a, b = lab[:-1, :], lab[1:, :]
    down = (a != b) & (a > 0) & (b > 0)
    return right, down


def segments(right, down):
    """Edge masks -> merged line segments in pixel coordinates (x, y)."""
    segs = []
    # vertical runs: right[r, c] is the line x = c + 1 from y = r to r + 1
    for c in range(right.shape[1]):
        col = right[:, c]
        if col.any():
            d = np.diff(np.r_[0, col.astype(np.int8), 0])
            for s, e in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)):
                segs.append(((c + 1, s), (c + 1, e)))
    for r in range(down.shape[0]):
        row = down[r]
        if row.any():
            d = np.diff(np.r_[0, row.astype(np.int8), 0])
            for s, e in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)):
                segs.append(((s, r + 1), (e, r + 1)))
    return segs


def pick_window(size=250):
    """A forested window with a varied species mix, away from the edges."""
    _, _, (h, w), valid = grid()
    lead = np.nanargmax(np.nan_to_num(group_shares(attribute("species")), nan=-1), 0)
    has = np.isfinite(attribute("species")[0])
    best, where = -1.0, (0, 0)
    for r in range(size, h - 2 * size, size // 2):
        for c in range(size, w - 2 * size, size // 2):
            v = valid[r:r + size, c:c + size]
            k = has[r:r + size, c:c + size]
            if v.mean() < 0.9 or k.mean() < 0.85:
                continue
            p = np.bincount(lead[r:r + size, c:c + size][k], minlength=4) / k.sum()
            ent = -(p[p > 0] * np.log(p[p > 0])).sum()
            if ent > best:
                best, where = ent, (r, c)
    return where
