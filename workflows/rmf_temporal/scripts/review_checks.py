"""Diagnostics asked for in the co-author review (no new segmentation).

    python review_checks.py trends    # C: persistent-stand AGB and density by initial AGB
    python review_checks.py regrowth  # E: AGB by years since C2C harvesting
    python review_checks.py areas     # E: the masks behind each area in the paper
    python review_checks.py window    # E: which quarters can carry change, and how much

Tables go to review/; the published run is only read.
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
import temporal as tp
import validate as vl
import validate_change as vc
import method_figures as mf

OUT = tp.HERE / "review"
T1 = tp.T1
FINAL = "2023-10-01"
STRATA = [(0, 50), (50, 100), (100, 150), (150, np.inf)]   # initial AGB, Mg/ha
LABELS = ["< 50", "50-100", "100-150", "> 150"]


def write(name, header, rows):
    OUT.mkdir(exist_ok=True)
    with open(OUT / name, "w", newline="") as f:
        csv.writer(f).writerows([header, *rows])
    print(f"wrote {OUT / name}")


def forest():
    return tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool)


def persistent_treed():
    """T1 segments with identical pixels in the final map, treed at T1.
    Returns the T1 map with every other segment zeroed, and the ids."""
    s0 = tp.read(tp.OUT / "maps" / f"seg_{T1}.tif").astype(np.int64)
    s1 = tp.read(tp.OUT / "maps" / f"seg_{FINAL}.tif").astype(np.int64)
    m = s0 > 0
    n0, n1 = np.bincount(s0[m]), np.bincount(s1[m])
    key = s0[m] * (s1.max() + 1) + s1[m]
    k, c = np.unique(key, return_counts=True)
    a, b = k // (s1.max() + 1), k % (s1.max() + 1)
    keep = np.zeros(len(n0), bool)
    keep[a[(c == n0[a]) & (c == n1[b])]] = True
    keep[np.load(tp.OUT / "maps" / f"nontreed_{T1}.npy")] = False
    keep[0] = False
    return np.where(keep[s0], s0, 0), np.flatnonzero(keep)


def seg_means(lab, x, ids):
    ok = (lab > 0) & np.isfinite(x)
    n = np.bincount(lab[ok], minlength=lab.max() + 1)
    s = np.bincount(lab[ok], weights=x[ok], minlength=lab.max() + 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (s / n)[ids], n[ids]


# ---- C. trends in persistent stands -------------------------------------------

def trends():
    """Segment-mean AGB and stem density of persistent treed stands at every
    quarter, by initial-AGB stratum. Two stratifications: the stands' own
    2016 AGB (one-year median, as the method sees it), and 2018 lidar basal
    area, which is independent of the imputation noise in the 2016 value
    (stratifying on a noisy start value alone builds in regression to the
    mean)."""
    lab, ids = persistent_treed()
    ds = tp.dates()
    run = ds[ds.index(T1):]
    agb0 = np.nanmedian(np.stack([tp.read(tp.SERIES / f"agb-{d}.tif") for d in run[:4]]), 0)
    a0, area = seg_means(lab, agb0, ids)
    ba18, _ = seg_means(lab, vl.attributes()["Basal area"], ids)
    # basal-area strata cut at the BA quantiles that match the AGB strata's shares
    shares = np.cumsum([np.mean((a0 >= lo) & (a0 < hi)) for lo, hi in STRATA])[:-1]
    ba_cuts = np.nanquantile(ba18, shares)
    strata = {"agb2016": np.digitize(a0, [50, 100, 150]),
              "ba2018": np.digitize(ba18, ba_cuts)}
    print(f"{len(ids):,} persistent treed stands, {area.sum() * 0.09:,.0f} ha; "
          f"BA cuts {np.round(ba_cuts, 1)} m2/ha match AGB strata shares {np.round(shares, 2)}")
    rows, steps = [], []
    for var in ("agb", "dens"):
        prev = None
        for d in ds:
            x, _ = seg_means(lab, tp.read(tp.SERIES / f"{var}-{d}.tif").astype(np.float64), ids)
            for sname, st in strata.items():
                for k, lbl in enumerate(LABELS):
                    sel = (st == k) & np.isfinite(x)
                    if not sel.any():
                        continue
                    v, w = x[sel], area[sel]
                    rows.append((var, sname, lbl, d, int(sel.sum()), np.average(v, weights=w), np.median(v),
                                 *np.percentile(v, [25, 75])))
            if prev is not None:
                ok = np.isfinite(x) & np.isfinite(prev) & (prev > 0)
                rel = x[ok] / prev[ok] - 1
                steps.append((var, d, np.median(rel), np.mean(rel <= -0.10), np.mean(rel >= 0.10)))
            prev = x
    write("persistent_trends.csv", ("variable", "stratified_by", "stratum", "date", "stands",
                                    "area_weighted_mean", "median", "q25", "q75"), rows)
    write("persistent_quarter_steps.csv", ("variable", "date", "median_relative_change",
                                           "share_down_10pct", "share_up_10pct"), steps)
    # period rates: before and after mid-2021
    per = []
    for var in ("agb", "dens"):
        tab = {(r[1], r[2], r[3]): r for r in rows if r[0] == var}
        for sname in strata:
            for lbl in LABELS + ["all"]:
                if lbl == "all":
                    continue
                for (p0, p1) in (("2016-07-01", "2021-07-11"), ("2021-07-11", "2023-07-09"), ("2016-07-01", "2023-07-09")):
                    if (sname, lbl, p0) not in tab:
                        continue
                    yrs = (np.datetime64(p1) - np.datetime64(p0)).astype(int) / 365.25
                    r0, r1 = tab[(sname, lbl, p0)], tab[(sname, lbl, p1)]
                    per.append((var, sname, lbl, p0, p1, r0[4], (r1[5] - r0[5]) / yrs, (r1[6] - r0[6]) / yrs,
                                100 * (r1[5] / r0[5] - 1), 100 * (r1[6] / r0[6] - 1)))
    write("persistent_period_rates.csv", ("variable", "stratified_by", "stratum", "from", "to", "stands",
                                          "mean_rate_per_yr", "median_rate_per_yr", "mean_change_pct",
                                          "median_change_pct"), per)
    for r in per:
        print(f"{r[0]:4s} {r[1]:7s} {r[2]:8s} {r[3]}->{r[4]}  mean {r[6]:+7.2f}/yr ({r[8]:+5.1f}%)  "
              f"median {r[7]:+7.2f}/yr ({r[9]:+5.1f}%)")


# ---- E. regrowth after harvesting -------------------------------------------------

def regrowth():
    """AGB of C2C-harvested pixels by years since harvest, at each July date,
    for the product as delivered and after the 3 x 3 spatial median the
    method applies; all harvested pixels and patch interiors (2 px in from
    the edge), so edge mixing can be told apart."""
    harvest, ryear, valid = vc.reference()
    f = forest()
    h = harvest & valid & f & (ryear > 1984)
    lab, _ = ndimage.label(h, structure=np.ones((3, 3)))
    size = np.bincount(lab.ravel())
    h &= (size >= 11)[lab]
    interior = ndimage.binary_erosion(h, iterations=2)
    agb_f = np.load(tp.HERE / "sensitivity" / "cache" / "agb.npy", mmap_mode="r") \
        if (tp.HERE / "sensitivity" / "cache" / "agb.npy").exists() else None
    run = tp.dates()[tp.dates().index(T1):]
    bins = {}
    for d in [x for x in run if x[5:7] == "07"]:
        raw = tp.read(tp.SERIES / f"agb-{d}.tif")
        filt = agb_f[run.index(d)] if agb_f is not None else None
        ys = int(d[:4]) - ryear
        for where, m in (("all", h), ("interior", interior)):
            for src, a in (("raw", raw), ("filtered", filt)):
                if a is None:
                    continue
                sel = m & (ys >= 0) & (ys <= 35) & np.isfinite(a)
                for y in np.unique(ys[sel]):
                    bins.setdefault((where, src, int(y)), []).append(a[sel & (ys == y)])
    rows = []
    for (where, src, y), parts in sorted(bins.items()):
        v = np.concatenate(parts)
        rows.append((where, src, y, v.size, *np.percentile(v, [10, 25, 50, 75, 90]), np.mean(v < 20),
                     np.mean(v < 35)))
    write("agb_by_years_since_harvest.csv", ("pixels", "agb_source", "years_since_harvest", "n",
                                             "p10", "p25", "median", "p75", "p90", "share_below_20",
                                             "share_below_35"), rows)
    for r in rows:
        if r[0] == "interior" and r[1] == "raw" and r[2] <= 15:
            print(f"interior raw  {r[2]:2d} yr  n {r[3]:8,d}  median {r[6]:5.1f}  IQR {r[5]:5.1f}-{r[7]:5.1f}  "
                  f"<20: {r[9]:.0%}  <35: {r[10]:.0%}")


# ---- E. areas --------------------------------------------------------------------

def areas():
    f = forest()
    unit = mf.forest_unit()
    fri = vl.fri_30m() > 0
    harvest, ryear, valid = vc.reference()
    landsat = tp.read(tp.OUT / "inputs" / "landsat_2016.tif") > 0
    import inventory_sizes as inv
    import paper_common as pc
    dbf = inv.read_dbf(Path(f"{pc.FRI}.dbf"), ["POLYTYPE", "HECTARES"])
    ha = np.array(dbf["HECTARES"], float)
    pt = np.array(dbf["POLYTYPE"])
    rows = [("FRI, all polygons (HECTARES field)", len(ha), ha.sum()),
            ("FRI, productive forest polygons (POLYTYPE FOR)", int((pt == "FOR").sum()), ha[pt == "FOR"].sum())]
    for t in sorted(set(pt)):
        rows.append((f"  FRI POLYTYPE {t}", int((pt == t).sum()), ha[pt == t].sum()))
    rows += [("Management unit outline on the 30 m grid", "", unit.sum() * 0.09),
             ("FRI FOR polygons on the 30 m grid", len(np.unique(vl.fri_30m())) - 1, fri.sum() * 0.09),
             ("Analysis forest mask (valid in all 4 attributes, all dates)", "", f.sum() * 0.09),
             ("  of which inside FRI FOR polygons", "", (f & fri).sum() * 0.09),
             ("  of which with Landsat 2016 data", "", (f & landsat).sum() * 0.09),
             ("  of which with valid C2C (change validation area)", "", (f & valid).sum() * 0.09),
             ("FRI FOR polygons with any analysis-forest pixel", int(np.count_nonzero(np.unique(vl.fri_30m()[f]))), (f & fri).sum() * 0.09)]
    write("areas.csv", ("area", "polygons", "ha"), rows)
    for r in rows:
        print(f"{r[0]:62s} {r[1]!s:>8s} {r[2] if r[2] == '' else f'{r[2]:12,.0f}'}")


# ---- E. detection window -----------------------------------------------------------

def window():
    """Which dates can carry change, with how many dates on each side."""
    run = tp.dates()[tp.dates().index(T1):]
    n = len(run)
    summ = {r["date"]: r for r in csv.DictReader(open(tp.OUT / "change" / "change_summary.csv"))}
    rows = []
    for k, d in enumerate(run):
        before, after = min(k, tp.WINDOW), min(n - k, tp.WINDOW)
        status = ("T1" if k == 0 else "cannot carry change" if min(k, n - k) < tp.MIN_WINDOW
                  else "full window" if before == tp.WINDOW and after == tp.WINDOW else "shortened window")
        s = summ.get(d, {})
        ha = [int(s.get(c, 0)) * 0.09 for c in ("loss_px", "gain_px", "regrowth_px")]
        rows.append((d, before, after, status, *ha))
        print(f"{d}  before {before}  after {after}  {status:20s} loss {ha[0]:7,.0f} gain {ha[1]:6,.0f} regrowth {ha[2]:6,.0f} ha")
    write("detection_window.csv", ("date", "dates_before", "dates_after", "status", "loss_ha", "gain_ha",
                                   "regrowth_ha"), rows)


if __name__ == "__main__":
    {"trends": trends, "regrowth": regrowth, "areas": areas, "window": window}[sys.argv[1]]()
