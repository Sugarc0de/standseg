"""Random Voronoi baseline for Section 5.3: do segment boundaries capture
structure, or does any partition with that many polygons do as well?

Random seeds are drawn uniformly from analysis-forest pixels; every forest
pixel joins its nearest seed (Euclidean), so the cells are Voronoi polygons
clipped to the forest and their number equals the number of seeds. R^2 and
Moran's I against the 2018 lidar/SPL reference attributes, as in
validate.py and sensitivity.py, for the temporal map (2018-07-14), the FRI
and the random tessellations.

    python review_voronoi.py [reps]    # writes analysis/review/voronoi_*.csv
"""
import csv
import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
import temporal as tp
import validate as vl

OUT = tp.HERE / "review"
KEYS = {"Lorey's height": "lor", "Basal area": "ba", "Species composition": "sp"}
COUNTS = {"Temporal 2018-07 (45,128)": 45128, "FRI (62,077)": 62077}


def voronoi(forest, n, rng):
    flat = np.flatnonzero(forest)
    seeds = rng.choice(flat, n, replace=False)
    lab = np.zeros(forest.shape, np.uint32)
    lab.flat[seeds] = np.arange(1, n + 1, dtype=np.uint32)
    _, (iy, ix) = ndimage.distance_transform_edt(lab == 0, return_indices=True)
    out = lab[iy, ix]
    out[~forest] = 0
    return out


def fragmented(lab):
    """Share of cells in more than one 8-connected piece (forest gaps split them)."""
    pieces = 0
    objs = ndimage.find_objects(lab)
    for i, sl in enumerate(objs, 1):
        if sl is None:
            continue
        _, k = ndimage.label(lab[sl] == i, structure=np.ones((3, 3)))
        pieces += k > 1
    return pieces / len(objs)


def scores(lab, att):
    row = {"n": len(np.unique(lab)) - 1}
    for name, a in att.items():
        row[f"r2_{KEYS[name]}"] = vl.r_squared(lab, a)
        row[f"mi_{KEYS[name]}"] = vl.morans_i(lab, a)
    return row


def main(reps=10):
    f = tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool)
    att = {k: v for k, v in vl.attributes().items() if k in KEYS}
    for a in att.values():
        a[..., ~f] = np.nan
    maps = {"Temporal segmentation, 2018-07-14": tp.read(tp.OUT / "maps" / "seg_2018-07-14.tif"),
            "FRI (clipped to forest)": tp.read(tp.HERE / "sensitivity" / "fri_overlay" / "fri_static.tif")}
    rows = []
    for name, lab in maps.items():
        lab = np.where(f, lab, 0)
        rows.append({"partition": name, "rep": "", **scores(lab, att)})
        print(rows[-1], flush=True)
    rng = np.random.default_rng(20261123)
    for cname, n in COUNTS.items():
        for k in range(reps):
            t0 = time.time()
            lab = voronoi(f, n, rng)
            row = {"partition": f"Random Voronoi, n matched to {cname}", "rep": k + 1, **scores(lab, att)}
            if k == 0:
                row["fragmented_share"] = fragmented(lab)
            rows.append(row)
            print(f"{row}  ({time.time() - t0:.0f} s)", flush=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / "voronoi_runs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, keys)
        w.writeheader()
        w.writerows(rows)
    # summary: mean and sd over realisations
    summ = []
    for p in dict.fromkeys(r["partition"] for r in rows):
        rs = [r for r in rows if r["partition"] == p]
        s = {"partition": p, "reps": len(rs)}
        for key in ("n", "r2_lor", "r2_ba", "r2_sp", "mi_lor", "mi_ba", "mi_sp"):
            v = np.array([r[key] for r in rs], float)
            s[key] = v.mean()
            s[f"{key}_sd"] = v.std(ddof=1) if len(v) > 1 else 0.0
        summ.append(s)
    with open(OUT / "voronoi_summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(summ[0]))
        w.writeheader()
        w.writerows(summ)
    print(f"wrote {OUT / 'voronoi_summary.csv'}")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
