"""Agreement of detected structural loss with all NTEMS C2C disturbance
classes (not harvesting alone), by class, by threshold pair, by year, and
in timing.

C2C attribution is one class per pixel with one greatest-change year, so the
classes are mutually exclusive by construction. Same validation area and
change masks as validate_change.py / sensitivity.py.

    python review_disturbance.py      # writes analysis/review/disturbance_*.csv
"""
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import temporal as tp
import validate_change as vc

H = 0.09
OUT = tp.HERE / "review"
SENS = tp.HERE / "sensitivity"
CODES = {1: "Fire", 2: "Harvesting", 3: "Non-stand-replacing", 4: "Road",
         5: "Fire (low-confidence)", 6: "Harvesting (low-confidence)",
         7: "Non-stand-replacing (low-confidence)", 8: "Road (low-confidence)",
         9: "Well-site (low-confidence)", 10: "Agricultural"}
GROUPS = {"Harvesting": (2, 6), "Fire": (1, 5), "Non-stand-replacing": (3, 7),
          "Road": (4, 8), "Other (well-site, agricultural)": (9, 10)}
STAND_REPLACING = (1, 2, 4, 5, 6, 8, 9, 10)
REF_YEARS = range(2017, 2024)


def first_loss_year(root):
    ds = tp.dates()
    run = ds[ds.index(tp.T1):]
    first = np.zeros(tp.grid()[2], np.int32)
    for d in run[1:]:
        c = tp.read(root / "change" / f"change_{d}.tif") == 1
        first[c & (first == 0)] = int(d[:4])
    return first


def scores(det, ref_rec, ref_prec):
    """Precision counts detections on reference 2016-2023; recall uses 2017-2023."""
    tp_p = (det & ref_prec).sum()
    tp_r = (det & ref_rec).sum()
    p, r = tp_p / det.sum(), tp_r / ref_rec.sum()
    return {"ref_ha": ref_rec.sum() * H, "overlap_ha": tp_r * H, "overlap_prec_ha": tp_p * H,
            "precision": p, "recall": r, "f1": 2 * p * r / (p + r)}


def write(name, keys, rows):
    with open(OUT / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, keys)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT / name}")


def main():
    att = vc.on_grid(vc.C2C / "change_attribution" / "Attribution_UTM17S_v2.dat")
    yr = vc.on_grid(vc.C2C / "change_metrics" / "SRef_17S_Greatest_Change_Year.dat")
    f = tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool)
    area = f & (att != 255)
    dist = area & (att > 0)
    in_rec, in_prec = np.isin(yr, list(REF_YEARS)), (yr >= 2016) & (yr <= 2023)
    sets = {"All disturbance": dist,
            "Stand-replacing (harvest, fire, road, other)": dist & np.isin(att, STAND_REPLACING),
            "Harvesting only": dist & np.isin(att, GROUPS["Harvesting"])}
    print(f"validation area {area.sum() * H:,.0f} ha")

    # 3. threshold grid
    rows = []
    for a in (30, 50, 70):
        for r in (30, 50, 70):
            oy = first_loss_year(SENS / f"grid_{a}_{r}")
            det = (oy > 0) & area
            for sname, s in sets.items():
                sc = scores(det, s & in_rec, s & in_prec)
                both = det & s & in_rec
                rows.append({"loss_abs": a, "loss_rel": r / 100, "reference": sname,
                             "detected_ha": det.sum() * H, **sc,
                             "dated_1yr": np.mean(np.abs(oy[both] - yr[both]) <= 1)})
            print(f"grid {a}/{r}: " + "  ".join(f"{x['reference'][:12]} F1 {x['f1']:.3f}" for x in rows[-3:]))
    write("disturbance_grid.csv", list(rows[0]), rows)

    # published run (identical to grid 50/50)
    oy = first_loss_year(tp.OUT)
    det = (oy > 0) & area

    # 2. by class
    rows = []
    entries = [(n, (c,)) for c, n in CODES.items()] + [(f"[group] {g}", c) for g, c in GROUPS.items()] \
        + [(f"[group] {s}", None) for s in sets]
    for name, codes in entries:
        cls = dist & np.isin(att, codes) if codes else sets[name[8:]]
        rec, prec = cls & in_rec, cls & in_prec
        rows.append({"class": name,
                     "mapped_2017_2023_ha": rec.sum() * H,
                     "mapped_2016_ha": (cls & (yr == 2016)).sum() * H,
                     "detected_on_2017_2023_ha": (det & rec).sum() * H,
                     "class_recall": (det & rec).sum() / rec.sum() if rec.sum() else np.nan,
                     "detected_on_2016_2023_ha": (det & prec).sum() * H,
                     "share_of_detected_loss_2016_2023": (det & prec).sum() / det.sum(),
                     "detected_on_class_before_2016_ha": (det & cls & (yr < 2016)).sum() * H})
    nochange = det & (att == -1)
    rows.append({"class": "No C2C change (any year)", "detected_on_2016_2023_ha": nochange.sum() * H,
                 "share_of_detected_loss_2016_2023": nochange.sum() / det.sum()})
    old = det & dist & (yr < 2016)
    rows.append({"class": "C2C disturbance before 2016 (any class)", "detected_on_2016_2023_ha": old.sum() * H,
                 "share_of_detected_loss_2016_2023": old.sum() / det.sum()})
    write("disturbance_by_class.csv", list(rows[0]), rows)

    # 4. timing: our first-loss year minus C2C year, on matched pixels
    rows = []
    for g, codes in [("All disturbance", None), *GROUPS.items()]:
        cls = dist if codes is None else dist & np.isin(att, codes)
        m = det & cls & in_prec
        if not m.any():
            continue
        off = oy[m] - yr[m]
        row = {"class": g, "matched_ha": m.sum() * H, "median_offset_yr": float(np.median(off)),
               "within_1yr": np.mean(np.abs(off) <= 1), "same_year": np.mean(off == 0)}
        for k in range(-2, 4):
            row[f"offset_{k:+d}"] = np.mean(off == k)
        row["offset_<=-3"], row["offset_>=+4"] = np.mean(off <= -3), np.mean(off >= 4)
        rows.append(row)
    write("disturbance_timing.csv", list(rows[0]), rows)

    # 5. annual: C2C area by group and year, detected loss by first-loss year
    rows = []
    anyd = dist & in_prec
    for y in range(2016, 2024):
        row = {"year": y}
        for g, codes in GROUPS.items():
            row[f"c2c_{g.split(' ')[0].lower()}_ha"] = (dist & np.isin(att, codes) & (yr == y)).sum() * H
        row["c2c_all_ha"] = (dist & (yr == y)).sum() * H
        d = (oy == y) & area
        row["detected_ha"] = d.sum() * H
        row["detected_on_harvest_ha"] = (d & sets["Harvesting only"] & in_prec).sum() * H
        row["detected_on_any_disturbance_ha"] = (d & anyd).sum() * H
        row["detected_on_old_disturbance_ha"] = (d & dist & (yr < 2016)).sum() * H
        row["detected_unmatched_ha"] = (d & ~dist).sum() * H
        row["precision_harvest"] = row["detected_on_harvest_ha"] / row["detected_ha"] if d.any() else np.nan
        row["precision_any"] = row["detected_on_any_disturbance_ha"] / row["detected_ha"] if d.any() else np.nan
        rows.append(row)
    write("disturbance_annual.csv", list(rows[0]), rows)

    # quarters of 2021-2022 in detail
    rows = []
    ds = tp.dates()
    for d in ds[ds.index("2020-07-11"):ds.index("2023-07-09") + 1]:
        c = (tp.read(tp.OUT / "change" / f"change_{d}.tif") == 1) & area
        rows.append({"date": d, "loss_ha": c.sum() * H,
                     "on_harvest_2016_2023_ha": (c & sets["Harvesting only"] & in_prec).sum() * H,
                     "on_any_disturbance_2016_2023_ha": (c & anyd).sum() * H,
                     "on_nsr_2016_2023_ha": (c & dist & np.isin(att, GROUPS["Non-stand-replacing"]) & in_prec).sum() * H,
                     "no_c2c_change_ha": (c & (att == -1)).sum() * H})
    write("disturbance_quarters_2020_2023.csv", list(rows[0]), rows)


if __name__ == "__main__":
    main()
