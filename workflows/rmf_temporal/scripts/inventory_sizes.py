"""Polygon-size statistics from the RMF forest resource inventory.

Reads the shapefile's .dbf directly (no GDAL here) and summarises HECTARES by
POLYTYPE, so the forest-stand sizes can set the phase-2 targets.
"""
import struct
from pathlib import Path

import numpy as np

DBF = Path(__file__).resolve().parent.parent / "data" / "FRI" / "RMF_PolygonForest.dbf"
WANT = ("POLYTYPE", "HECTARES", "Shape_Area")


def read_dbf(path, want):
    with open(path, "rb") as f:
        n, hlen, rlen = struct.unpack("<IHH", f.read(12)[4:12])
        f.seek(32)
        fields, off = [], 1  # byte 0 of each record is the deletion flag
        while True:
            d = f.read(32)
            if d[0] == 0x0D:
                break
            name = d[:11].split(b"\0")[0].decode()
            fields.append((name, chr(d[11]), off, d[16]))
            off += d[16]
        f.seek(hlen)
        raw = f.read(n * rlen)
    cols = {k: [] for k in want}
    for i in range(n):
        rec = raw[i * rlen:(i + 1) * rlen]
        if rec[:1] == b"*":
            continue
        for name, typ, o, w in fields:
            if name in cols:
                v = rec[o:o + w].decode("latin-1").strip()
                cols[name].append(float(v) if typ in "FN" and v else v)
    return {k: np.array(v) for k, v in cols.items()}


def summary(ha):
    p = np.percentile(ha, [5, 25, 50, 75, 95])
    return (f"n={ha.size:6,d}  mean={ha.mean():6.1f}  median={p[2]:6.1f}  "
            f"p5={p[0]:5.1f}  p25={p[1]:5.1f}  p75={p[3]:6.1f}  p95={p[4]:6.1f}  "
            f"min={ha.min():6.2f}  max={ha.max():7.1f}  total={ha.sum():9,.0f} ha")


def main():
    t = read_dbf(DBF, WANT)
    ha = t["HECTARES"]
    # HECTARES should agree with the geometry; say so if it does not.
    geom_ha = t["Shape_Area"] / 1e4
    print(f"HECTARES vs Shape_Area/1e4: median abs diff "
          f"{np.median(np.abs(ha - geom_ha)):.3f} ha")
    print(f"{'all':8s} {summary(ha)}")
    for pt in sorted(set(t["POLYTYPE"]), key=lambda k: -ha[t["POLYTYPE"] == k].sum()):
        print(f"{pt or '(blank)':8s} {summary(ha[t['POLYTYPE'] == pt])}")


if __name__ == "__main__":
    main()
