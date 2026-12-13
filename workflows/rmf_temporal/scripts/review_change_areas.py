import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import temporal as tp
import validate_change as vc
H = 0.09
harvest, ryear, valid = vc.reference()
att = vc.on_grid(vc.C2C / "change_attribution" / "Attribution_UTM17S_v2.dat")
f = tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool)
area = f & valid
oy = vc.ours(tp.OUT)
det = (oy > 0) & area
ref = harvest & area & np.isin(ryear, list(vc.YEARS))
ref16 = harvest & area & (ryear == 2016)
print(f"validation area {area.sum()*H:,.0f} ha")
print(f"detected loss 2017-2023: {det.sum()*H:,.2f}")
print(f"NTEMS harvest 2017-2023: {ref.sum()*H:,.2f}")
print(f"NTEMS harvest 2016:      {ref16.sum()*H:,.2f}")
print(f"overlap det & ref(2017-23): {(det&ref).sum()*H:,.2f}")
print(f"overlap det & ref16:        {(det&ref16).sum()*H:,.2f}")
print(f"overlap det & (ref|ref16):  {(det&(ref|ref16)).sum()*H:,.2f}")
print(f"P = {(det&(ref|ref16)).sum()/det.sum():.4f}  R = {(det&ref).sum()/ref.sum():.4f}")
print(f"P (2017-23 only) = {(det&ref).sum()/det.sum():.4f}")
print(f"NTEMS 2017-23 missed: {(ref&~det).sum()*H:,.2f}")
# where are the detections outside NTEMS 2016-23 harvest?
out = det & ~(ref | ref16)
print(f"detected outside NTEMS harvest 2016-23: {out.sum()*H:,.2f}")
codes = {-1: "no change", 255: "nodata"}
vals, cnt = np.unique(att[out], return_counts=True)
for v, c in zip(vals, cnt):
    print(f"   attribution {v}: {c*H:,.1f} ha")
hv = out & harvest
yrs, cnt = np.unique(ryear[hv], return_counts=True)
print("   of which C2C harvest in other years:", {int(y): round(c*H, 1) for y, c in zip(yrs, cnt)})
oth = out & ~harvest & (att > 0)
yrs, cnt = np.unique(ryear[oth], return_counts=True)
print("   non-harvest C2C change by year:", {int(y): round(c*H, 1) for y, c in zip(yrs, cnt)})
# by year
print("year, NTEMS ha, detected ha, detected&NTEMS(any yr 2016-23) ha")
for y in range(2016, 2024):
    print(y, f"{(harvest&area&(ryear==y)).sum()*H:,.1f}", f"{((oy==y)&area).sum()*H:,.1f}",
          f"{((oy==y)&area&(ref|ref16)).sum()*H:,.1f}")
print("C2C year range in harvest:", ryear[harvest & area].min(), ryear[harvest & area].max())
print("NTEMS year, NTEMS ha, detected (any date) ha, recall, detected same/±1 yr")
for y in range(2016, 2024):
    r = harvest & area & (ryear == y)
    print(y, f"{r.sum()*H:,.1f}", f"{(r&det).sum()*H:,.1f}", f"{(r&det).sum()/r.sum():.3f}",
          f"{(r&det&(np.abs(oy-y)<=1)).sum()*H:,.1f}")
r1722 = harvest & area & np.isin(ryear, range(2017, 2023))
print(f"recall 2017-2022 only: {(r1722&det).sum()/r1722.sum():.4f}  ({r1722.sum()*H:,.1f} ha)")
# detections by quarter outside any C2C change 2016-23
import glob
ds = tp.dates(); run = ds[ds.index(tp.T1):]
anyc = area & (att > 0) & (ryear >= 2016)
for d in run[1:]:
    c = (tp.read(tp.OUT/"change"/f"change_{d}.tif") == 1) & area
    first = c & (oy == int(d[:4]))
    if c.sum():
        print(d, f"loss {c.sum()*H:,.0f}", f"on C2C 2016-23 change {(c&anyc).sum()*H:,.0f}", f"share {(c&anyc).sum()/c.sum():.2f}")
