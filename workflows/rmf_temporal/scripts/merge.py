"""Similarity merge after phase 2, to counter over-splitting.

Phase 2 stops merging a segment once it passes the size floor, however
similar it is to its neighbour. This adds a third step: merge neighbouring
segments in order of Ward's cost, the increase in within-segment sum of
squares

    cost(a, b) = n_a * n_b / (n_a + n_b) * |mean_a - mean_b|^2

over the four scaled attributes, never treed with non-treed, never past
NMAX. One pass records the whole merge sequence; a threshold is a prefix of
it, so a sweep is cheap. The threshold is chosen with the unsupervised global
score of Johnson & Xie (2011): normalised weighted variance + normalised
Moran's I, lowest wins.

    python merge.py sweep       # on the T1 map: merge thresholds and floors
    python merge.py figure
"""
import csv
import heapq
import sys
from pathlib import Path

import numpy as np
import rasterio

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paper_common as pc
import temporal as tp
import validate as va

OUT = tp.OUT / "merge"
DATE = tp.T1
NMAX = 5556                     # px, the phase-2 ceiling (500 ha)
FLOORS_HA = [2, 4, 6, 10]


def features(d):
    with rasterio.open(tp.OUT / "inputs" / f"attr_p1_{d}.tif") as s:
        return s.read().astype(np.float64)


def treed_label(lab, d):
    """True per (compact) id where at least half the pixels are treed."""
    treed = tp.read(tp.OUT / "inputs" / f"agb_p2_{d}.tif") > 0
    n = np.bincount(lab.ravel())
    t = np.bincount(lab.ravel(), weights=treed.ravel(), minlength=len(n))
    return t >= 0.5 * np.maximum(n, 1)


def ward_sequence(lab, feats, cls):
    """Merge sequence [(a, b, cost)] on the segment adjacency graph.
    `lab` compact ids 1..N (0 = none); merges b into a."""
    N = int(lab.max())
    ok = lab > 0
    l = lab[ok]
    n = np.bincount(l, minlength=N + 1).astype(np.float64)
    s = np.stack([np.bincount(l, weights=f[ok], minlength=N + 1) for f in feats], 1)
    # adjacency from pixel edges
    pairs = []
    for a, b in ((lab[:, :-1], lab[:, 1:]), (lab[:-1], lab[1:])):
        m = (a != b) & (a > 0) & (b > 0)
        pairs.append(np.stack([np.minimum(a[m], b[m]), np.maximum(a[m], b[m])], 1))
    pairs = np.unique(np.concatenate(pairs), axis=0)
    nbr = [set() for _ in range(N + 1)]
    for a, b in pairs:
        nbr[a].add(int(b))
        nbr[b].add(int(a))

    def cost(a, b):
        ma, mb = s[a] / n[a], s[b] / n[b]
        return n[a] * n[b] / (n[a] + n[b]) * float(((ma - mb) ** 2).sum())

    ver = np.zeros(N + 1, np.int64)
    heap = [(cost(a, b), int(a), int(b), 0, 0) for a, b in pairs if cls[a] == cls[b]]
    heapq.heapify(heap)
    alive = np.ones(N + 1, bool)
    seq = []
    while heap:
        c, a, b, va_, vb_ = heapq.heappop(heap)
        if not (alive[a] and alive[b]) or ver[a] != va_ or ver[b] != vb_:
            continue
        if n[a] + n[b] > NMAX:
            continue
        # merge b into a
        n[a] += n[b]
        s[a] += s[b]
        alive[b] = False
        nbr[a] |= nbr[b]
        nbr[a].discard(a)
        nbr[a].discard(b)
        for x in nbr[b]:
            if x != a:
                nbr[x].discard(b)
                nbr[x].add(a)
        nbr[b] = set()
        ver[a] += 1
        seq.append((a, b, c))
        for x in nbr[a]:
            if alive[x] and cls[x] == cls[a]:
                lo, hi = (a, x) if a < x else (x, a)
                heapq.heappush(heap, (cost(lo, hi), lo, hi, int(ver[lo]), int(ver[hi])))
    return seq


def apply_prefix(lab, seq, k):
    """Labels after the first k merges of seq."""
    parent = np.arange(int(lab.max()) + 1)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b, _ in seq[:k]:
        parent[find(b)] = find(a)
    root = np.array([find(i) for i in range(len(parent))])
    return root[lab] * (lab > 0)


def compact(lab):
    u, inv = np.unique(lab, return_inverse=True)
    inv = inv.reshape(lab.shape).astype(np.int64)
    if u[0] != 0:
        inv += 1
    return inv


def scores(lab, feats, att, fri_sizes=None):
    """Feature variance / Moran's I (for the global score) and independent
    checks."""
    out = {"segments": len(np.unique(lab[lab > 0]))}
    ok = lab > 0
    l = lab[ok]
    n = np.bincount(l).astype(np.float64)
    keep = n > 0
    wv = 0.0
    for f in feats:
        x = f[ok]
        s, s2 = np.bincount(l, weights=x), np.bincount(l, weights=x * x)
        wv += (s2[keep] - s[keep] ** 2 / n[keep]).sum() / ok.sum()
    out["weighted_variance"] = wv / len(feats)
    out["morans_i_features"] = va.morans_i(lab, feats)
    for an, a in att.items():
        out[f"r2 {an}"] = va.r_squared(lab, a)
        out[f"mi {an}"] = va.morans_i(lab, a)
    ha = n[keep] * 0.09
    out["median_ha"], out["mean_ha"], out["p95_ha"] = np.median(ha), ha.mean(), np.percentile(ha, 95)
    return out


def sweep():
    OUT.mkdir(parents=True, exist_ok=True)
    feats = features(DATE)
    att = va.attributes()
    lab = compact(tp.read(tp.OUT / "maps" / f"seg_{DATE}.tif"))
    cls = treed_label(lab, DATE)
    print(f"{DATE}: {lab.max():,} segments; building merge sequence ...")
    seq = ward_sequence(lab, feats, cls)
    costs = np.array([c for _, _, c in seq])
    runmax = np.maximum.accumulate(costs)
    np.save(OUT / "sequence.npy", np.array([(a, b, c) for a, b, c in seq]))
    print(f"  {len(seq):,} merges possible before the size cap")

    rows = []
    N = int(lab.max())
    for frac in [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]:
        k = int(frac * N)
        k = min(k, len(seq))
        merged = apply_prefix(lab, seq, k)
        r = {"method": "ward", "param": float(runmax[k - 1]) if k else 0.0, "merges": k, **scores(merged, feats, att)}
        rows.append(r)
        print(f"ward k={k:6d} cost<={r['param']:10.0f} segs {r['segments']:6d}  v {r['weighted_variance']:7.1f}  "
              f"MI {r['morans_i_features']:.3f}  R2 top {r['r2 Top height']:.3f}  MI top {r['mi Top height']:+.3f}")

    # Blunt alternative: raise the phase-2 floor on the same T1 micro-segments.
    work = OUT / "floor_work"
    work.mkdir(exist_ok=True)
    forest = tp.read(tp.OUT / "inputs" / "forest.tif").astype(bool)
    micro = tp.phase1_masked(tp.OUT / "inputs" / "landsat_2016.tif", forest, DATE, work, tp.P1_LANDSAT)
    for ha in FLOORS_HA:
        tp.N2 = f"{int(round(ha / 0.09))},{NMAX}"
        seg, _ = tp.phase2(micro, DATE, work)
        r = {"method": "floor", "param": ha, "merges": 0, **scores(compact(seg), feats, att)}
        rows.append(r)
        print(f"floor {ha:4.0f} ha segs {r['segments']:6d}  v {r['weighted_variance']:7.1f}  MI {r['morans_i_features']:.3f}  "
              f"R2 top {r['r2 Top height']:.3f}  MI top {r['mi Top height']:+.3f}")

    # Global score over the ward sweep (Johnson & Xie 2011)
    w = [r for r in rows if r["method"] == "ward"]
    v = np.array([r["weighted_variance"] for r in w])
    mi = np.array([r["morans_i_features"] for r in w])
    gs = (v - v.min()) / np.ptp(v) + (mi - mi.min()) / np.ptp(mi)
    for r, g in zip(w, gs):
        r["global_score"] = g
    best = w[int(np.argmin(gs))]
    print(f"global-score optimum: {best['merges']:,} merges, cost <= {best['param']:.0f}, {best['segments']:,} segments")
    keys = list(rows[0].keys()) + ["global_score"]
    with open(OUT / "sweep.csv", "w", newline="") as f:
        wri = csv.DictWriter(f, fieldnames=keys)
        wri.writeheader()
        for r in rows:
            wri.writerow({k: r.get(k, "") for k in keys})
    # inventory reference row
    fri = compact(va.fri_30m() * forest)
    ref = {"method": "inventory", **scores(fri, feats, att)}
    with open(OUT / "inventory.csv", "w", newline="") as f:
        wri = csv.DictWriter(f, fieldnames=list(ref.keys()))
        wri.writeheader()
        wri.writerow(ref)
    print(f"inventory: segs {ref['segments']:,}  MI feats {ref['morans_i_features']:.3f}  R2 top {ref['r2 Top height']:.3f}  "
          f"MI top {ref['mi Top height']:+.3f}  median {ref['median_ha']:.1f} ha")


if __name__ == "__main__":
    {"sweep": sweep}[sys.argv[1]]()


# ---- the merge as a pipeline step ----------------------------------------------

def ward_merge(lab, feats, treed, threshold, new_mask=None):
    """Merge neighbouring segments in Ward-cost order until the next cost
    exceeds `threshold`; returns labels with the original ids (the surviving
    segment keeps its id).

    With `new_mask` (pixels re-segmented this date), a merge needs at least
    one side to be a new segment, and a merged segment is new only if both
    sides were. An old stand can absorb new pieces but never merges with
    another old stand, so unchanged forest is never redrawn."""
    u, inv = np.unique(lab, return_inverse=True)
    lc = inv.reshape(lab.shape).astype(np.int64)
    if u[0] != 0:
        lc += 1
        u = np.r_[0, u]
    N = len(u) - 1
    ok = lc > 0
    l = lc[ok]
    n = np.bincount(l, minlength=N + 1).astype(np.float64)
    s = np.stack([np.bincount(l, weights=f[ok], minlength=N + 1) for f in feats], 1)
    t = np.bincount(l, weights=treed[ok], minlength=N + 1)
    cls = t >= 0.5 * np.maximum(n, 1)
    if new_mask is None:
        new = np.ones(N + 1, bool)
    else:
        # New = mostly re-segmented this date. Phase 2 often folds a few
        # changed pixels into an existing stand; that stand is still old.
        new = np.bincount(lc[new_mask & ok], minlength=N + 1) > 0.5 * n
    if not new.any():
        return lab
    pairs = []
    for a, b in ((lc[:, :-1], lc[:, 1:]), (lc[:-1], lc[1:])):
        m = (a != b) & (a > 0) & (b > 0)
        pairs.append(np.stack([np.minimum(a[m], b[m]), np.maximum(a[m], b[m])], 1))
    pairs = np.unique(np.concatenate(pairs), axis=0)
    nbr = [set() for _ in range(N + 1)]
    for a, b in pairs:
        nbr[a].add(int(b))
        nbr[b].add(int(a))

    def allowed(a, b):
        return cls[a] == cls[b] and (new[a] or new[b])

    def cost(a, b):
        d = s[a] / n[a] - s[b] / n[b]
        return n[a] * n[b] / (n[a] + n[b]) * float((d * d).sum())

    ver = np.zeros(N + 1, np.int64)
    heap = [(cost(a, b), int(a), int(b), 0, 0) for a, b in pairs if allowed(a, b)]
    heapq.heapify(heap)
    parent = np.arange(N + 1)
    alive = np.ones(N + 1, bool)
    while heap:
        c, a, b, va_, vb_ = heapq.heappop(heap)
        if not (alive[a] and alive[b]) or ver[a] != va_ or ver[b] != vb_:
            continue
        if c > threshold:
            break
        if n[a] + n[b] > NMAX:
            continue
        keep, gone = (a, b) if (not new[a] or new[b]) else (b, a)   # an old stand keeps its id
        n[keep] += n[gone]
        s[keep] += s[gone]
        new[keep] = new[a] and new[b]
        alive[gone] = False
        parent[gone] = keep
        nbr[keep] |= nbr[gone]
        nbr[keep].discard(keep)
        nbr[keep].discard(gone)
        for x in nbr[gone]:
            if x != keep:
                nbr[x].discard(gone)
                nbr[x].add(keep)
        nbr[gone] = set()
        ver[keep] += 1
        for x in nbr[keep]:
            if alive[x] and allowed(keep, x):
                lo, hi = (keep, x) if keep < x else (x, keep)
                heapq.heappush(heap, (cost(lo, hi), lo, hi, int(ver[lo]), int(ver[hi])))
    root = parent.copy()
    for i in range(len(root)):
        r = i
        while root[r] != r:
            r = root[r]
        root[i] = r
    return u[root][lc].astype(lab.dtype)
