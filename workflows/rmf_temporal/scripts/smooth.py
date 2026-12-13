"""Topology-preserving smoothing of a stand label raster, for display.

The stand boundaries are split into arcs: chains of pixel edges between
junctions (corners where three or more stands meet). Each arc is smoothed once
-- staircase to edge midpoints, then Chaikin corner cutting -- with its
junction ends held fixed, and the faces are rebuilt from the smoothed arcs.
Neighbouring stands therefore share exactly the same smoothed line: no gaps,
no slivers. Coordinates are in pixels of the label array (x right, y down).
"""
from collections import defaultdict

import numpy as np
import shapely
from shapely.geometry import LineString

OUT = np.iinfo(np.uint32).max  # outside the window, distinct from nodata 0


def _edges(lab):
    """Unit boundary edges as (corner a, corner b, (label1, label2))."""
    h, w = lab.shape
    p = np.full((h + 2, w + 2), OUT, np.uint32)
    p[1:-1, 1:-1] = lab
    out = []
    # vertical edges between p[r, c] and p[r, c + 1]: x = c, y = r - 1 .. r
    r, c = np.nonzero(p[:, :-1] != p[:, 1:])
    for rr, cc in zip(r, c):
        a, b = p[rr, cc], p[rr, cc + 1]
        out.append(((cc, rr - 1), (cc, rr), (min(a, b), max(a, b))))
    # horizontal edges between p[r, c] and p[r + 1, c]: y = r, x = c - 1 .. c
    r, c = np.nonzero(p[:-1, :] != p[1:, :])
    for rr, cc in zip(r, c):
        a, b = p[rr, cc], p[rr + 1, cc]
        out.append(((cc - 1, rr), (cc, rr), (min(a, b), max(a, b))))
    return [e for e in out if e[2] != (OUT, OUT)]


def _arcs(edges):
    """Chain edges into arcs that end at junctions; closed loops come back closed."""
    at = defaultdict(list)
    for i, (a, b, _) in enumerate(edges):
        at[a].append(i)
        at[b].append(i)

    def is_node(pt):
        es = at[pt]
        return len(es) != 2 or edges[es[0]][2] != edges[es[1]][2]

    used = np.zeros(len(edges), bool)
    arcs = []

    def walk(start, i):
        pts, pt = [start], start
        while True:
            used[i] = True
            a, b, pair = edges[i]
            pt = b if a == pt else a
            pts.append(pt)
            if is_node(pt) or pt == start:
                return pts, pair
            i = next(j for j in at[pt] if not used[j])

    for pt in list(at):
        if is_node(pt):
            for i in at[pt]:
                if not used[i]:
                    pts, pair = walk(pt, i)
                    arcs.append((np.array(pts, float), pair, False))
    for i in range(len(edges)):
        if not used[i]:
            pts, pair = walk(edges[i][0], i)
            arcs.append((np.array(pts, float), pair, True))
    return arcs


def _smooth(pts, closed, iters):
    if len(pts) < 3:
        return pts
    if closed:
        p = pts[:-1]
        p = (p + np.roll(p, -1, 0)) / 2  # staircase -> edge midpoints
        for _ in range(iters):
            q = np.roll(p, -1, 0)
            p = np.stack([0.75 * p + 0.25 * q, 0.25 * p + 0.75 * q], 1).reshape(-1, 2)
        return np.vstack([p, p[:1]])
    p = np.vstack([pts[:1], (pts[:-1] + pts[1:]) / 2, pts[-1:]])
    for _ in range(iters):
        a, b = p[:-1], p[1:]
        mid = np.stack([0.75 * a + 0.25 * b, 0.25 * a + 0.75 * b], 1).reshape(-1, 2)
        p = np.vstack([p[:1], mid[1:-1], p[-1:]])
    return p


def smooth_lines(lab, iters=3, nodata_edges=False):
    """Smoothed arcs between two stands, with the (low, high) label pair of
    each, for drawing boundaries without building faces. With nodata_edges,
    also the arcs between a stand and nodata (label 0: water, roads,
    non-forest), so stands are closed where they meet the forest edge."""
    keep = (lambda a, b: b != OUT and b > 0) if nodata_edges else (lambda a, b: 0 < a and b != OUT)
    return [(_smooth(p, closed, iters), (int(a), int(b)))
            for p, (a, b), closed in _arcs(_edges(lab)) if keep(a, b)]


def smooth_stands(lab, iters=3):
    """Smoothed stand faces and drawable boundaries for a label window.

    Returns (faces, lines): faces is a list of (shapely Polygon, label) covering
    the window, label 0 for nodata; lines is a list of N x 2 arrays, the arcs
    between two stands (not nodata, not the window frame).
    """
    arcs = [(_smooth(p, closed, iters), pair, closed) for p, pair, closed in _arcs(_edges(lab))]
    noded = shapely.unary_union([LineString(p) for p, _, _ in arcs])
    faces = []
    h, w = lab.shape
    for poly in shapely.get_parts(shapely.polygonize(shapely.get_parts(noded))):
        # Majority of the pixel centres inside the face; a single interior
        # point can land on a neighbour's pixel in a thin, wiggly stand.
        x0, y0, x1, y1 = poly.bounds
        cs = np.arange(max(int(x0), 0), min(int(np.ceil(x1)), w))
        rs = np.arange(max(int(y0), 0), min(int(np.ceil(y1)), h))
        cc, rr = np.meshgrid(cs, rs)
        inside = shapely.contains_xy(poly, cc + 0.5, rr + 0.5)
        if inside.any():
            v, n = np.unique(lab[rr[inside], cc[inside]], return_counts=True)
            label = v[n.argmax()]
        else:
            pt = poly.representative_point()
            label = lab[min(int(pt.y), h - 1), min(int(pt.x), w - 1)]
        faces.append((poly, int(label)))
    lines = [p for p, (a, b), _ in arcs if 0 < a and b != OUT and b > 0]
    return faces, lines
