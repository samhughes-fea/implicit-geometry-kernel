"""The area between a region's outline and the element edges laid on it (R14 Section 3.4, BG-252).

A region of the section solid mesh is bounded by element edges, straight on a linear
element and parabolas on a quadratic one, and the region's own outline is a curve. The
slivers between the two are the part of the mesh's area error that the element size
explains. :func:`chord_area` sums them for one region, so that the check of the regions'
areas can take them off and hold what is left to a tight bound.
"""

from __future__ import annotations

from collections import Counter
from typing import Any, Iterable, Sequence

import numpy as np

from implicit_geometry_kernel.geos import dumps, lib, loads

__all__ = ["chord_area", "mean_thickness"]

#: An end of an edge is on the outline, or on a corner of it, within this share of the edge's length.
_NEAR = 1.0 / 16.0
#: Its two ends are not both farther off than this share: that edge has moved as a whole.
_MOVED = 1.0 / 64.0
#: A piece of a region under this share of its largest piece is round-off of the cut.
_CRUMB = 2.0**-20


def _cross(u: np.ndarray, v: np.ndarray) -> np.ndarray:
    return np.asarray(u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0])


class _Ring:
    """A closed outline with its running length and the running integral of ``x dy - y dx``."""

    def __init__(self, xy: Any, corner: float) -> None:
        X = np.asarray(xy, float)[:, :2]
        X = X[np.r_[True, np.any(np.diff(X, axis=0) != 0.0, axis=1)]]
        self.x = X if np.array_equal(X[0], X[-1]) else np.vstack([X, X[:1]])
        self.e = np.diff(self.x, axis=0)
        self.ds = np.linalg.norm(self.e, axis=1)
        self.s = np.r_[0.0, np.cumsum(self.ds)]
        self.i = np.r_[0.0, np.cumsum(_cross(self.x[:-1], self.x[1:]))]
        t = self.e / self.ds[:, None]
        turn = np.arccos(np.clip(np.sum(np.roll(t, 1, axis=0) * t, axis=1), -1.0, 1.0))
        self.corners = np.flatnonzero(turn > corner)

    def foot(self, p: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """The nearest point to each ``p``: its position, its point, the integral up to it, the distance."""
        r = p[:, None, :] - self.x[None, :-1]
        f = np.clip(np.sum(r * self.e, axis=2) / self.ds**2, 0.0, 1.0)
        d = np.linalg.norm(r - f[..., None] * self.e, axis=2)
        k = np.argmin(d, axis=1)
        n = np.arange(len(p))
        y = self.x[k] + f[n, k][:, None] * self.e[k]
        return self.s[k] + f[n, k] * self.ds[k], y, self.i[k] + _cross(self.x[k], y), d[n, k]

    def slivers(self, p: np.ndarray, q: np.ndarray, merge: float = np.inf) -> tuple[np.ndarray, np.ndarray]:
        """Twice the signed area between the outline and each chord ``p`` to ``q``; how far off both ends are.

        The outline's shorter way round is taken, against its own chord: what an end off
        the outline adds is a misplaced node, not the element size (BG-303), but where both
        ends are within ``merge`` of it: the mesher takes such points as one. A corner it
        passes close to one end is that end (a node on a mitre is a little off the
        outline's own corner). The area is zero where an end is not on the outline, where
        both are off it, or where the outline passes a corner anywhere else: an edge there
        is in the wrong place or cuts the corner, which no element size explains.
        """
        (sp, yp, ip, dp), (sq, yq, iq, dq) = self.foot(p), self.foot(q)
        L, whole = float(self.s[-1]), float(self.i[-1])
        out = np.zeros(len(p))
        for n, chord in enumerate(np.linalg.norm(q - p, axis=1)):
            if max(dp[n], dq[n]) > _NEAR * chord:
                continue
            ends = [(float(sp[n]), yp[n], float(ip[n])), (float(sq[n]), yq[n], float(iq[n]))]
            back = (ends[1][0] - ends[0][0]) % L > 0.5 * L
            if back:
                ends.reverse()
            length = (ends[1][0] - ends[0][0]) % L
            past = (self.s[self.corners] - ends[0][0]) % L
            on = past < length
            near = np.minimum(past, length - past) <= _NEAR * chord
            if np.any(on & ~near):
                continue
            for c, x in zip(self.corners[on], past[on], strict=True):
                ends[int(x > 0.5 * length)] = (float(self.s[c]), self.x[c], float(self.i[c]))
            (s0, y0, i0), (s1, y1, i1) = ends
            path = i1 - i0 + (whole if s1 < s0 else 0.0)
            if back:
                path, y0, y1 = -path, y1, y0
            offs = np.linalg.norm(p[n] - y0), np.linalg.norm(q[n] - y1)
            if min(offs) > _MOVED * chord:
                continue
            out[n] = path - float(_cross(y0, y1))
            if max(offs) <= merge:
                out[n] += float(_cross(p[n], y0) + _cross(y0, y1) + _cross(y1, q[n]) - _cross(p[n], q[n]))
        return out, dp + dq


def _pieces(polygons: Sequence[Any]) -> list[Any]:
    return [g for p in polygons for g in getattr(p, "geoms", [p])]


def mean_thickness(polygons: Sequence[Any]) -> float:
    """Twice the area of a thin region over its perimeter [m]."""
    rings = [np.asarray(r.coords, float)[:, :2] for g in _pieces(polygons) for r in (g.exterior, *g.interiors)]
    around = sum(float(np.linalg.norm(np.roll(r, -1, axis=0) - r, axis=1).sum()) for r in rings)
    return 2.0 * sum(float(p.area) for p in polygons) / around


def _outlines(polygons: Sequence[Any], gap: float) -> list[np.ndarray]:
    """The rings of a region: pieces that only touch are joined, and round-off crumbs left out."""
    parts = _pieces(polygons)
    if len(parts) > 1:
        joined = lib.unary_union([dumps(g) for g in parts])
        for grow in (gap, -gap):
            joined = lib.buffer(joined, grow, join_style=lib.GEOSBUF_JOIN_MITRE)
        parts = _pieces([loads(joined)])
        most = max(float(g.area) for g in parts)
        parts = [g for g in parts if float(g.area) > _CRUMB * most]
    return [np.asarray(r.coords, float) for g in parts for r in (g.exterior, *g.interiors)]


def chord_area(nodes: np.ndarray, elements: Iterable[Sequence[int]], polygons: Sequence[Any], corner: float,
               gap: float, merge: float = np.inf) -> float:
    """One region's area in its elements less the area under its outline, from the slivers [m²].

    ``elements`` are the region's own, corners first and counter-clockwise, then the
    mid-side nodes of a quadratic one, and ``polygons`` its parts in the section. The
    outline has a corner where it turns by more than ``corner`` [rad] at one point, and
    pieces no more than ``gap`` apart are one. An edge that is not on the outline (a wall that
    ends in the wrong place) adds nothing. The strip between an edge and the outline's chord
    is counted where both ends are within ``merge`` of the outline. A region with straight
    sides gives the mesher's merging length, since no curvature puts a node off them.
    """
    count: Counter[tuple[int, int]] = Counter()
    edges: dict[tuple[int, int], tuple[int, int, int]] = {}
    for el in elements:
        n = len(el) // 2 if len(el) > 4 else len(el)
        for i in range(n):
            a, b = int(el[i]), int(el[(i + 1) % n])
            key = (min(a, b), max(a, b))
            count[key] += 1
            edges[key] = (a, b, int(el[n + i]) if len(el) > n else -1)
    outer = np.array([e for key, e in edges.items() if count[key] == 1], int).reshape(-1, 3)
    if not len(outer):
        return 0.0
    p, q = nodes[outer[:, 0], :2], nodes[outer[:, 1], :2]
    # the area between a parabola and its chord is 4/3 of the triangle of its three points
    mid = np.where(outer[:, 2:] >= 0, nodes[outer[:, 2], :2], 0.5 * (p + q))
    edge = 4.0 / 3.0 * _cross(mid - p, q - p)
    rings = [_Ring(r, corner) for r in _outlines(polygons, gap)]
    found = [r.slivers(p, q, merge) for r in rings]
    best = np.argmin([d for _, d in found], axis=0)
    under = np.array([s for s, _ in found])[best, np.arange(len(p))]
    return 0.5 * float(np.sum(edge - under))
