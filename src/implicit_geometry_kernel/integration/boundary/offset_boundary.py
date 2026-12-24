"""Boundaries of clipped regions as true curves and cut lines, for Green's-theorem moments.

A section's wall solids and cores are polygons cut from one aerofoil polygon and its
inward offsets (skin depth, skin plus cap depth) by straight cuts (web faces, cap
ends, the skin's leading and trailing edge splits). A polygon edge between two
consecutive vertices of the aerofoil, or of one of its offsets, samples a smooth
curve; every other edge is a straight cut.

:class:`OffsetFamily` is the smooth curve behind the aerofoil polygon (the
section-curve spline, :class:`~implicit_geometry_kernel.sdf.shapes.smooth_curve.SmoothCurve`)
with its parallel curves ``c(s) - d n(s)``. :class:`BoundaryTagger` matches each
vertex of a clipped ring to the source ring it came from (exactly: polygon
Booleans keep input vertices), and :meth:`BoundaryTagger.path` returns the ring as
a :class:`BoundaryPath` of parallel-curve arcs and straight cuts, which
:func:`~implicit_geometry_kernel.integration.boundary.green.raw_moments` and
:func:`~implicit_geometry_kernel.integration.boundary.green.moment_sensitivity` integrate.

NumPy and ``sdf`` only (decision 0002).
"""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np
from numpy.typing import ArrayLike

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL
from implicit_geometry_kernel.integration.boundary.green import ClosedSpline


def _ring(points: ArrayLike) -> np.ndarray:
    p = np.asarray(points, float)[:, :2]
    if len(p) > 1 and np.array_equal(p[0], p[-1]):
        p = p[:-1]
    return p


def _despike(r: np.ndarray) -> np.ndarray:
    """Drop zero-width spikes (a vertex whose two edges run back along one line).

    Polygon Booleans can leave such a spike; it adds no area, but its two sides
    would count twice in a boundary integral of ``f V_n ds``.
    """
    r = np.asarray(r, float)
    changed = True
    while changed and len(r) > 3:
        changed = False
        a = r - np.roll(r, 1, axis=0)
        b = np.roll(r, -1, axis=0) - r
        la, lb = np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1)
        cross = np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
        dot = np.einsum("ij,ij->i", a, b)
        spike = (la > 0.0) & (lb > 0.0) & (dot < 0.0) & (cross <= 1e-9 * la * lb)
        spike |= (la == 0.0)
        if spike.any():
            r = r[~spike]
            changed = True
    return r


class OffsetFamily:
    """A closed C2 spline ``c(s)`` and its inward parallel curves ``X(s, d) = c(s) - d n(s)``.

    ``points`` are the vertices of the source polygon (the aerofoil). ``s`` is the
    spline's chord-length parameter (metres), ``n`` its outward unit normal and
    ``d`` the inward depth (metres). The spline is split where the polygon turns
    by more than ``corner_deg`` (see :class:`~implicit_geometry_kernel.integration.boundary.green.ClosedSpline`).
    """

    def __init__(self, points: ArrayLike, *, corner_deg: float = 30.0) -> None:
        spline = ClosedSpline(_ring(points).tolist(), corner_deg=corner_deg)
        self.curve = spline.curve
        seg = self.curve.segments()
        self._s0, self._s1 = seg["s0"], seg["s1"]
        self._y0, self._y1, self._m0, self._m1 = seg["y0"], seg["y1"], seg["m0"], seg["m1"]
        #: Total length of the parameter range (m).
        self.length = float(self.curve.length)
        #: Knots (segment starts) and corners, as ``s`` values.
        self.knots = np.sort(np.mod(self._s0, self.length))
        self.corners = np.mod(np.asarray(self.curve.corners, float), self.length)
        self.orientation = float(self.curve.orientation)

    def _derivatives(self, s: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        s = np.asarray(s, float).reshape(-1)
        start = self._s0[0]
        sq = start + np.mod(s - start, self.length)
        k = np.clip(np.searchsorted(self._s0, sq, side="right") - 1, 0, len(self._s0) - 1)
        h = (self._s1 - self._s0)[k][:, None]
        a = ((self._s1[k] - sq)[:, None]) / h
        b = 1.0 - a
        y0, y1, m0, m1 = self._y0[k], self._y1[k], self._m0[k], self._m1[k]
        c = a * y0 + b * y1 + ((a**3 - a) * m0 + (b**3 - b) * m1) * h * h / 6.0
        c1 = (y1 - y0) / h + (-(3 * a * a - 1) * m0 + (3 * b * b - 1) * m1) * h / 6.0
        c2 = a * m0 + b * m1
        return c, c1, c2

    def point(self, s: ArrayLike, depth: ArrayLike, order: int = 0) -> np.ndarray:
        """``X(s, d)`` (``order`` 0) or ``dX/ds`` (1) at each ``s``; ``depth`` broadcasts. ``(n, 2)``."""
        c, c1, c2 = self._derivatives(np.asarray(s, float))
        d = np.broadcast_to(np.asarray(depth, float), (len(c),))[:, None]
        sp = np.linalg.norm(c1, axis=1)[:, None]
        t = c1 / sp
        rot = self.orientation * np.array([[0.0, 1.0], [-1.0, 0.0]])  # (tx, ty) -> o (ty, -tx)
        n = t @ rot.T
        if order == 0:
            return c - d * n
        dt = (c2 * sp**2 - c1 * np.sum(c1 * c2, axis=1)[:, None]) / sp**3
        return c1 - d * (dt @ rot.T)

    def project(self, points: ArrayLike) -> tuple[np.ndarray, np.ndarray]:
        """Foot parameter ``s`` and inward depth ``d`` (positive inside) of each point.

        Vectorised Newton from the nearest of a dense sampling; a point whose foot
        is not normal to it (at a corner) falls back to the curve's own
        :meth:`~implicit_geometry_kernel.sdf.shapes.smooth_curve.SmoothCurve.distance`.
        """
        p = np.asarray(points, float).reshape(-1, 2)
        if not len(p):
            return np.empty(0), np.empty(0)
        if not hasattr(self, "_seed_s"):
            u = np.linspace(0.0, 1.0, 4, endpoint=False)
            self._seed_s = (self._s0[:, None] + (self._s1 - self._s0)[:, None] * u).ravel()
            self._seed_x = self._derivatives(self._seed_s)[0]
        s = np.empty(len(p))
        for a in range(0, len(p), 512):
            q = p[a:a + 512]
            d2 = np.sum((q[:, None, :] - self._seed_x[None, :, :]) ** 2, axis=2)
            s[a:a + 512] = self._seed_s[np.argmin(d2, axis=1)]
        hmax = float(np.max(self._s1 - self._s0))
        for _ in range(30):
            c, c1, c2 = self._derivatives(s)
            r = c - p
            g = np.sum(r * c1, axis=1)
            hh = np.sum(c1 * c1, axis=1) + np.sum(r * c2, axis=1)
            hh = np.where(hh > 0.0, hh, np.sum(c1 * c1, axis=1))
            step = np.clip(-g / hh, -0.5 * hmax, 0.5 * hmax)
            s = s + step
            if np.max(np.abs(step)) <= 1e-14 * max(1.0, self.length):
                break
        s = np.mod(s, self.length)
        c, c1, _ = self._derivatives(s)
        t = c1 / np.linalg.norm(c1, axis=1)[:, None]
        n = self.orientation * np.column_stack([t[:, 1], -t[:, 0]])
        r = p - c
        rn = np.linalg.norm(r, axis=1)
        along = np.abs(np.sum(r * t, axis=1))
        depth = -np.sum(r * n, axis=1)
        bad = along > _TOL.coincident * rn
        if self.corners.size:
            near = np.min(np.abs((s[:, None] - self.corners[None, :] + 0.5 * self.length) % self.length
                                 - 0.5 * self.length), axis=1)
            bad |= near <= 2.0 * hmax
        for i in np.flatnonzero(bad):
            cd = self.curve.distance(p[i])
            s[i], depth[i] = float(cd.s) % self.length, -float(cd.phi)
        return s, depth


class BoundaryPath:
    """A closed ring as pieces: parallel-curve arcs of an :class:`OffsetFamily` and straight cuts.

    Piece ``k`` runs from ``u = 0`` to ``1``. An arc runs ``s`` from ``s0[k]`` to
    ``s1[k]`` at depth ``depth[k]``; a cut runs straight from ``p0[k]`` to ``p1[k]``.
    Every point and derivative is turned by ``rotation`` radians about the origin
    (a section's twist). Satisfies the
    :class:`~implicit_geometry_kernel.integration.boundary.green.ClosedCurve` protocol.
    """

    def __init__(self, family: OffsetFamily | None, arc: np.ndarray, p0: np.ndarray, p1: np.ndarray,
                 s0: np.ndarray, s1: np.ndarray, depth: np.ndarray, *, rotation: float = 0.0) -> None:
        self.family = family
        self.arc = np.asarray(arc, bool)
        self.p0, self.p1 = np.asarray(p0, float).reshape(-1, 2), np.asarray(p1, float).reshape(-1, 2)
        self.s0, self.s1, self.depth = (np.asarray(v, float).reshape(-1) for v in (s0, s1, depth))
        c, s = np.cos(rotation), np.sin(rotation)
        self._rot = np.array([[c, -s], [s, c]])

    @property
    def arcs(self) -> int:
        """Number of curved pieces."""
        return int(self.arc.sum())

    def segments(self) -> int:
        return len(self.arc)

    def evaluate(self, segment: np.ndarray, u: np.ndarray, order: int = 0) -> np.ndarray:
        """Point (``order`` 0) or derivative in ``u`` (1) on piece ``segment`` at ``u`` in ``[0, 1]``."""
        k = np.asarray(segment, int).reshape(-1)
        uu = np.broadcast_to(np.asarray(u, float).reshape(-1), k.shape)
        out = np.empty((len(k), 2))
        line = ~self.arc[k]
        if line.any():
            a, b = self.p0[k[line]], self.p1[k[line]]
            out[line] = a + uu[line, None] * (b - a) if order == 0 else b - a
        if (~line).any():
            assert self.family is not None
            kk = k[~line]
            ds = self.s1[kk] - self.s0[kk]
            s = self.s0[kk] + uu[~line] * ds
            x = self.family.point(s, self.depth[kk], order)
            out[~line] = x if order == 0 else x * ds[:, None]
        return out @ self._rot.T


class _Source:
    def __init__(self, family: OffsetFamily, ring: np.ndarray, depth: float) -> None:
        self.v = ring
        self.m = len(ring)
        self.depth = float(depth)
        self.index = {tuple(p): k for k, p in enumerate(ring)}
        self.s, _ = family.project(ring)
        self.ok = np.ones(self.m, bool)


class BoundaryTagger:
    """Tags the edges of rings clipped from a source polygon and its inward offsets.

    ``source`` is the aerofoil polygon's ring and ``offsets`` maps each inward depth
    (m) to the rings of that offset polygon (as built by the polygon buffer). An edge
    of a clipped ring is an **arc** when both its ends lie on one source edge, or
    are consecutive vertices of one source ring, and the parallel curve between
    them is well defined (it does not run across a corner of the spline, nor past
    the point where another part of the curve is nearer). The arc is integrated on
    the parallel curve at the source ring's nominal depth, so the offsets' joins
    and the polygon's chords drop out. All other edges are straight **cuts**
    between the tagged ends (moved onto their curves).
    """

    def __init__(self, source: ArrayLike, offsets: Mapping[float, Sequence[ArrayLike]] | None = None,
                 *, corner_deg: float = 30.0) -> None:
        ring = _ring(source)
        self.family = OffsetFamily(ring, corner_deg=corner_deg)
        self._sources = [_Source(self.family, ring, 0.0)]
        for depth, rings in (offsets or {}).items():
            for r in rings:
                rr = _ring(r)
                if len(rr) >= 3:
                    self._sources.append(_Source(self.family, rr, float(depth)))
        self._tags: dict[tuple[float, float], tuple[int, float, int, int] | None] = {}
        self._tol = 1e-9 * self.family.length
        for src in self._sources:
            src.ok = self._edges_ok(src)

    def _tag(self, p: np.ndarray) -> tuple[int, float, int, int] | None:
        """``(source, s, vertex or -1, edge or -1)`` for a point on a usable source edge, else None."""
        key = (float(p[0]), float(p[1]))
        if key in self._tags:
            return self._tags[key]
        out = None
        for j, src in enumerate(self._sources):
            k = src.index.get(key)
            if k is not None:
                if src.ok[k] or src.ok[k - 1]:
                    out = (j, float(src.s[k]), k, -1)
                break
        else:
            for j, src in enumerate(self._sources):
                a, b = src.v, np.roll(src.v, -1, axis=0)
                ab, ap = b - a, p - a
                l2 = np.einsum("ij,ij->i", ab, ab)
                ln = np.sqrt(np.where(l2 > 0.0, l2, 1.0))
                t = np.einsum("ij,ij->i", ap, ab) / np.where(l2 > 0.0, l2, 1.0)
                off = np.abs(ab[:, 0] * ap[:, 1] - ab[:, 1] * ap[:, 0]) / ln
                hit = np.flatnonzero((t > 0.0) & (t < 1.0) & (off < self._tol))
                if len(hit):
                    e = int(hit[np.argmin(off[hit])])
                    if src.ok[e]:
                        s0 = float(src.s[e])
                        step = self._span(s0, float(src.s[(e + 1) % src.m]))
                        out = (j, (s0 + float(t[e]) * step) % self.family.length, -1, e)
                    break
        self._tags[key] = out
        return out

    def _edge(self, ta: tuple[int, float, int, int], tb: tuple[int, float, int, int]) -> int:
        """The source edge both tagged points lie on (in either order), or -1."""
        if ta[0] != tb[0]:
            return -1
        m = self._sources[ta[0]].m
        ka, ea, kb, eb = ta[2], ta[3], tb[2], tb[3]
        if ka >= 0 and kb >= 0:
            return ka if (kb - ka) % m == 1 else (kb if (ka - kb) % m == 1 else -1)
        if ka >= 0:
            return eb if ka in (eb, (eb + 1) % m) else -1
        if kb >= 0:
            return ea if kb in (ea, (ea + 1) % m) else -1
        return ea if ea == eb else -1

    def _span(self, sa: Any, sb: Any) -> Any:
        """Signed shortest parameter step from ``sa`` to ``sb`` on the closed curve."""
        L = self.family.length
        return (np.asarray(sb) - sa + 0.5 * L) % L - 0.5 * L

    def _edges_ok(self, src: _Source) -> np.ndarray:
        """Which edges of a source ring sample one smooth arc of their parallel curve.

        An edge is not an arc if its parameter step is zero or more than twice its
        chord (its ends lie on different parts of the curve, as across a trailing
        edge); and, for an offset, if it ends at or runs across a corner of the
        spline, or its parallel curve's mid-point is nearer another part of the
        curve than the depth (past the offset's medial axis).
        """
        fam = self.family
        sa = src.s
        step = self._span(sa, np.roll(sa, -1))
        chord = np.linalg.norm(np.roll(src.v, -1, axis=0) - src.v, axis=1)
        ok = (step != 0.0) & (np.abs(step) <= 2.0 * chord + self._tol)
        if src.depth > 0.0 and ok.any():
            if fam.corners.size:
                rel = (fam.corners[None, :] - sa[:, None]) * np.sign(step)[:, None]
                rel = np.mod(rel, fam.length)
                cross = np.any((rel >= -1e-12) & (rel <= np.abs(step)[:, None] + 1e-9 * fam.length), axis=1)
                gap = np.abs(self._span(sa[:, None], fam.corners[None, :]))
                at = np.min(gap, axis=1) <= 1e-9 * fam.length
                ok &= ~cross & ~at & ~np.roll(at, -1)
            idx = np.flatnonzero(ok)
            if len(idx):
                sm = np.mod(sa[idx] + 0.5 * step[idx], fam.length)
                xm = fam.point(sm, src.depth)
                s_back, d_back = fam.project(xm)
                good = (np.abs(d_back - src.depth) <= self._tol) & (np.abs(self._span(sm, s_back)) <= 1e-6 * fam.length)
                ok[idx[~good]] = False
        return ok

    def path(self, ring: ArrayLike, *, rotation: float = 0.0) -> BoundaryPath:
        """``ring`` (one polygon ring, in the source's frame) as arcs and cuts; turned by ``rotation``."""
        r = _despike(_ring(ring))
        n = len(r)
        tags = [self._tag(p) for p in r]
        q = r.copy()
        snap = [(i, t) for i, t in enumerate(tags) if t is not None and (self._sources[t[0]].depth > 0.0 or t[2] < 0)]
        if snap:
            q[[i for i, _ in snap]] = self.family.point(np.array([t[1] for _, t in snap]),
                                                        np.array([self._sources[t[0]].depth for _, t in snap]))
        fam = self.family
        arc, p0, p1, s0, s1, dep = [], [], [], [], [], []
        for i in range(n):
            j = (i + 1) % n
            ta, tb = tags[i], tags[j]
            is_arc = False
            sa = step = depth = 0.0
            if ta is not None and tb is not None:
                sa = ta[1]
                e = self._edge(ta, tb)
                step = float(self._span(ta[1], tb[1]))
                depth = self._sources[ta[0]].depth
                is_arc = e >= 0 and bool(self._sources[ta[0]].ok[e]) and step != 0.0
            if not is_arc:
                arc.append(False)
                p0.append(q[i])
                p1.append(q[j])
                s0.append(0.0)
                s1.append(0.0)
                dep.append(0.0)
                continue
            # split at the knots inside, so each piece is one cubic of c(s)
            sb = sa + step
            lo, hi = min(sa, sb), max(sa, sb)
            inner = np.concatenate([fam.knots - fam.length, fam.knots, fam.knots + fam.length])
            inner = inner[(inner > lo + _TOL.coincident) & (inner < hi - _TOL.coincident)]
            cuts = np.concatenate([[sa], inner if step > 0 else inner[::-1], [sb]])
            for a, b in zip(cuts[:-1], cuts[1:]):
                arc.append(True)
                p0.append(q[i])
                p1.append(q[j])
                s0.append(a)
                s1.append(b)
                dep.append(depth)
        return BoundaryPath(fam, np.array(arc), np.array(p0), np.array(p1), np.array(s0), np.array(s1),
                            np.array(dep), rotation=rotation)


def polygon_path(ring: ArrayLike, *, rotation: float = 0.0) -> BoundaryPath:
    """``ring`` as straight cuts only (the shoelace polygon), turned by ``rotation``."""
    r = _ring(ring)
    n = len(r)
    z = np.zeros(n)
    return BoundaryPath(None, np.zeros(n, bool), r, np.roll(r, -1, axis=0), z, z, z, rotation=rotation)


__all__ = ["BoundaryPath", "BoundaryTagger", "OffsetFamily", "polygon_path"]
