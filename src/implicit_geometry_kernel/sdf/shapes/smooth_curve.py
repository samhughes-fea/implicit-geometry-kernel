"""Smooth plane curves through given points, with an analytic distance field (decision 0017).

A :class:`SmoothCurve` is a C2 cubic spline through a polyline's own vertices,
parametrised by chord length ``s`` in metres:

* vertices that lie on the chord between their neighbours (points a cut
  inserted on a straight segment) are dropped, so they do not bend the curve,
  and the chord length of what is left equals the polyline's arc length;
* the curve is split at corners (a turn of more than ``corner_deg`` at one
  vertex) and each smooth piece is splined on its own (not-a-knot ends), or,
  on a closed curve with no corner, as one periodic spline;
* a piece of two vertices is a straight line.

From the spline the curve gives its point, tangent, curvature and the
closest point to any query by Newton's method, and from those the signed
distance with its gradient and Hessian (:func:`distance_hessian`). The
leave-one-out check (:meth:`SmoothCurve.sampling`) drops each interior knot in
turn and measures how far the spline through the others passes from it, the
same test as for span laws: a curve that fails it is too sparse to be splined
without inventing shape.

Sign convention: the normal is the tangent turned clockwise, ``(t_y, -t_x)``,
reversed on a clockwise closed curve, so on a closed curve it always points
out and the distance is negative inside. The parameter runs in the order the
points were given. A curvature is positive when the
curve bends towards the normal (a convex closed curve has negative curvature).

This module depends on NumPy only, like the rest of ``sdf/``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Sequence

import numpy as np
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

#: A vertex is on the chord between its neighbours when its distance from that
#: chord is below this fraction of the chord's length.
COLLINEAR_TOL = DEFAULT_TOLERANCES.collinear


def distance_hessian(normal, curvatures, directions, distance: float) -> np.ndarray:
    """Hessian of a signed distance field from the surface data at the foot point.

    Parameters
    ----------
    normal:
        Unit normal at the foot (the distance gradient), shape ``(d,)``.
    curvatures:
        Principal curvatures at the foot, positive when the surface bends
        towards ``normal`` (one value for a plane curve, two for a surface).
    directions:
        Unit principal directions at the foot, one per curvature.
    distance:
        Signed distance of the query point, positive on the normal's side.

    Returns
    -------
    numpy.ndarray
        ``(d, d)`` Hessian ``sum_i -k_i / (1 - k_i phi) e_i e_i^T``; zero along
        the normal. It is infinite at a centre of curvature (``k_i phi = 1``),
        where the distance is not differentiable.
    """
    n = np.asarray(normal, float)
    hess = np.zeros((n.size, n.size))
    for k, e in zip(np.atleast_1d(curvatures), directions):
        e = np.asarray(e, float)
        den = 1.0 - float(k) * float(distance)
        if den <= 0.0:
            raise ValueError("the point is at or beyond a centre of curvature; the distance is not smooth there")
        hess += (-float(k) / den) * np.outer(e, e)
    return hess


@dataclass(frozen=True)
class CurveDistance:
    """Signed distance from a :class:`SmoothCurve`, with its gradient and Hessian.

    Attributes
    ----------
    phi:
        Signed distance, metres (positive on the normal's side).
    gradient:
        ``(2,)`` unit gradient of ``phi`` (the normal at the foot, or the
        direction from an end or corner).
    hessian:
        ``(2, 2)`` Hessian of ``phi``.
    s:
        Chord-length parameter of the foot, metres.
    foot:
        ``(2,)`` closest point on the curve.
    curvature:
        Curvature at the foot (``nan`` when the foot is an end or corner that
        the point is not normal to).
    """

    phi: float
    gradient: np.ndarray
    hessian: np.ndarray
    s: float
    foot: np.ndarray
    curvature: float


@dataclass(frozen=True)
class CurveSampling:
    """Leave-one-out check of a curve's knots (the section analogue of a span law's check).

    Attributes
    ----------
    s:
        Chord-length parameter of every knot, metres.
    loo_error:
        Distance from each knot to the spline through the other knots of its
        piece; zero at piece ends and on pieces of fewer than four knots.
    tolerance:
        The absolute tolerance used, metres.
    """

    s: np.ndarray
    loo_error: np.ndarray
    tolerance: float

    @property
    def ok(self) -> bool:
        """True when every leave-one-out error is within the tolerance."""
        return bool(np.all(self.loo_error <= self.tolerance))

    @property
    def worst(self) -> tuple[float, float]:
        """``(s, error)`` of the worst knot."""
        if self.loo_error.size == 0:
            return 0.0, 0.0
        i = int(np.argmax(self.loo_error))
        return float(self.s[i]), float(self.loo_error[i])


def _second_not_a_knot(t: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Knot second derivatives of the not-a-knot cubic spline through ``(t, y)``; ``y`` is ``(n, m)``."""
    n = len(t)
    m = np.zeros_like(y)
    if n < 3:
        return m
    h = np.diff(t)
    d = np.diff(y, axis=0) / h[:, None]
    if n == 3:
        m[:] = 2.0 * (d[1] - d[0]) / (h[0] + h[1])
        return m
    a = np.zeros((n, n))
    rhs = np.zeros_like(y)
    a[0, 0], a[0, 1], a[0, 2] = h[1], -(h[0] + h[1]), h[0]
    a[-1, -3], a[-1, -2], a[-1, -1] = h[-1], -(h[-2] + h[-1]), h[-2]
    k = np.arange(1, n - 1)
    a[k, k - 1] = h[k - 1]
    a[k, k] = 2.0 * (h[k - 1] + h[k])
    a[k, k + 1] = h[k]
    rhs[1:-1] = 6.0 * (d[1:] - d[:-1])
    return np.linalg.solve(a, rhs)


def _second_periodic(t: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Knot second derivatives of the periodic cubic spline; ``t``/``y`` repeat the first knot at the end."""
    n = len(t) - 1  # distinct knots
    h = np.diff(t)
    d = np.diff(y, axis=0) / h[:, None]
    a = np.zeros((n, n))
    rhs = np.zeros((n, y.shape[1]))
    for k in range(n):
        hp = h[k - 1]  # interval before knot k (wraps)
        hn = h[k]
        a[k, (k - 1) % n] += hp
        a[k, k] += 2.0 * (hp + hn)
        a[k, (k + 1) % n] += hn
        rhs[k] = 6.0 * (d[k] - d[k - 1])
    m = np.linalg.solve(a, rhs)
    return np.vstack([m, m[:1]])


class _Piece:
    """One C2 cubic spline segment run between two corners (or round a closed curve)."""

    def __init__(self, s: np.ndarray, pts: np.ndarray, periodic: bool) -> None:
        self.s, self.p, self.periodic = s, pts, bool(periodic)
        self.m = _second_periodic(s, pts) if periodic else _second_not_a_knot(s, pts)

    def eval(self, sq: float, order: int, extend: bool = False) -> np.ndarray:
        s, p, m = self.s, self.p, self.m
        if extend and (sq < s[0] or sq > s[-1]):
            end = 0 if sq < s[0] else -1
            base = self.eval(float(s[end]), 0)
            tan = self.eval(float(s[end]), 1)
            if order == 0:
                return base + (sq - s[end]) * tan
            return tan if order == 1 else np.zeros(2)
        k = int(np.clip(np.searchsorted(s, sq, side="right") - 1, 0, len(s) - 2))
        h = s[k + 1] - s[k]
        a = (s[k + 1] - sq) / h
        b = (sq - s[k]) / h
        if order == 0:
            return a * p[k] + b * p[k + 1] + ((a**3 - a) * m[k] + (b**3 - b) * m[k + 1]) * h * h / 6.0
        if order == 1:
            return (p[k + 1] - p[k]) / h + (-(3 * a * a - 1) * m[k] + (3 * b * b - 1) * m[k + 1]) * h / 6.0
        return a * m[k] + b * m[k + 1]


def _drop_collinear(pts: np.ndarray, closed: bool) -> np.ndarray:
    """Indices of ``pts`` to keep: every vertex but those on the chord between their neighbours."""
    n = len(pts)
    keep = np.ones(n, bool)
    idx = range(n) if closed else range(1, n - 1)
    for i in idx:
        a, b, c = pts[i - 1], pts[i], pts[(i + 1) % n]
        chord = c - a
        length = float(np.hypot(*chord))
        if length <= 0.0:
            continue
        off = abs(chord[0] * (b - a)[1] - chord[1] * (b - a)[0]) / length
        inside = 0.0 < float((b - a) @ chord) < length * length
        if off <= COLLINEAR_TOL * length and inside:
            keep[i] = False
    return np.nonzero(keep)[0]


class SmoothCurve:
    """C2 cubic spline through a polyline's vertices, split at corners.

    Parameters
    ----------
    points:
        ``(n, 2)`` vertices (extra columns are ignored). On a closed curve a
        repeated closing vertex is dropped.
    closed:
        True for a closed curve (a section's skin loop).
    corner_deg:
        A vertex where the polyline turns by more than this (degrees) is a
        corner: the curve is only C0 there. Default 30.
    extend:
        On an open curve, continue each end along its end tangent, so a
        point beyond an end projects onto that line (a web's mid-line meeting
        a skin that bulges past the web's end point).

    Notes
    -----
    The parameter ``s`` runs from 0 to :attr:`length` along the vertices'
    order; it is the polyline's arc length at every kept vertex, so a point at
    a fraction ``u`` of the polyline's length is near ``s = u * length``.
    """

    def __init__(self, points, *, closed: bool = False, corner_deg: float = 30.0, extend: bool = False) -> None:
        pts = np.asarray(points, float)
        if pts.ndim != 2 or pts.shape[1] < 2:
            raise ValueError("points must be (n, 2)")
        pts = pts[:, :2]
        keep = np.concatenate([[True], np.linalg.norm(np.diff(pts, axis=0), axis=1) > 1e-14])
        pts = pts[keep]
        if closed and len(pts) > 1 and np.linalg.norm(pts[0] - pts[-1]) <= 1e-14:
            pts = pts[:-1]
        if len(pts) < (3 if closed else 2):
            raise ValueError("a curve needs two points (three when closed)")
        self.closed = bool(closed)
        self.extend = bool(extend) and not self.closed
        self.corner_deg = float(corner_deg)
        #: +1, or -1 on a clockwise closed curve, so the normal points out.
        self.orientation = 1.0
        if self.closed:
            x, y = pts[:, 0], pts[:, 1]
            if 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)) < 0.0:
                self.orientation = -1.0
        ring = np.vstack([pts, pts[:1]]) if self.closed else pts
        arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(ring, axis=0), axis=1))])
        #: Arc length of the input polyline (the parameter's range).
        self.length = float(arc[-1])
        #: The input vertices and their ``s``.
        self.vertices = pts
        self.vertex_s = arc[:-1] if self.closed else arc
        kept = _drop_collinear(pts, self.closed)
        kp, ks = pts[kept], arc[kept]
        corners = self._corners(kp)
        self.corners = ks[corners] if len(corners) else np.empty(0)
        self._pieces: list[_Piece] = []
        if self.closed:
            if len(corners) == 0:
                self._pieces.append(_Piece(np.concatenate([ks, [self.length + ks[0]]]),
                                           np.vstack([kp, kp[:1]]), periodic=True))
                self._shift = float(ks[0])
            else:
                order = list(corners) + [corners[0] + len(kp)]
                for a, b in zip(order[:-1], order[1:]):
                    idx = np.arange(a, b + 1)
                    s = np.where(idx >= len(kp), ks[idx % len(kp)] + self.length, ks[idx % len(kp)])
                    self._pieces.append(_Piece(s, kp[idx % len(kp)], periodic=False))
                self._shift = float(ks[corners[0]])
        else:
            bounds = [0] + list(corners) + [len(kp) - 1]
            for a, b in zip(bounds[:-1], bounds[1:]):
                self._pieces.append(_Piece(ks[a:b + 1], kp[a:b + 1], periodic=False))
            self._shift = 0.0
        self._starts = np.array([p.s[0] for p in self._pieces])
        dense = []
        for i, pc in enumerate(self._pieces):
            for k in range(len(pc.s) - 1):
                for f in np.linspace(0.0, 1.0, 9)[:-1]:
                    sq = pc.s[k] + f * (pc.s[k + 1] - pc.s[k])
                    dense.append((i, sq, *pc.eval(sq, 0)))
            dense.append((i, pc.s[-1], *pc.p[-1]))
        arr = np.asarray(dense, float)
        self._seed_piece = arr[:, 0].astype(int)
        self._seed_s = arr[:, 1]
        self._seed_xy = arr[:, 2:]

    def segments(self) -> dict[str, np.ndarray]:
        """Every cubic segment in order: ``s0``, ``s1`` (``(m,)``), end points ``y0``, ``y1`` and end second derivatives ``m0``, ``m1`` (``(m, 2)``).

        On ``[s0, s1]`` with ``a = (s1 - s)/h``, ``b = 1 - a``, ``h = s1 - s0``
        the curve is ``a y0 + b y1 + ((a^3 - a) m0 + (b^3 - b) m1) h^2 / 6``,
        a cubic, so polynomial integrals along it are exact by Gauss rules.

        Returns
        -------
        dict
            Arrays keyed ``s0``, ``s1``, ``y0``, ``y1``, ``m0``, ``m1``.
        """
        out: dict[str, list[np.ndarray]] = {k: [] for k in ("s0", "s1", "y0", "y1", "m0", "m1")}
        for pc in self._pieces:
            out["s0"].append(pc.s[:-1])
            out["s1"].append(pc.s[1:])
            out["y0"].append(pc.p[:-1])
            out["y1"].append(pc.p[1:])
            out["m0"].append(pc.m[:-1])
            out["m1"].append(pc.m[1:])
        return {k: np.concatenate(v) for k, v in out.items()}

    def _corners(self, kp: np.ndarray) -> np.ndarray:
        n = len(kp)
        if n < 3:
            return np.empty(0, int)
        if self.closed:
            prev, nxt = kp - np.roll(kp, 1, axis=0), np.roll(kp, -1, axis=0) - kp
            idx = np.arange(n)
        else:
            prev, nxt = kp[1:-1] - kp[:-2], kp[2:] - kp[1:-1]
            idx = np.arange(1, n - 1)
        ang = np.arctan2(prev[:, 0] * nxt[:, 1] - prev[:, 1] * nxt[:, 0], np.einsum("ij,ij->i", prev, nxt))
        return idx[np.abs(np.degrees(ang)) > self.corner_deg]

    # -- parameter handling ------------------------------------------------
    def _local(self, s: float) -> tuple[_Piece, float]:
        sq = float(s)
        if self.closed:
            sq = self._shift + (sq - self._shift) % self.length
        elif not self.extend:
            sq = float(np.clip(sq, 0.0, self.length))
        i = int(np.clip(np.searchsorted(self._starts, sq, side="right") - 1, 0, len(self._pieces) - 1))
        return self._pieces[i], sq

    def _map(self, s, fn):
        """Apply the scalar ``fn`` to ``s`` (a number or an array), stacking the results."""
        if np.ndim(s) == 0:
            return fn(float(s))
        return np.array([fn(float(v)) for v in np.ravel(np.asarray(s, float))])

    def __call__(self, s) -> np.ndarray:
        """Point(s) at chord-length parameter ``s`` (metres): ``(2,)``, or ``(n, 2)`` for an array."""
        return self._map(s, lambda v: self._d(v, 0))

    def at_fraction(self, u) -> np.ndarray:
        """Point(s) at fraction ``u`` of the length (the polyline's normalised arc length).

        Parameters
        ----------
        u : float or array_like
            Fractions in ``[0, 1]``.

        Returns
        -------
        numpy.ndarray
            ``(2,)``, or ``(n, 2)`` for an array.
        """
        return self(np.asarray(u, float) * self.length)

    def _d(self, s: float, order: int) -> np.ndarray:
        pc, sq = self._local(s)
        return pc.eval(sq, order, extend=self.extend)

    def derivative(self, s, order: int = 1) -> np.ndarray:
        """``d^order x / ds^order`` at ``s`` (``order`` 0, 1 or 2): ``(2,)`` or ``(n, 2)``.

        Parameters
        ----------
        s : float or array_like
            Chord-length parameter in metres.
        order : int, optional
            0, 1 or 2 (default 1).

        Returns
        -------
        numpy.ndarray
            ``(2,)``, or ``(n, 2)`` for an array of ``s``.
        """
        return self._map(s, lambda v: self._d(v, order))

    def _tangent(self, s: float) -> np.ndarray:
        d = self._d(s, 1)
        return d / np.linalg.norm(d)

    def tangent(self, s) -> np.ndarray:
        """Unit tangent at ``s``: ``(2,)`` or ``(n, 2)``.

        Parameters
        ----------
        s : float or array_like
            Chord-length parameter in metres.

        Returns
        -------
        numpy.ndarray
            ``(2,)``, or ``(n, 2)`` for an array of ``s``.
        """
        return self._map(s, self._tangent)

    def _normal(self, s: float) -> np.ndarray:
        t = self._tangent(s)
        return self.orientation * np.array([t[1], -t[0]])

    def normal(self, s) -> np.ndarray:
        """Unit normal ``(t_y, -t_x)`` at ``s``, reversed on a clockwise closed curve (so it points out).

        Parameters
        ----------
        s : float or array_like
            Chord-length parameter in metres.

        Returns
        -------
        numpy.ndarray
            ``(2,)``, or ``(n, 2)`` for an array of ``s``.
        """
        return self._map(s, self._normal)

    def _curvature(self, s: float) -> float:
        d1, d2 = self._d(s, 1), self._d(s, 2)
        speed = float(np.linalg.norm(d1))
        if speed <= 0.0:
            return 0.0
        n = self.orientation * np.array([d1[1], -d1[0]]) / speed
        return float(d2 @ n) / speed**2

    def curvature(self, s):
        """Signed curvature at ``s`` (1/m), positive when bending towards the normal; a float or ``(n,)``.

        Parameters
        ----------
        s : float or array_like
            Chord-length parameter in metres.

        Returns
        -------
        float or numpy.ndarray
            Curvature in 1/m.
        """
        return self._map(s, self._curvature)

    # -- closest point and distance ----------------------------------------
    def _newton(self, p: np.ndarray, i: int, s: float, tol: float, max_iter: int) -> float:
        """Newton on piece ``i`` from ``s``; a periodic piece wraps, an open one stops at its ends."""
        piece = self._pieces[i]
        if piece.periodic:
            lo, hi = -np.inf, np.inf
        else:
            lo, hi = float(piece.s[0]), float(piece.s[-1])
            if self.extend:
                lo = -np.inf if i == 0 else lo
                hi = np.inf if i == len(self._pieces) - 1 else hi
        for _ in range(max_iter):
            if piece.periodic:
                _pc, sq = self._local(s)
                x, d1, d2 = (piece.eval(sq, k) for k in (0, 1, 2))
            else:
                x, d1, d2 = (piece.eval(s, k, self.extend) for k in (0, 1, 2))
            r = x - p
            g = float(r @ d1)
            hh = float(d1 @ d1 + r @ d2)
            step = -g / hh if hh > 0.0 else -g / max(float(d1 @ d1), 1e-300)
            s_new = float(np.clip(s + step, lo, hi))
            if abs(s_new - s) <= tol * max(1.0, self.length):
                return s_new
            s = s_new
        return s

    def closest(self, point, *, s0: float | None = None, tol: float = 1e-13, max_iter: int = 40) -> float:
        """Parameter ``s`` of the closest point on the curve to ``point`` (Newton).

        The start is the nearest of a dense sampling of the curve (or ``s0``).
        Where Newton stops at a corner, the piece on the corner's other side is
        tried too and the nearer foot kept. On a closed curve ``s`` is in
        ``[0, length)``.

        Parameters
        ----------
        point : array_like
            Point; its first two coordinates are used.
        s0 : float, optional
            Start parameter; default the nearest dense sample.
        tol : float, optional
            Newton step, as a fraction of the curve length, at which it stops (default
            1e-13).
        max_iter : int, optional
            Iteration limit per piece (default 40).

        Returns
        -------
        float
            The parameter ``s`` of the foot.
        """
        p = np.asarray(point, float)[:2]
        if s0 is None:
            k = int(np.argmin(np.einsum("ij,ij->i", self._seed_xy - p, self._seed_xy - p)))
            i, s = int(self._seed_piece[k]), float(self._seed_s[k])
        else:
            _pc, s = self._local(s0)
            i = int(np.clip(np.searchsorted(self._starts, s, side="right") - 1, 0, len(self._pieces) - 1))
        best = self._newton(p, i, s, tol, max_iter)
        piece = self._pieces[i]
        if not piece.periodic and len(self._pieces) > 1:
            n = len(self._pieces)
            for end, j in ((float(piece.s[0]), i - 1), (float(piece.s[-1]), i + 1)):
                if abs(best - end) > tol * max(1.0, self.length):
                    continue
                if not self.closed and not 0 <= j < n:
                    continue
                other = self._pieces[j % n]
                start = float(other.s[-1]) if j < i else float(other.s[0])
                cand = self._newton(p, j % n, start, tol, max_iter)
                if np.linalg.norm(self(cand) - p) < np.linalg.norm(self(best) - p):
                    best = cand
        if self.closed:
            best = float(best % self.length)
        return best

    def distance(self, point, *, s0: float | None = None) -> CurveDistance:
        """Signed distance from ``point`` with its analytic gradient and Hessian.

        Positive on the normal's side (outside a closed curve). Where the foot
        is an end or a corner the point is not normal to, the distance is to
        that point, signed by the side the point is on.

        Parameters
        ----------
        point : array_like
            Point; its first two coordinates are used.
        s0 : float, optional
            Start parameter for :meth:`closest`.

        Returns
        -------
        CurveDistance
            Distance, gradient, Hessian, foot parameter and point, curvature at the
            foot.
        """
        p = np.asarray(point, float)[:2]
        s = self.closest(p, s0=s0)
        foot = self(s)
        tan = self.tangent(s)
        n = self.normal(s)
        r = p - foot
        rn = float(np.linalg.norm(r))
        along = abs(float(r @ tan))
        if rn > 0.0 and along > 1e-9 * max(rn, 1e-12) and along > 1e-12:
            sign = 1.0 if float(r @ n) >= 0.0 else -1.0
            g = r / rn
            phi = sign * rn
            hess = sign * (np.eye(2) - np.outer(g, g)) / rn
            return CurveDistance(phi, sign * g, hess, float(s), foot, float("nan"))
        phi = float(r @ n)
        k = self.curvature(s)
        return CurveDistance(phi, n, distance_hessian(n, [k], [tan], phi), float(s), foot, k)

    def distances(self, points) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """:meth:`distance` at each of ``(n, 2)`` points: ``phi (n,)``, ``gradient (n, 2)``, ``hessian (n, 2, 2)``.

        Parameters
        ----------
        points : array_like
            Points, shape ``(n, 2)``.

        Returns
        -------
        tuple of numpy.ndarray
            ``(phi, gradient, hessian)``.
        """
        ds = [self.distance(p) for p in np.asarray(points, float).reshape(-1, np.shape(points)[-1])]
        return (np.array([d.phi for d in ds]), np.array([d.gradient for d in ds]).reshape(-1, 2),
                np.array([d.hessian for d in ds]).reshape(-1, 2, 2))

    def field(self) -> Callable[[np.ndarray], tuple[float, np.ndarray]]:
        """``p -> (phi, gradient)``, for :func:`~implicit_geometry_kernel.sdf.analysis.solve.intersect_fields`.

        Returns
        -------
        collections.abc.Callable
            ``p -> (phi, gradient)``.
        """
        def _f(p: np.ndarray) -> tuple[float, np.ndarray]:
            d = self.distance(p)
            return d.phi, d.gradient
        return _f

    # -- sampling check ----------------------------------------------------
    def sampling(self, *, rtol: float = 1e-3, atol: float = 0.0, window: int = 8) -> CurveSampling:
        """Leave-one-out check of every interior knot of every piece.

        Each knot is dropped in turn and a spline through its ``window``
        neighbours on either side (a spline's dependence on a knot decays by
        about a quarter per knot, so a wider fit gives the same answer) is
        evaluated at its parameter; the error is the distance between the two
        points. End knots of an open piece have nothing to predict them and
        score zero. The tolerance is ``atol + rtol * extent``, with ``extent``
        the larger of the curve's x and y ranges.

        Parameters
        ----------
        rtol : float, optional
            Tolerance as a fraction of the curve's extent (default 1e-3).
        atol : float, optional
            Absolute tolerance in metres (default 0).
        window : int, optional
            Neighbours on each side used to predict a dropped knot (default 8, at least
            2).

        Returns
        -------
        CurveSampling
            Knot parameters, errors and the tolerance.
        """
        extent = float(max(np.ptp(self.vertices[:, 0]), np.ptp(self.vertices[:, 1]), 1e-12))
        tol = float(atol) + float(rtol) * extent
        w = max(int(window), 2)
        ss: list[float] = []
        errs: list[float] = []
        for pc in self._pieces:
            periodic = pc.periodic
            n = len(pc.s) - 1 if periodic else len(pc.s)
            for k in range(n):
                ss.append(float(pc.s[k]))
                if periodic:
                    if n < 5:
                        errs.append(0.0)
                        continue
                    offs = [o for o in range(-min(w, (n - 1) // 2), min(w, (n - 1) // 2) + 1) if o != 0]
                    idx = [(k + o) % n for o in offs]
                    s = np.array([pc.s[i] + self.length * ((k + o) // n) for i, o in zip(idx, offs)])
                    pts = pc.p[idx]
                elif 0 < k < n - 1 and n >= 4:
                    keep = [i for i in range(max(0, k - w), min(n, k + w + 1)) if i != k]
                    s, pts = pc.s[keep], pc.p[keep]
                else:
                    errs.append(0.0)
                    continue
                other = _Piece(s, pts, periodic=False)
                errs.append(float(np.linalg.norm(other.eval(float(pc.s[k]), 0) - pc.p[k])))
        return CurveSampling(np.asarray(ss), np.asarray(errs), tol)

    def sample(self, n: int = 200) -> np.ndarray:
        """``(n, 2)`` points evenly spaced in ``s`` (closed curves do not repeat the first).

        Parameters
        ----------
        n : int, optional
            Number of points (default 200).

        Returns
        -------
        numpy.ndarray
            Points, shape ``(n, 2)``.
        """
        s = np.linspace(0.0, self.length, int(n), endpoint=not self.closed)
        return self(s)


def line_field(a: Sequence[float], b: Sequence[float]) -> Callable[[np.ndarray], tuple[float, np.ndarray]]:
    """``p -> (phi, gradient)`` of the infinite line through ``a`` and ``b`` (normal ``(t_y, -t_x)``)."""
    pa = np.asarray(a, float)[:2]
    t = np.asarray(b, float)[:2] - pa
    t = t / np.linalg.norm(t)
    n = np.array([t[1], -t[0]])

    def _f(p: np.ndarray) -> tuple[float, np.ndarray]:
        return float((np.asarray(p, float)[:2] - pa) @ n), n

    return _f


__all__ = ["COLLINEAR_TOL", "CurveDistance", "CurveSampling", "SmoothCurve", "distance_hessian", "line_field"]
