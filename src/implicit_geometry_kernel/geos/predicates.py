"""Robust geometric predicates: the sign of every combinatorial decision is exact.

Decision 0048 (exact decisions, accurate constructions): orientation, crossing and
side-of-line tests decide topology, so their sign must be right for every input of
doubles, not only away from degeneracy. :func:`orientation` evaluates the 2x2
determinant in floating point and accepts the sign when it clears Shewchuk's
forward error bound (``ccwerrboundA``); only the rare near-degenerate call is
recomputed exactly in rational arithmetic (:class:`fractions.Fraction`), which is
exact by construction for any finite double.

References: J. R. Shewchuk, "Adaptive precision floating-point arithmetic and fast
robust geometric predicates", Discrete Comput. Geom. 18 (1997) 305-363.
"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Any

import numpy as np
from numba import njit

_EPS = 2.0**-53
#: Shewchuk's bound: the floating determinant has the right sign when its magnitude
#: is at least this times the sum of the magnitudes of its two products.
CCW_ERRBOUND_A = (3.0 + 16.0 * _EPS) * _EPS
#: Products smaller than this are decided exactly (no underflow in the filter).
_TINY = 2.0**-900


def _exact(ax: float, ay: float, bx: float, by: float, cx: float, cy: float) -> int:
    fax, fay, fcx, fcy = Fraction(ax), Fraction(ay), Fraction(cx), Fraction(cy)
    det = (fax - fcx) * (Fraction(by) - fcy) - (fay - fcy) * (Fraction(bx) - fcx)
    return (det > 0) - (det < 0)


def orientation(a: Any, b: Any, c: Any) -> int:
    """Exact sign of the turn ``a -> b -> c`` in the plane.

    Parameters
    ----------
    a, b, c:
        Points, each indexable as ``(x, y)`` (only the first two entries are read).

    Returns
    -------
    int
        ``+1`` when ``c`` lies to the left of the directed line ``a -> b`` (the
        triangle ``abc`` is counter-clockwise), ``-1`` when it lies to the right and
        ``0`` when the three points are exactly collinear. The sign is exact for
        every input of finite doubles.

    Raises
    ------
    ValueError
        If a coordinate is not finite.
    """
    ax, ay = float(a[0]), float(a[1])
    bx, by = float(b[0]), float(b[1])
    cx, cy = float(c[0]), float(c[1])
    if not math.isfinite(ax + ay + bx + by + cx + cy):
        if not all(math.isfinite(v) for v in (ax, ay, bx, by, cx, cy)):
            raise ValueError("orientation of a point with a non-finite coordinate")
        return _exact(ax, ay, bx, by, cx, cy)
    acx, bcy, acy, bcx = ax - cx, by - cy, ay - cy, bx - cx
    detleft = acx * bcy
    detright = acy * bcx
    # A difference of doubles is zero only when they are equal and otherwise has the
    # right sign, so a zero factor decides its product exactly. A product in or near
    # the subnormal range may have lost its value; the filter assumes it did not.
    zero_left, zero_right = acx == 0.0 or bcy == 0.0, acy == 0.0 or bcx == 0.0
    if zero_left or zero_right:
        if zero_left and zero_right:
            return 0
        other = -detright if zero_left else detleft
        if abs(other) >= _TINY:
            return (other > 0.0) - (other < 0.0)
        return _exact(ax, ay, bx, by, cx, cy)
    if abs(detleft) < _TINY or abs(detright) < _TINY:
        return _exact(ax, ay, bx, by, cx, cy)
    det = detleft - detright
    if detleft > 0.0:
        if detright <= 0.0:
            return (det > 0.0) - (det < 0.0)
        detsum = detleft + detright
    else:
        if detright >= 0.0:
            return (det > 0.0) - (det < 0.0)
        detsum = -detleft - detright
    if not math.isfinite(detsum):
        return _exact(ax, ay, bx, by, cx, cy)
    if abs(det) >= CCW_ERRBOUND_A * detsum:
        return (det > 0.0) - (det < 0.0)
    return _exact(ax, ay, bx, by, cx, cy)


def segments_cross(a0: Any, a1: Any, b0: Any, b1: Any) -> bool:
    """Whether the open segments ``a0a1`` and ``b0b1`` cross at one interior point.

    Exact: decided from four :func:`orientation` signs. Touching at an end point,
    or overlapping on one line, is not a crossing.
    """
    o1, o2 = orientation(a0, a1, b0), orientation(a0, a1, b1)
    o3, o4 = orientation(b0, b1, a0), orientation(b0, b1, a1)
    return o1 * o2 < 0 and o3 * o4 < 0




# --- compiled predicates for numba loops (plan RB2) ---------------------------------
#
# The same filter-then-exact scheme inside ``@njit`` code, where rational arithmetic
# is not available. The exact stage uses Shewchuk's floating-point expansions: a
# number is a sum of non-overlapping doubles, and sums and products of expansions are
# exact. The sign of an expansion is the sign of its largest (last) component. Exact
# for inputs whose products neither overflow nor underflow (coordinate differences
# between about 1e-70 and 1e70, far outside geometry in metres).

_SPLITTER = 134217729.0  # 2**27 + 1
#: Shewchuk's bound for the in-circle determinant (``iccerrboundA``).
ICC_ERRBOUND_A = (10.0 + 96.0 * _EPS) * _EPS


def orientations(a: Any, b: Any, c: Any) -> np.ndarray:
    """Exact signs of the turns ``a -> b -> c`` for arrays of points.

    The floating determinant decides wherever it is larger than its own round-off
    bound; the rest go to :func:`orientation`, so every sign is exact.

    Parameters
    ----------
    a, b, c:
        Points ``(..., 2)`` in any shapes that broadcast against each other.

    Returns
    -------
    ndarray of int
        ``+1``, ``-1`` or ``0`` per turn, as :func:`orientation` gives them.
    """
    a, b, c = np.broadcast_arrays(np.asarray(a, float)[..., :2], np.asarray(b, float)[..., :2],
                                  np.asarray(c, float)[..., :2])
    detleft = (a[..., 0] - c[..., 0]) * (b[..., 1] - c[..., 1])
    detright = (a[..., 1] - c[..., 1]) * (b[..., 0] - c[..., 0])
    det = detleft - detright
    sign = np.sign(det).astype(int)
    # the bound of the adaptive predicate's first stage, with a margin for underflow
    unsure = ~(np.abs(det) > 2.0 * CCW_ERRBOUND_A * (np.abs(detleft) + np.abs(detright)) + _TINY)
    for i in zip(*np.nonzero(unsure)):
        sign[i] = orientation(a[i], b[i], c[i])
    return sign


def points_in_edges(points: Any, start: Any, end: Any) -> np.ndarray:
    """Whether each point is inside the closed curves made of the edges ``start -> end``.

    Even-odd rule on a ray towards ``+x``: an edge counts when it straddles the point's
    ``y`` and the point is on its left looking up the edge. Which edges straddle is a
    comparison of doubles and the side is an exact orientation sign (decision 0048), so
    the answer is exact for the given coordinates. A point exactly on an edge is
    decided as the rule falls; a caller that needs the boundary uses a distance.

    Parameters
    ----------
    points:
        Query points ``(n, 2)``.
    start, end:
        The edges' end points, ``(m, 2)`` each, in any order and direction.

    Returns
    -------
    ndarray of bool
        ``(n,)``.
    """
    q = np.asarray(points, float).reshape(-1, 2)
    a = np.asarray(start, float).reshape(-1, 2)
    b = np.asarray(end, float).reshape(-1, 2)
    if not len(q) or not len(a):
        return np.zeros(len(q), bool)
    straddle = (a[None, :, 1] > q[:, None, 1]) != (b[None, :, 1] > q[:, None, 1])
    i, j = np.nonzero(straddle)
    up = (a[j, 1] < b[j, 1])[:, None]
    left = orientations(np.where(up, a[j], b[j]), np.where(up, b[j], a[j]), q[i]) > 0
    return (np.bincount(i[left], minlength=len(q)) % 2) == 1


def points_in_ring(ring: Any, points: Any) -> np.ndarray:
    """Whether each point is inside a ring (even-odd, exact; see :func:`points_in_edges`).

    Parameters
    ----------
    ring:
        Ring vertices ``(m, 2)``; the ring closes from its last vertex to its first,
        and a repeated first vertex at the end adds nothing.
    points:
        Query points ``(n, 2)``.

    Returns
    -------
    ndarray of bool
        ``(n,)``; all ``False`` for a ring of fewer than three vertices.
    """
    r = np.asarray(ring, float)[:, :2]
    if len(r) < 3:
        return np.zeros(len(np.asarray(points, float).reshape(-1, 2)), bool)
    return points_in_edges(points, r, np.roll(r, -1, axis=0))


def point_in_ring(ring: Any, point: Any) -> bool:
    """Whether one point is inside a ring (:func:`points_in_ring`).

    Parameters
    ----------
    ring:
        Ring vertices ``(m, 2)``.
    point:
        The point, indexable as ``(x, y)``.

    Returns
    -------
    bool
        ``True`` inside.
    """
    return bool(points_in_ring(ring, np.asarray(point, float)[:2].reshape(1, 2))[0])


@njit(cache=True)
def _two_sum(a: float, b: float) -> tuple[float, float]:
    x = a + b
    bv = x - a
    av = x - bv
    return x, (a - av) + (b - bv)


@njit(cache=True)
def _two_diff(a: float, b: float) -> tuple[float, float]:
    x = a - b
    bv = a - x
    av = x + bv
    return x, (a - av) + (bv - b)


@njit(cache=True)
def _split(a: float) -> tuple[float, float]:
    c = _SPLITTER * a
    abig = c - a
    ahi = c - abig
    return ahi, a - ahi


@njit(cache=True)
def _two_product(a: float, b: float) -> tuple[float, float]:
    x = a * b
    ahi, alo = _split(a)
    bhi, blo = _split(b)
    err1 = x - ahi * bhi
    err2 = err1 - alo * bhi
    err3 = err2 - ahi * blo
    return x, alo * blo - err3


@njit(cache=True)
def _grow(e: np.ndarray, b: float) -> np.ndarray:
    """Exact ``e + b``, zero components removed (Shewchuk's GROW-EXPANSION)."""
    out = np.empty(e.size + 1)
    k = 0
    q = b
    for i in range(e.size):
        q, h = _two_sum(q, e[i])
        if h != 0.0:
            out[k] = h
            k += 1
    if q != 0.0 or k == 0:
        out[k] = q
        k += 1
    return out[:k]


@njit(cache=True)
def _add(e: np.ndarray, f: np.ndarray) -> np.ndarray:
    out = e
    for i in range(f.size):
        out = _grow(out, f[i])
    return out


@njit(cache=True)
def _scale(e: np.ndarray, b: float) -> np.ndarray:
    """Exact ``e * b`` as an expansion."""
    out = np.zeros(1)
    for i in range(e.size):
        hi, lo = _two_product(e[i], b)
        out = _grow(_grow(out, lo), hi)
    return out


@njit(cache=True)
def _mul(e: np.ndarray, f: np.ndarray) -> np.ndarray:
    out = np.zeros(1)
    for i in range(f.size):
        out = _add(out, _scale(e, f[i]))
    return out


@njit(cache=True)
def _neg(e: np.ndarray) -> np.ndarray:
    return -e


@njit(cache=True)
def _sign(e: np.ndarray) -> int:
    for i in range(e.size - 1, -1, -1):
        if e[i] > 0.0:
            return 1
        if e[i] < 0.0:
            return -1
    return 0


@njit(cache=True)
def _diff(a: float, b: float) -> np.ndarray:
    x, y = _two_diff(a, b)
    out = np.empty(2)
    out[0], out[1] = y, x
    return out


@njit(cache=True)
def _orient2d_exact(ax: float, ay: float, bx: float, by: float, cx: float, cy: float) -> int:
    left = _mul(_diff(ax, cx), _diff(by, cy))
    right = _mul(_diff(ay, cy), _diff(bx, cx))
    return _sign(_add(left, _neg(right)))


@njit(cache=True)
def orient2d(ax: float, ay: float, bx: float, by: float, cx: float, cy: float) -> int:
    """Compiled :func:`orientation`: exact sign of the turn ``a -> b -> c``."""
    acx, bcy, acy, bcx = ax - cx, by - cy, ay - cy, bx - cx
    detleft = acx * bcy
    detright = acy * bcx
    zero_left, zero_right = acx == 0.0 or bcy == 0.0, acy == 0.0 or bcx == 0.0
    if zero_left or zero_right:
        if zero_left and zero_right:
            return 0
        other = -detright if zero_left else detleft
        if abs(other) >= _TINY:
            return (other > 0.0) - (other < 0.0)
        return _orient2d_exact(ax, ay, bx, by, cx, cy)
    det = detleft - detright
    if detleft > 0.0:
        if detright <= 0.0:
            return (det > 0.0) - (det < 0.0)
        detsum = detleft + detright
    elif detleft < 0.0:
        if detright >= 0.0:
            return (det > 0.0) - (det < 0.0)
        detsum = -detleft - detright
    else:
        return _orient2d_exact(ax, ay, bx, by, cx, cy)
    if abs(det) >= CCW_ERRBOUND_A * detsum and abs(detleft) > _TINY and abs(detright) > _TINY:
        return (det > 0.0) - (det < 0.0)
    return _orient2d_exact(ax, ay, bx, by, cx, cy)


@njit(cache=True)
def _incircle_exact(ax, ay, bx, by, cx, cy, px, py) -> int:
    adx, ady = _diff(ax, px), _diff(ay, py)
    bdx, bdy = _diff(bx, px), _diff(by, py)
    cdx, cdy = _diff(cx, px), _diff(cy, py)
    alift = _add(_mul(adx, adx), _mul(ady, ady))
    blift = _add(_mul(bdx, bdx), _mul(bdy, bdy))
    clift = _add(_mul(cdx, cdx), _mul(cdy, cdy))
    bc = _add(_mul(bdx, cdy), _neg(_mul(cdx, bdy)))
    ca = _add(_mul(cdx, ady), _neg(_mul(adx, cdy)))
    ab = _add(_mul(adx, bdy), _neg(_mul(bdx, ady)))
    return _sign(_add(_add(_mul(alift, bc), _mul(blift, ca)), _mul(clift, ab)))


@njit(cache=True)
def incircle(ax: float, ay: float, bx: float, by: float, cx: float, cy: float,
             px: float, py: float) -> int:
    """Exact sign of the in-circle determinant of ``a, b, c`` and ``p``.

    ``+1`` when ``p`` lies inside the circle through ``a, b, c`` taken
    counter-clockwise (outside when they are clockwise), ``-1`` on the other side and
    ``0`` when the four points are exactly cocircular.
    """
    adx, ady = ax - px, ay - py
    bdx, bdy = bx - px, by - py
    cdx, cdy = cx - px, cy - py
    bdxcdy, cdxbdy = bdx * cdy, cdx * bdy
    cdxady, adxcdy = cdx * ady, adx * cdy
    adxbdy, bdxady = adx * bdy, bdx * ady
    alift = adx * adx + ady * ady
    blift = bdx * bdx + bdy * bdy
    clift = cdx * cdx + cdy * cdy
    det = alift * (bdxcdy - cdxbdy) + blift * (cdxady - adxcdy) + clift * (adxbdy - bdxady)
    permanent = ((abs(bdxcdy) + abs(cdxbdy)) * alift + (abs(cdxady) + abs(adxcdy)) * blift
                 + (abs(adxbdy) + abs(bdxady)) * clift)
    if abs(det) > ICC_ERRBOUND_A * permanent and permanent > _TINY and permanent < 1e300:
        return (det > 0.0) - (det < 0.0)
    return _incircle_exact(ax, ay, bx, by, cx, cy, px, py)


__all__ = ["CCW_ERRBOUND_A", "ICC_ERRBOUND_A", "incircle", "orient2d", "orientation", "orientations",
           "point_in_ring", "points_in_edges", "points_in_ring", "segments_cross"]
