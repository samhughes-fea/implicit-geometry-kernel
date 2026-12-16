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


__all__ = ["CCW_ERRBOUND_A", "orientation", "segments_cross"]
