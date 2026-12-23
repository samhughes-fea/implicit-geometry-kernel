"""Conservative bounding boxes: the box type, its algebra, and ``expr_bbox``.

Each CSG shape answers ``bbox()`` itself with these functions
(:mod:`.primitives`, :mod:`.csg`); this module names no shape, so it sits below them.
"""

from __future__ import annotations

import math
from typing import Any, Optional, Tuple

BBox = Tuple[float, float, float, float]
"""``(x_min, x_max, y_min, y_max)``."""


def box_union(a: Optional[BBox], b: Optional[BBox]) -> Optional[BBox]:
    """The box of a union: the hull of the two; ``None`` (unbounded) if either is."""
    if a is None or b is None:
        return None
    return (min(a[0], b[0]), max(a[1], b[1]), min(a[2], b[2]), max(a[3], b[3]))


def box_intersect(a: Optional[BBox], b: Optional[BBox]) -> Optional[BBox]:
    """The box of an intersection: the overlap, or the bounded one when the other is ``None``."""
    # Region(A ∩ B) ⊆ Region(A) and ⊆ Region(B), so the box intersection is a
    # valid (and tighter) bound. If only one child is bounded, it still bounds
    # the result.
    if a is None:
        return b
    if b is None:
        return a
    lo_x, hi_x = max(a[0], b[0]), min(a[1], b[1])
    lo_y, hi_y = max(a[2], b[2]), min(a[3], b[3])
    # Disjoint boxes: the intersection is empty, but its field max(phi_A, phi_B) is
    # only a bound outside (R4.12), so an Offset of it by delta has the non-empty
    # region A_delta ∩ B_delta. Keep each axis as the gap [min(l, u), max(l, u)]
    # rather than collapsing it to a point: grown by delta it still covers
    # (box_A ⊕ delta) ∩ (box_B ⊕ delta) (SD-002).
    return (min(lo_x, hi_x), max(lo_x, hi_x), min(lo_y, hi_y), max(lo_y, hi_y))


def box_expand(box: Optional[BBox], margin: float) -> Optional[BBox]:
    """``box`` grown by ``margin`` on every side; ``None`` stays ``None``."""
    if box is None:
        return None
    m = float(margin)
    return (box[0] - m, box[1] + m, box[2] - m, box[3] + m)


def box_rotate(box: Optional[BBox], angle: float, cx: float, cy: float) -> Optional[BBox]:
    """The box of ``box`` turned by ``angle`` (radians) about ``(cx, cy)``; ``None`` stays ``None``."""
    if box is None:
        return None
    cos_a = math.cos(float(angle))
    sin_a = math.sin(float(angle))
    cxf, cyf = float(cx), float(cy)
    xs: list[float] = []
    ys: list[float] = []
    for px in (box[0], box[1]):
        for py in (box[2], box[3]):
            xr, yr = px - cxf, py - cyf
            xs.append(cxf + cos_a * xr - sin_a * yr)
            ys.append(cyf + sin_a * xr + cos_a * yr)
    return (min(xs), max(xs), min(ys), max(ys))


def expr_bbox(expr: Any) -> Optional[BBox]:
    """Conservative axis-aligned bbox ``(x_min, x_max, y_min, y_max)`` of the
    region ``expr <= 0`` (the component support), or ``None`` if the region is
    unbounded (``HalfPlane``) or opaque (``CallableField``).

    The box is a guaranteed superset of the true region, so it is safe for
    support-based cell culling: a cell is never dropped if it could contain part
    of the component, and only strictly-exterior cells are culled. Derived
    analytically from the IR graph (each shape's own ``bbox()``), with no SDF evaluations.
    """
    return expr.bbox()


__all__ = ["BBox", "box_expand", "box_intersect", "box_rotate", "box_union", "expr_bbox"]
