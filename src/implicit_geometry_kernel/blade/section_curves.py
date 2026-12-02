"""Smooth curves through a section's mid-lines (decision 0017, R9.18).

The blade-side home of the smooth section curves, so the mesh layer reaches
``sdf`` through ``blade`` only (layers import down).
"""

from __future__ import annotations

import numpy as np

from implicit_geometry_kernel.sdf.shapes.smooth_curve import CurveSampling, SmoothCurve
from implicit_geometry_kernel.sdf.solve import intersect_fields


def ring_curve(points: np.ndarray) -> SmoothCurve:
    """The skin loop at one station as a closed smooth curve; ``s / length`` is the ring's ``u``."""
    return SmoothCurve(np.asarray(points, float)[:, :2], closed=True)


def member_curve(points: np.ndarray) -> SmoothCurve:
    """A web or stringer mid-line as an open smooth curve, continued along its end tangents."""
    return SmoothCurve(np.asarray(points, float)[:, :2], closed=False, extend=True)


def foot_on_both(ring: SmoothCurve, member: SmoothCurve, start) -> np.ndarray:
    """The point on both ``ring`` and ``member`` nearest ``start`` (Newton on the two distance fields)."""
    p, _res = intersect_fields(ring.field(), member.field(), np.asarray(start, float)[:2])
    return p


__all__ = ["CurveSampling", "SmoothCurve", "foot_on_both", "member_curve", "ring_curve"]
