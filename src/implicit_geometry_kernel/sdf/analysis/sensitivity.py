"""Normal velocity of a moving implicit boundary (shape sensitivity from the field alone).

A region ``{phi(x; p) < 0}`` moves with its parameter ``p``. At a boundary
point its outward normal velocity is

``V_n = -(d phi / d p) / |grad phi|``,

so the derivative of any area integral follows from the Hadamard formula
``d/dp int_Omega f dA = oint f V_n ds`` without remeshing or moving a polygon
(see :func:`implicit_geometry_kernel.integration.boundary.green.moment_sensitivity`).
For an exact signed distance ``|grad phi| = 1``.

Works on anything that evaluates a field: an :class:`~implicit_geometry_kernel.sdf.SDFNode`
(evaluated in the plane ``z = 0`` unless given) or a callable ``f(x, y)``.
Imports nothing from ``section`` or ``blade`` (decision 0002).
"""

from __future__ import annotations

from typing import Any, Callable

import numpy as np


def _phi(field: Any, xy: np.ndarray, z: float) -> np.ndarray:
    if hasattr(field, "evaluate"):
        pts = np.column_stack([xy[:, 0], xy[:, 1], np.full(len(xy), z)])
        return np.asarray(field.evaluate(pts).phi, float)
    return np.asarray(field(xy[:, 0], xy[:, 1]), float).reshape(-1)


def shape_velocity(field_at: Callable[[float], Any], p: float, points, *, dp: float = 1e-6,
                   eps: float = 1e-7, z: float = 0.0) -> np.ndarray:
    """Outward normal velocity of the boundary of ``field_at(p)`` at ``points`` (``(n, 2)``).

    ``field_at`` maps the parameter to a field (negative inside). ``dp`` is the
    central-difference step in the parameter (the field family is known only
    through ``field_at``). The field gradient is analytic for an
    :class:`~implicit_geometry_kernel.sdf.SDFNode` (decision 0048); a plain callable
    ``f(x, y)`` carries no gradient, so for one it is a central difference of step
    ``eps`` (metres). Units: metres per unit of ``p``.

    Raises
    ------
    ValueError
        If the field gradient vanishes or is undefined at a point (no normal there).
    """
    xy = np.asarray(points, float)[:, :2]
    plus, minus, here = field_at(p + dp), field_at(p - dp), field_at(p)
    dphi = (_phi(plus, xy, z) - _phi(minus, xy, z)) / (2.0 * dp)
    if hasattr(here, "evaluate"):
        from implicit_geometry_kernel.sdf.analysis.gradient import field_gradient

        g = field_gradient(here, np.column_stack([xy, np.full(len(xy), z)]))[1]
        norm = np.hypot(g[:, 0], g[:, 1])
    else:
        ex, ey = np.array([eps, 0.0]), np.array([0.0, eps])
        gx = (_phi(here, xy + ex, z) - _phi(here, xy - ex, z)) / (2.0 * eps)
        gy = (_phi(here, xy + ey, z) - _phi(here, xy - ey, z)) / (2.0 * eps)
        norm = np.hypot(gx, gy)
    if not np.all(np.isfinite(norm) & (norm > 0.0)):
        raise ValueError("the field gradient vanishes or is undefined at a boundary point: no normal velocity there")
    return -dphi / norm


__all__ = ["shape_velocity"]
