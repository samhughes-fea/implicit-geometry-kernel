"""Area and moments of a polygon: the one place the kernel evaluates the shoelace sums.

For a ring of vertices ``p_i = (x_i, y_i)`` with ``c_i = x_i y_{i+1} - x_{i+1} y_i``,
Green's theorem gives the integrals over the region it bounds (R7.1)–(R7.5)::

    area      (1/2)  sum c_i
    int x     (1/6)  sum (x_i + x_{i+1}) c_i
    int y     (1/6)  sum (y_i + y_{i+1}) c_i
    int x^2   (1/12) sum (x_i^2 + x_i x_{i+1} + x_{i+1}^2) c_i
    int y^2   (1/12) sum (y_i^2 + y_i y_{i+1} + y_{i+1}^2) c_i
    int x y   (1/24) sum (x_i y_{i+1} + 2 x_i y_i + 2 x_{i+1} y_{i+1} + x_{i+1} y_i) c_i

exactly for a polygon, with the sign of its orientation: an anticlockwise ring adds
and a clockwise ring (a hole) takes away. The orientation of a ring alone is
``geos.signed_area``, the same first sum; a region bounded by curves is
``integration.boundary.green.raw_moments``. The module is NumPy only and sits in ``geos``, the
lowest geometric layer, so the section, blade and mesh layers all share it;
``integration`` exports it as its own public name. The quadtree does not call it:
area integration keeps its own cut-leaf sums, so that the two methods stay
independent and each can check the other.
"""

from __future__ import annotations

from typing import Any

import numpy as np

#: The kernel's two ways to integrate over a region. ``"boundary"`` goes round the
#: region's outline (Green's theorem: the shoelace sums, the smooth-curve integrals, the
#: strip integrals); ``"area"`` sums over cells that fill it (the quadtree, the grid).
#: They share no code, so each can check the other.
INTEGRATION_METHODS = ("boundary", "area")

#: Order of the six sums of :func:`boundary_polygon_sums`.
BOUNDARY_POLYGON_SUMS = ("area", "x", "y", "xx", "yy", "xy")


def boundary_polygon_sums(xy: Any) -> np.ndarray:
    """Area and raw first and second moments of polygons, about the origin.

    Parameters
    ----------
    xy:
        Ring vertices, ``(n, 2)`` or a batch ``(..., n, 2)`` of rings with one vertex
        count, in metres. The ring closes from its last vertex to its first; a
        repeated first vertex at the end adds nothing.

    Returns
    -------
    ndarray
        ``(6,)`` or ``(..., 6)``: ``int 1``, ``int x``, ``int y``, ``int x^2``,
        ``int y^2`` and ``int x y`` over each ring's region (the order of
        ``BOUNDARY_POLYGON_SUMS``), positive for an anticlockwise ring. A ring of fewer than
        three vertices gives zeros.
    """
    v = np.asarray(xy, float)
    if v.shape[-1] != 2:
        raise ValueError(f"ring vertices are (..., n, 2): got shape {v.shape}")
    if v.shape[-2] < 3:
        return np.zeros(v.shape[:-2] + (6,))
    x, y = v[..., 0], v[..., 1]
    xn, yn = np.roll(x, -1, axis=-1), np.roll(y, -1, axis=-1)
    cross = x * yn - xn * y
    return np.stack([
        0.5 * cross.sum(axis=-1),
        ((x + xn) * cross).sum(axis=-1) / 6.0,
        ((y + yn) * cross).sum(axis=-1) / 6.0,
        ((x * x + x * xn + xn * xn) * cross).sum(axis=-1) / 12.0,
        ((y * y + y * yn + yn * yn) * cross).sum(axis=-1) / 12.0,
        ((x * yn + 2.0 * x * y + 2.0 * xn * yn + xn * y) * cross).sum(axis=-1) / 24.0,
    ], axis=-1)


def boundary_polygon_centroid(xy: Any) -> np.ndarray:
    """Centroid of one polygon's region.

    Parameters
    ----------
    xy:
        Ring vertices ``(n, 2)`` in metres, either orientation.

    Returns
    -------
    ndarray
        ``(2,)`` in metres; the mean of the vertices where the ring encloses no area.
    """
    v = np.asarray(xy, float)
    s = boundary_polygon_sums(v)
    if s[0] == 0.0:
        return np.asarray(v.mean(axis=0), float)
    return np.asarray(s[1:3] / s[0], float)


__all__ = ["INTEGRATION_METHODS", "BOUNDARY_POLYGON_SUMS", "boundary_polygon_centroid", "boundary_polygon_sums"]
