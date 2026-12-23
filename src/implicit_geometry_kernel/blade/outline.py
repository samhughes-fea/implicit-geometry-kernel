"""Points on the chord and the area inside the outer mould line, in the blade frame B.

Geometry of the placed section at one span position ``z``, cut at constant ``z``
like ``BladeGeometry.oml_polyline``:
the same interpolation of chord, twist, pitch axis, offset and airfoil, and the
same placement. Consumers need these to put loads and masses where the section
is: a fluid's added mass acts at the mid-chord, an aerodynamic or hydrodynamic
load at the quarter chord, a buoyancy at the centroid of the area the outer
mould line encloses. No density, load or mass is computed here.

Every vector is returned in B (decision 0025): ``X`` flapwise towards the
suction side, ``Y`` edgewise towards the trailing edge, ``Z`` root to tip.
:func:`~implicit_geometry_kernel.frames.transforms.swapped.transform_vectors_B_to_swapped`
gives the swapped order of ``SectionCut`` and ``oml_polyline``.

Public API
----------
OmlArea, chord_point, oml_area.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from implicit_geometry_kernel.blade.cut import _twist_offset
from implicit_geometry_kernel.frames import transform_vectors_swapped_to_B

__all__ = ["OmlArea", "chord_point", "oml_area"]


@dataclass(frozen=True)
class OmlArea:
    """The area the outer mould line encloses at one ``z`` and its centroid in B.

    ``area`` is in square metres. ``centroid`` is ``(X, Y)`` in B, metres, in the
    plane of constant ``z``, from the blade frame's origin (the pitch axis before
    any offset). Walls, webs and cavities are not subtracted: this is the
    displaced area of the closed section.
    """

    z: float
    area: float
    centroid: tuple[float, float]


def chord_point(geo, z: float | npt.ArrayLike, fraction: float = 0.5) -> npt.NDArray[np.float64]:
    """The point at ``fraction`` of the chord, placed at span ``z``, in B.

    ``fraction`` 0 is the leading edge, 1 the trailing edge and 0.5 the mid-chord.
    The chord line runs from the leading edge to the trailing edge of the section
    as placed (pitch axis, twist and offset), the line ``y = 0`` of the
    normalised airfoil.

    Parameters
    ----------
    geo : BladeGeometry
        The blade.
    z : float or array_like
        Span position(s), inside the stations.
    fraction : float, optional
        Chord fraction from the leading edge. Default 0.5.

    Returns
    -------
    numpy.ndarray
        ``(3,)`` for a scalar ``z``, else ``(n, 3)``: ``(X, Y, Z)`` in B.
    """
    zs = np.atleast_1d(np.asarray(z, dtype=np.float64))
    f = float(fraction)
    out = np.empty((zs.size, 3))
    for k, zi in enumerate(zs):
        chord, twist, pitch, offset, _ = geo.interpolate(float(zi))
        local = np.array([[(f - float(pitch)) * float(chord), 0.0]])
        xy = _twist_offset(local, geo._placement_twist(float(twist)), offset)[0]
        out[k] = transform_vectors_swapped_to_B([xy[0], xy[1], float(zi)])
    return out[0] if np.ndim(z) == 0 else out


def oml_area(geo, z: float) -> OmlArea:
    """The area inside the outer mould line at ``z`` and its centroid in B.

    The closed polyline of ``geo.oml_polyline(z)`` (the airfoil's own sampling)
    is integrated exactly as a polygon (shoelace formula); the error is the
    polyline's chordal error from the smooth outline.

    Parameters
    ----------
    geo : BladeGeometry
        The blade.
    z : float
        Span position, inside the stations.

    Returns
    -------
    OmlArea
    """
    poly = np.asarray(geo.oml_polyline(float(z)), dtype=np.float64)[:, :2]
    if not np.allclose(poly[0], poly[-1]):
        poly = np.vstack([poly, poly[0]])
    x0, y0 = poly[:-1, 0], poly[:-1, 1]
    x1, y1 = poly[1:, 0], poly[1:, 1]
    cross = x0 * y1 - x1 * y0
    signed = 0.5 * float(cross.sum())
    if signed == 0.0:
        raise ValueError(f"the outer mould line at z = {z} encloses no area")
    cx = float(((x0 + x1) * cross).sum()) / (6.0 * signed)
    cy = float(((y0 + y1) * cross).sum()) / (6.0 * signed)
    X, Y, _ = transform_vectors_swapped_to_B([cx, cy, float(z)])
    return OmlArea(z=float(z), area=abs(signed), centroid=(float(X), float(Y)))
