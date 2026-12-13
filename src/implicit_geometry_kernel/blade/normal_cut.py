"""Sections cut normal to the curved reference axis (decision 0024, R8.28).

``BladeGeometry.section_at(z)`` cuts in the plane of constant ``z``, the plane a
blade is authored in. :func:`section_normal_at` cuts the same loft in the plane
through the axis point ``r(z)`` normal to the axis tangent: it re-slices the
outer mould line in that plane, turns the outline back into chord, twist, pitch
axis and aerofoil surfaces, and runs the unchanged section builder on them. Wall
thicknesses, layout, web and cap positions are those of ``z`` (chord fractions
and metres as authored), laid in the cut plane.

The result is a :class:`NormalSectionCut`. Its ``cut`` is an ordinary
``SectionCut`` whose ``x, y`` are coordinates in the plane, along the
rotation-minimising basis ``u1, u2`` of :class:`~implicit_geometry_kernel.blade.reference_axis.ReferenceAxis`,
measured from the axis point; its offset is zero and its twist is the outline's
chord angle in that basis. So any consumer of ``SectionCut`` reads it as it reads
a ``z`` cut. :meth:`NormalSectionCut.to_blade` places plane points in the blade
frame.

On a straight axis the normal cut is the ``z`` cut. A cut is refused (``ValueError``)
when the axis is not C1 (a linear offset law kinks at its knots, so cut planes
either side of a knot would cross inside the section) or when the plane leaves
the blade or meets a ruling of the outer mould line more than once.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from implicit_geometry_kernel._deprecation import deprecated
from implicit_geometry_kernel.blade.reference_axis import ReferenceAxis, reference_axis

if TYPE_CHECKING:
    from implicit_geometry_kernel.blade.cut import SectionCut


@dataclass(frozen=True)
class NormalSectionCut:
    """A section cut normal to the reference axis.

    Attributes
    ----------
    cut:
        The section in plane coordinates (``x, y`` along ``frame[0]``, ``frame[1]``
        from ``origin``); ``cut.z`` is the span position of the axis point.
    z:
        Span position of the axis point.
    s:
        Arc length of the axis from the root to the axis point.
    origin:
        The axis point ``r(z)`` in the blade frame, ``(3,)``.
    frame:
        Rows ``u1``, ``u2``, ``t``: the untwisted rotation-minimising basis of the
        plane and the axis tangent (the plane normal), ``(3, 3)``.
    slope_deg:
        Angle between the tangent and ``+z``.
    z_range:
        Smallest and largest ``z`` the cut plane meets on the outer mould line.
    """

    cut: "SectionCut"
    z: float
    s: float
    origin: np.ndarray
    frame: np.ndarray
    slope_deg: float
    z_range: tuple[float, float]

    def to_blade(self, xy) -> np.ndarray:
        """Blade-frame points of plane coordinates ``(n, 2)`` (or the ``x, y`` columns of ``(n, 3)``)."""
        p = np.asarray(xy, float)
        p = p.reshape(-1, p.shape[-1])[:, :2]
        return self.origin[None, :] + p[:, :1] * self.frame[0][None, :] + p[:, 1:2] * self.frame[1][None, :]


def _rulings(geo, zs) -> np.ndarray:
    """Placed rulings at each ``z``, ``(n, 2p + 2, 3)``.

    Columns are the upper surface at each chordwise sample, the lower surface at
    each sample, then the leading and trailing ends of the chord line: every
    point ``section_at`` places, with the chord line that fixes its frame.
    """
    zs = np.asarray(zs, float).reshape(-1)
    chord, twist, pitch, offset, x, upper, lower = geo.interpolate_many(zs)
    n = len(zs)
    upper = np.asarray(upper, float).reshape(n, -1)
    lower = np.asarray(lower, float).reshape(n, -1)
    xs = np.broadcast_to(np.asarray(x, float).reshape(1, -1), upper.shape)
    ends = np.broadcast_to(np.array([[0.0, 1.0]]), (n, 2))
    nx = np.concatenate([xs, xs, ends], axis=1)
    ny = np.concatenate([upper, lower, np.zeros((n, 2))], axis=1)
    chord = np.asarray(chord, float).reshape(-1, 1)
    lx = (nx - np.asarray(pitch, float).reshape(-1, 1)) * chord
    ly = ny * chord
    t = np.radians(np.array([geo._placement_twist(float(v)) for v in np.asarray(twist).reshape(-1)]))[:, None]
    c, s = np.cos(t), np.sin(t)
    off = np.asarray(offset, float).reshape(n, 2)
    px = c * lx + s * ly + off[:, 0:1]
    py = -s * lx + c * ly + off[:, 1:2]
    return np.stack([px, py, np.broadcast_to(zs[:, None], px.shape)], axis=-1)


def _ruling_columns(geo, zc: np.ndarray) -> np.ndarray:
    """Point of ruling ``j`` at ``zc[j]``, ``(m, 3)``."""
    rings = _rulings(geo, zc)
    j = np.arange(len(zc))
    return rings[j, j]


def _reslice(geo, axis: ReferenceAxis, z0: float, origin, normal, reach: float):
    """Points where each ruling (fixed chordwise sample, varying z) meets the plane."""
    slope = float(np.arccos(np.clip(normal[2], -1.0, 1.0)))
    half = reach * np.tan(slope) * 1.5 + 1e-6 * max(1.0, axis.length)
    lo, hi = z0 - half, z0 + half
    if lo < axis.z_root - 1e-12 or hi > axis.z_tip + 1e-12:
        raise ValueError(
            f"the plane normal to the axis at z = {z0:g} leaves the blade "
            f"(it spans z = {lo:g} to {hi:g}; the blade runs {axis.z_root:g} to {axis.z_tip:g})"
        )
    zs = np.linspace(lo, hi, 41)
    d = (_rulings(geo, zs) - origin) @ normal  # (n, m) signed distance of each ruling sample
    change = ((d[:-1] <= 0) & (d[1:] > 0)) | ((d[:-1] >= 0) & (d[1:] < 0))
    count = change.sum(axis=0)
    if np.any(count != 1):
        bad = int(np.flatnonzero(count != 1)[0])
        raise ValueError(
            f"the plane normal to the axis at z = {z0:g} meets outer-mould-line ruling {bad} "
            f"{int(count[bad])} times; the axis bends too sharply for this section"
        )
    k = np.argmax(change, axis=0)
    cols = np.arange(d.shape[1])
    za, zb = zs[k], zs[k + 1]
    da, db = d[k, cols], d[k + 1, cols]
    # regula falsi on the exact loft, starting from the bracketing samples
    for _ in range(4):
        w = np.where(np.abs(db - da) > 0, da / (da - db), 0.0)
        zc = za + w * (zb - za)
        dc = (_ruling_columns(geo, zc) - origin) @ normal
        left = np.sign(dc) == np.sign(da)
        za, da = np.where(left, zc, za), np.where(left, dc, da)
        zb, db = np.where(left, zb, zc), np.where(left, db, dc)
    w = np.where(np.abs(db - da) > 0, da / (da - db), 0.0)
    zc = za + w * (zb - za)
    return _ruling_columns(geo, zc), zc


def _outline_to_interpolated(uv: np.ndarray, x: np.ndarray, twist_sense: str):
    """Plane rulings (from the axis point) -> ``interpolate``'s tuple, inverting the placement.

    ``uv`` holds the upper samples, the lower samples, then the leading and
    trailing ends of the chord line, as :func:`_rulings` orders them.
    """
    p = (uv.shape[0] - 2) // 2
    le, te = uv[-2], uv[-1]
    d = te - le
    chord = float(np.linalg.norm(d))
    t = -np.arctan2(d[1], d[0])  # the placement lands the chord at (cos t, -sin t)
    c, s = np.cos(t), np.sin(t)
    lx = c * uv[:, 0] - s * uv[:, 1]
    ly = s * uv[:, 0] + c * uv[:, 1]
    xn, yn = (lx - lx[-2]) / chord, (ly - ly[-2]) / chord
    upper = np.interp(x, np.maximum.accumulate(xn[:p]), yn[:p])
    lower = np.interp(x, np.maximum.accumulate(xn[p : 2 * p]), yn[p : 2 * p])
    twist = float(np.degrees(t))
    if twist_sense == "nose_down":
        twist = -twist
    pitch = float(-lx[-2] / chord)
    return chord, twist, pitch, (0.0, 0.0), (x, upper, lower)


@deprecated(use="blade.probe(field, s, plane='normal'), which reads the blade field (decision 0041)", removed_in="0.9.16")
def section_normal_at(geo, z: float, *, axis: ReferenceAxis | None = None) -> NormalSectionCut:
    """The section of ``geo`` normal to its reference axis at ``z``, re-resolved from the builder (deprecated).

    Use :func:`~implicit_geometry_kernel.blade.probe` with ``plane="normal"``: it
    reads the blade field, while this cut re-resolves the walls from constant-``z``
    chord fractions and drifts from the field between stations (decision 0041).
    """
    return _section_normal_at(geo, z, axis=axis)


def _section_normal_at(geo, z: float, *, axis: ReferenceAxis | None = None) -> NormalSectionCut:
    """The section of ``geo`` in the plane normal to its reference axis at ``z`` (R8.28).

    Parameters
    ----------
    geo:
        A blade (``BladeGeometry``).
    z:
        Span position of the axis point the plane passes through.
    axis:
        The blade's :class:`ReferenceAxis`, to reuse one across many cuts.

    Raises
    ------
    ValueError
        The axis is not C1, or the plane leaves the blade or meets a ruling of
        the outer mould line more than once.
    """
    axis = reference_axis(geo) if axis is None else axis
    z0 = float(z)
    if axis.is_c1 is False:
        where = ", ".join(f"{zk:g} m ({a:.3g} deg)" for zk, a in axis.kinks()[:5])
        raise ValueError(
            "a cut normal to the axis needs a C1 axis; the offset law is linear and kinks at "
            f"z = {where}. Build the blade with span_interp='pchip' (or 'auto' with enough stations)."
        )
    origin = axis.point([z0])[0]
    basis = axis.rmf([z0])[0]
    normal = basis[2]
    slope = float(np.degrees(np.arccos(np.clip(normal[2], -1.0, 1.0))))
    ring = _rulings(geo, [z0])[0]
    reach = float(np.max(np.linalg.norm(ring[:, :2] - origin[:2], axis=1)))
    if slope < 1e-12:
        pts, zc = ring, np.full(len(ring), z0)
    else:
        pts, zc = _reslice(geo, axis, z0, origin, normal, reach)
    rel = pts - origin
    uv = np.column_stack([rel @ basis[0], rel @ basis[1]])
    x = np.asarray(geo.interpolate(z0)[4][0], float)
    interpolated = _outline_to_interpolated(uv, x, getattr(geo, "twist_sense", "nose_up"))
    cut = geo._build_cut(round(z0, 9), interpolated)
    return NormalSectionCut(
        cut=cut,
        z=z0,
        s=float(axis.arc_length([z0])[0]),
        origin=origin,
        frame=basis,
        slope_deg=slope,
        z_range=(float(zc.min()), float(zc.max())),
    )


__all__ = ["NormalSectionCut", "section_normal_at"]
