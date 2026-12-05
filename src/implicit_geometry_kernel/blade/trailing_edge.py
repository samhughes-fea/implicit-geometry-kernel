"""Trailing-edge measures of a section (decision 0029, plan TE1, R6 Section 3.9).

One rule for every trailing edge a blade sweeps through, from the root cylinder
through flatbacks and thin blunt faces to a sharp point. Each section is described
by continuous measures taken from its outer mould line (OML) and the depth of the
stacks laid on its two sides, not by a blunt/sharp flag:

* the **aft-facing arc**: the part of the OML whose outward normal is within
  ``face_angle_deg`` (45 degrees) of the chord direction; a flatback's face, the aft
  arc of a cylinder or a round trailing edge. A sharp trailing edge has none;
* the **face height**: the arc's extent normal to the chord;
* the **required depth** at the face: what the two stacks occupy normal to the chord
  there, ``T_s / cos(theta_s) + T_p / cos(theta_p)`` (R6.19);
* the **margin** = face height - required depth (R6.20). Positive: the stacks do not
  meet before the face, which is a **closure**. Zero or negative: they meet ahead of
  it, at the **meeting point** (R6.21), and behind it the section is one **bond**
  wall on the mid-line (chord-normal mid-points of the two surfaces), thickness the
  local section thickness ``h(x)``, to the trailing-edge point.

Closure and bond exclude each other, and both shrink to nothing where the margin
crosses zero, so the margin along the span says where a blade changes over
(:func:`trailing_edge_crossings`).

Geometry only (decision 0001): which plies the stacks hold, how a consumer clips them
where they would overlap, and the bond's filler stay with the caller. No mesh or
section topology changes here; that is plan TE2 and TE3.

Coordinates are the untwisted section frame of R5 in metres: leading edge at the
origin, ``x`` along the chord to the trailing edge, ``y`` towards the suction side.

Public API
----------
TrailingEdgeMeasures, trailing_edge_measures, trailing_edge_measures_of_surfaces,
trailing_edge_crossings.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
import numpy.typing as npt

__all__ = [
    "TrailingEdgeMeasures",
    "trailing_edge_crossings",
    "trailing_edge_measures",
    "trailing_edge_measures_of_surfaces",
]

#: default half-angle [deg] of the cone about the chord direction that an aft-facing
#: OML normal falls in (decision 0029, point 3)
FACE_ANGLE_DEG = 45.0


@dataclass(frozen=True)
class TrailingEdgeMeasures:
    """Trailing-edge measures of one section (R6.18 to R6.21).

    Lengths in metres, in the untwisted section frame (leading edge at the origin,
    ``x`` to the trailing edge, ``y`` to the suction side).

    Attributes
    ----------
    chord : float
        Section chord.
    te_point : tuple of float
        Mid-point of the two trailing ends of the surfaces: the point of a sharp or
        round trailing edge, the middle of a flatback face.
    face_height : float
        Extent normal to the chord of the aft-facing arc; 0 when there is none.
    face_ends : tuple or None
        The arc's ends on the suction and pressure surfaces, ``((x, y), (x, y))``,
        or ``None`` when there is no arc.
    face_length : float
        Length of the aft-facing arc along the OML.
    required_depth : float
        Depth normal to the chord that the two stacks occupy at the face, or at the
        trailing end when there is no arc (R6.19).
    margin : float
        ``face_height - required_depth`` (R6.20); positive is a closure.
    closure : bool
        The aft-facing arc is a closure: it exists and the margin is positive.
    bond : bool
        The stacks meet ahead of the trailing edge: ``not closure``.
    meet_point : tuple of float or None
        On the mid-line where the stacks meet (R6.21); ``None`` without a bond.
    bond_length : float
        Length of the mid-line from the meeting point to ``te_point``.
    bond_points : numpy.ndarray
        ``(n, 2)`` mid-line points from the meeting point to ``te_point``; empty
        without a bond.
    bond_thickness : numpy.ndarray
        ``(n,)`` local section thickness normal to the chord at ``bond_points``.
    """

    chord: float
    te_point: tuple[float, float]
    face_height: float
    face_ends: tuple[tuple[float, float], tuple[float, float]] | None
    face_length: float
    required_depth: float
    margin: float
    closure: bool
    bond: bool
    meet_point: tuple[float, float] | None
    bond_length: float
    bond_points: npt.NDArray[np.float64]
    bond_thickness: npt.NDArray[np.float64]

    @property
    def regime(self) -> str:
        """``"closure"`` or ``"bond"``, for reports; the measures are what count."""
        return "closure" if self.closure else "bond"


def _resample(x, y, xs):
    order = np.argsort(x, kind="stable")
    return np.interp(xs, np.asarray(x, float)[order], np.asarray(y, float)[order])


def _aft_arc(upper: np.ndarray, lower: np.ndarray, cos_face: float):
    """Indices into each surface (LE to TE) where the aft-facing arc starts.

    The surfaces run from the leading edge to the trailing edge. The arc is the run
    of segments at the trailing end whose outward normal ``n`` has ``n_x >=
    cos_face`` (the chord direction is ``+x``); the closing segment between the two
    trailing ends, if they differ, faces ``+x`` and always belongs to it.
    """
    starts = []
    for pts, outward_sign in ((upper, +1.0), (lower, -1.0)):
        d = np.diff(pts, axis=0)
        L = np.linalg.norm(d, axis=1)
        ok = L > 0.0
        # Upper runs LE to TE with the solid below: outward normal (-dy, dx)/L, up.
        n_x = np.zeros(len(d))
        n_x[ok] = -outward_sign * d[ok, 1] / L[ok]
        k = len(d)
        while k > 0 and (not ok[k - 1] or n_x[k - 1] >= cos_face):
            k -= 1
        starts.append(k)
    return starts[0], starts[1]


def trailing_edge_measures_of_surfaces(
    x_upper: npt.ArrayLike,
    y_upper: npt.ArrayLike,
    x_lower: npt.ArrayLike,
    y_lower: npt.ArrayLike,
    *,
    chord: float,
    t_suction: float,
    t_pressure: float,
    face_angle_deg: float = FACE_ANGLE_DEG,
    n_mid: int = 401,
) -> TrailingEdgeMeasures:
    """Trailing-edge measures from two chord-normalised surfaces.

    Parameters
    ----------
    x_upper, y_upper, x_lower, y_lower : array_like
        Suction (upper) and pressure (lower) surfaces, chord fractions from the
        leading edge to the trailing edge, as ``Airfoil`` holds them.
    chord : float
        Chord in metres; the surfaces are scaled by it.
    t_suction, t_pressure : float
        Depth of the stacks laid from the OML inward on each side, in metres, at the
        trailing edge (skin plus any trailing-edge reinforcement).
    face_angle_deg : float, optional
        Half-angle of the aft-facing cone (default 45).
    n_mid : int, optional
        Mid-line samples behind the thickest point.

    Returns
    -------
    TrailingEdgeMeasures
    """
    c = float(chord)
    if c <= 0.0:
        raise ValueError("chord must be positive")
    if t_suction < 0.0 or t_pressure < 0.0:
        raise ValueError("stack depths must be >= 0")
    up = np.column_stack([np.asarray(x_upper, float), np.asarray(y_upper, float)]) * c
    lo = np.column_stack([np.asarray(x_lower, float), np.asarray(y_lower, float)]) * c
    if up[0, 0] > up[-1, 0]:
        up = up[::-1]
    if lo[0, 0] > lo[-1, 0]:
        lo = lo[::-1]
    te = 0.5 * (up[-1] + lo[-1])
    cos_face = float(np.cos(np.radians(face_angle_deg)))

    # Aft-facing arc (R6.18).
    ku, kl = _aft_arc(up, lo, cos_face)
    closing = float(np.linalg.norm(up[-1] - lo[-1]))
    has_arc = ku < len(up) - 1 or kl < len(lo) - 1 or closing > 1e-12 * c
    if has_arc:
        arc_pts = np.vstack([up[ku:], lo[kl:][::-1]])
        face_height = float(np.ptp(arc_pts[:, 1]))
        face_ends = ((float(up[ku, 0]), float(up[ku, 1])), (float(lo[kl, 0]), float(lo[kl, 1])))
        face_length = (float(np.sum(np.linalg.norm(np.diff(up[ku:], axis=0), axis=1)))
                       + float(np.sum(np.linalg.norm(np.diff(lo[kl:], axis=0), axis=1))) + closing)
        x_face = min(up[ku, 0], lo[kl, 0])
    else:
        face_height, face_ends, face_length, x_face = 0.0, None, 0.0, float(te[0])

    # Mid-line and chord-normal thickness behind the thickest point, up to the face.
    x0 = max(up[0, 0], lo[0, 0])
    xs_all = np.linspace(x0, x_face, 4 * n_mid)
    h_all = _resample(up[:, 0], up[:, 1], xs_all) - _resample(lo[:, 0], lo[:, 1], xs_all)
    x_thick = float(xs_all[int(np.argmax(h_all))])
    xs = np.linspace(x_thick, x_face, n_mid)
    yu = _resample(up[:, 0], up[:, 1], xs)
    yl = _resample(lo[:, 0], lo[:, 1], xs)
    h = yu - yl
    ym = 0.5 * (yu + yl)
    # Chord-normal depth of a stack laid along the surface normal (R6.19).
    su = np.gradient(yu, xs) if len(xs) > 1 else np.zeros_like(xs)
    sl = np.gradient(yl, xs) if len(xs) > 1 else np.zeros_like(xs)
    need = float(t_suction) * np.sqrt(1.0 + su * su) + float(t_pressure) * np.sqrt(1.0 + sl * sl)

    if has_arc:
        required = float(need[-1]) if len(need) else float(t_suction + t_pressure)
        margin = face_height - required
    else:
        required = float(need[-1]) if len(need) else float(t_suction + t_pressure)
        margin = -required
    closure = bool(has_arc and margin > 0.0)

    meet_point = None
    bond_points = np.zeros((0, 2))
    bond_thickness = np.zeros(0)
    bond_length = 0.0
    if not closure:
        # The meeting point (R6.21): ahead of the trailing run of samples where the
        # section is thinner than the two stacks, at the zero of h - need.
        g = h - need
        thick_enough = np.nonzero(g > 0.0)[0]
        if len(thick_enough) == 0:
            xm = float(xs[0])
        else:
            j = int(thick_enough[-1])
            if j + 1 < len(xs):
                w = g[j] / (g[j] - g[j + 1])
                xm = float(xs[j] + w * (xs[j + 1] - xs[j]))
            else:
                xm = float(xs[j])
        keep = xs > xm
        pts = np.vstack([[xm, np.interp(xm, xs, ym)], np.column_stack([xs[keep], ym[keep]])])
        hh = np.concatenate([[np.interp(xm, xs, h)], h[keep]])
        if np.linalg.norm(pts[-1] - te) > 1e-12 * c:
            pts = np.vstack([pts, te])
            hh = np.concatenate([hh, [face_height if has_arc else 0.0]])
        meet_point = (float(pts[0, 0]), float(pts[0, 1]))
        bond_points = pts
        bond_thickness = np.maximum(hh, 0.0)
        bond_length = float(np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1)))

    return TrailingEdgeMeasures(
        chord=c,
        te_point=(float(te[0]), float(te[1])),
        face_height=face_height,
        face_ends=face_ends,
        face_length=face_length,
        required_depth=required,
        margin=float(margin),
        closure=closure,
        bond=not closure,
        meet_point=meet_point,
        bond_length=bond_length,
        bond_points=bond_points,
        bond_thickness=bond_thickness,
    )


def _side_thickness(cut, side: str) -> float:
    """Thickest skin wall of ``side`` at the trailing edge (its ``trailing_edge`` part)."""
    walls = [w for w in cut.walls if w.kind == "skin" and (w.side or "") == side]
    te_walls = [w for w in walls if "trailing_edge" in w.label]
    pick = te_walls or walls
    if not pick:
        raise ValueError(f"section at z = {cut.z} has no {side} skin")
    return float(max(w.thickness for w in pick))


def trailing_edge_measures(
    geo,
    z: float,
    *,
    t_suction: float | None = None,
    t_pressure: float | None = None,
    face_angle_deg: float = FACE_ANGLE_DEG,
) -> TrailingEdgeMeasures:
    """Trailing-edge measures of the blade's section at span ``z`` (R6.18 to R6.21).

    Parameters
    ----------
    geo : BladeGeometry
        The blade.
    z : float
        Span position, inside the stations.
    t_suction, t_pressure : float, optional
        Depth of each side's stack at the trailing edge, metres. Default: the skin
        gauge of the section's suction and pressure skin at the trailing edge. Pass
        the full stack (skin plus trailing-edge reinforcement) where layers add to it.
    face_angle_deg : float, optional
        Half-angle of the aft-facing cone (default 45).

    Returns
    -------
    TrailingEdgeMeasures
        In the untwisted section frame, leading edge at the origin.
    """
    chord, _twist, _pitch, _offset, (x, yu, yl) = geo.interpolate(float(z))
    if t_suction is None or t_pressure is None:
        cut = geo.section_at(float(z))
        if t_suction is None:
            t_suction = _side_thickness(cut, "suction")
        if t_pressure is None:
            t_pressure = _side_thickness(cut, "pressure")
    return trailing_edge_measures_of_surfaces(
        x, yu, x, yl, chord=float(chord), t_suction=float(t_suction), t_pressure=float(t_pressure),
        face_angle_deg=face_angle_deg,
    )


def trailing_edge_crossings(
    geo,
    zs: Sequence[float] | npt.ArrayLike,
    **kwargs,
) -> tuple[npt.NDArray[np.float64], list[TrailingEdgeMeasures]]:
    """Span positions where the trailing edge changes between closure and bond.

    The margin (R6.20) is evaluated at each ``z`` of ``zs`` (increasing); between
    two neighbours of opposite sign the crossing is placed by linear interpolation.
    ``kwargs`` go to :func:`trailing_edge_measures`.

    Returns
    -------
    crossings : numpy.ndarray
        Span positions of the sign changes, in order.
    measures : list of TrailingEdgeMeasures
        The measures at each ``z``.
    """
    z_arr = np.asarray(zs, dtype=float)
    if z_arr.ndim != 1 or len(z_arr) < 1 or np.any(np.diff(z_arr) <= 0.0):
        raise ValueError("zs must be an increasing 1-D sequence")
    measures = [trailing_edge_measures(geo, float(z), **kwargs) for z in z_arr]
    m = np.array([t.margin for t in measures])
    out = []
    for i in range(len(z_arr) - 1):
        a, b = m[i], m[i + 1]
        if (a > 0.0) != (b > 0.0):
            out.append(z_arr[i] + (a / (a - b)) * (z_arr[i + 1] - z_arr[i]) if a != b else z_arr[i])
    return np.asarray(out, dtype=float), measures
