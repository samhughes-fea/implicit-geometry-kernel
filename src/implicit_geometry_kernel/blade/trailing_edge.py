"""Trailing-edge measures of a section (decision 0030, plan TE1, R6 Section 3.9).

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
* the **margin** = face height - half the required depth (R6.20): how much of the
  face the skins' mid-surfaces keep. Positive: the mid ring still has an aft-facing
  segment, which is a **closure** (decision 0030, amendment 2), even where the
  stacks themselves overlap ahead of the face. Zero or negative: the mid ring pinches
  to a vertex; the stacks meet ahead of it, at the **meeting point** (R6.21), and
  behind it the section is one **bond** wall on the mid-line (chord-normal
  mid-points of the two surfaces), thickness the local section thickness ``h(x)``,
  to the trailing-edge point.

Closure and bond exclude each other, and both shrink to nothing where the margin
crosses zero, so the margin along the span says where a blade changes over
(:func:`trailing_edge_crossings`).

No structure is thinner than two plies (decision 0030, amendment 1). With a
minimum structural thickness ``t_min = 2 t_ply``, a face lower than ``t_min`` is
no closure, and the bond stops where the section thickness falls to ``t_min``
(the **truncation point**): the OML may stay sharp, but the structure resolved on
it ends on a flat edge of height ``t_min``. A trailing edge is then cylindrical,
blunt (round) or truncated (a flat end, of the OML or of the structure), never a
structural point.

Geometry only (decision 0001): which plies the stacks hold, how a consumer clips them
where they would overlap, and the bond's filler stay with the caller. No mesh or
section topology changes here; that is plan TE2 and TE3.

Coordinates are the untwisted section frame of R5 in metres: leading edge at the
origin, ``x`` along the chord to the trailing edge, ``y`` towards the suction side.

Public API
----------
TrailingEdgeMeasures, trailing_edge_measures, trailing_edge_measures_of_surfaces,
trailing_edge_crossings, structural_min_thickness. ``TrailingEdgeMeasures.structure_shape``
names the shape and ``.regime`` the regime (plan TE5).
"""

from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass, field
from typing import Callable, Sequence

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL
from implicit_geometry_kernel._numeric import segment_param
import numpy.typing as npt

__all__ = [
    "TrailingEdgeMeasures",
    "trailing_edge_crossings",
    "trailing_edge_measures",
    "trailing_edge_measures_of_surfaces",
    "structural_min_thickness",
]

#: default ply thickness [m] whose double is the thinnest trailing-edge structure
#: resolved (decision 0030, amendment 1; ``BladeGeometry(trailing_edge_ply_thickness=)``)
DEFAULT_PLY_THICKNESS = 1.0e-3

#: default half-angle [deg] of the cone about the chord direction that an aft-facing
#: OML normal falls in (decision 0030, point 3)
FACE_ANGLE_DEG = 45.0

#: ratio of the aft-facing arc's length to the distance between its ends above which
#: the arc is round, not a flat face (R6.23): a flat face gives 1, the 90 degree aft
#: arc of a circle ``(pi / 2) / (2 sin 45 deg) = 1.111``; the bound sits between them
ROUND_ARC_RATIO = 1.05

#: share of the section's greatest thickness above which an aft-facing closure is the
#: aft arc of a cylinder (R6.23): a circle's aft arc is ``sin 45 deg = 0.707`` of its
#: diameter high, a flatback's face a few tenths of its thickness
CYLINDER_FACE_SHARE = 0.5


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
        ``face_height - required_depth / 2`` (R6.20): the height of the aft
        segment the skins' mid ring keeps; positive is a closure (amendment 2).
    closure : bool
        The aft-facing arc is a closure: it exists, the margin is positive and the
        face is at least ``min_thickness`` high.
    bond : bool
        The mid ring pinches to a vertex, the stacks meeting ahead of it:
        ``not closure``.
    meet_point : tuple of float or None
        On the mid-line where the stacks meet (R6.21); ``None`` without a bond.
    bond_length : float
        Length of the mid-line from the meeting point to the bond's end:
        ``te_point``, or the truncation point.
    bond_points : numpy.ndarray
        ``(n, 2)`` mid-line points from the meeting point to the bond's end; empty
        without a bond.
    bond_thickness : numpy.ndarray
        ``(n,)`` local section thickness normal to the chord at ``bond_points``.
    min_thickness : float
        ``t_min = 2 t_ply``, the thinnest structure resolved (amendment 1); 0 resolves
        the bond to the point.
    truncation_point : tuple of float or None
        Where the bond stops: the first point on the mid-line (camber line) behind
        the meeting point where the section, measured along the normal to the
        mid-line, is ``min_thickness`` across (R6.22). It is the bond's last point.
        ``None`` when the bond reaches ``te_point`` or there is no bond.
    truncation_ends : tuple or None
        The cut's ends on the suction and pressure surfaces, ``((x, y), (x, y))``:
        the segment through ``truncation_point`` normal to the mid-line, of length
        ``min_thickness``.
    mid_points : numpy.ndarray
        ``(m, 2)`` the mid-line from the thickest point to the face (or the
        trailing end), whatever the regime.
    mid_thickness : numpy.ndarray
        ``(m,)`` section thickness normal to the chord at ``mid_points``.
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
    mid_points: npt.NDArray[np.float64] = field(default_factory=lambda: np.zeros((0, 2)))
    mid_thickness: npt.NDArray[np.float64] = field(default_factory=lambda: np.zeros(0))
    min_thickness: float = 0.0
    truncation_point: tuple[float, float] | None = None
    truncation_ends: tuple[tuple[float, float], tuple[float, float]] | None = None

    @property
    def truncated(self) -> bool:
        """The structure ends ahead of the OML on a flat edge of height ``min_thickness``."""
        return self.truncation_point is not None

    @property
    def regime(self) -> str:
        """``"closure"`` or ``"bond"``, for reports; the measures are what count."""
        return "closure" if self.closure else "bond"

    @property
    def structure_shape(self) -> str:
        """Shape of the trailing-edge structure (decision 0030, amendment 1; R6.23).

        Returns
        -------
        str
            ``"cylindrical"``: a closure on an aft-facing arc at least
            ``CYLINDER_FACE_SHARE`` of the section's greatest thickness high (a
            root circle). ``"blunt"``: the structure ends on a round arc, longer
            than ``ROUND_ARC_RATIO`` times the distance between its ends.
            ``"truncated"``: it ends on a flat face, of the OML or of the
            truncation cut at ``2 t_ply``. ``"point"``: it ends on a vertex, which
            only happens at ``min_thickness = 0``.
        """
        if self.truncated:
            return "truncated"
        if self.face_ends is None:
            return "point"
        thickest = float(np.max(self.mid_thickness)) if len(self.mid_thickness) else 0.0
        if self.closure and self.face_height >= CYLINDER_FACE_SHARE * thickest:
            return "cylindrical"
        (xa, ya), (xb, yb) = self.face_ends
        span = float(np.hypot(xa - xb, ya - yb))
        return "blunt" if self.face_length > ROUND_ARC_RATIO * span else "truncated"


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
    min_thickness: float = 0.0,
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
    min_thickness : float, optional
        Thinnest structure resolved, ``2 t_ply``, in metres (amendment 1). A face
        lower than this is no closure, and the bond stops where the section is this
        thin. Default 0: the bond runs to the point.

    Returns
    -------
    TrailingEdgeMeasures
    """
    c = float(chord)
    if c <= 0.0:
        raise ValueError("chord must be positive")
    if t_suction < 0.0 or t_pressure < 0.0:
        raise ValueError("stack depths must be >= 0")
    t_min = float(min_thickness)
    if not np.isfinite(t_min) or t_min < 0.0:
        raise ValueError("min_thickness must be >= 0")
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
        margin = face_height - 0.5 * required
    else:
        required = float(need[-1]) if len(need) else float(t_suction + t_pressure)
        margin = -0.5 * required
    closure = bool(has_arc and margin > 0.0 and face_height >= t_min)
    if has_arc and margin > 0.0 and face_height < t_min:
        from implicit_geometry_kernel.provenance import emit_event

        emit_event("threshold", "blade.trailing_edge.measures",
                   "trailing-edge face lower than the thinnest structure: no closure",
                   face_height_m=face_height, min_thickness_m=t_min, chord_m=c)

    meet_point = None
    truncation_point: tuple[float, float] | None = None
    truncation_ends: tuple[tuple[float, float], tuple[float, float]] | None = None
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
        # The truncation point: the first place behind the meeting point where the
        # wall, measured normal to the camber line, is thinner than two plies
        # (amendment 1, R6.22).
        xt = None
        cut_ends = None
        suction, pressure = _piecewise_linear(up[:, 0], up[:, 1]), _piecewise_linear(lo[:, 0], lo[:, 1])
        if t_min > 0.0:
            across = np.array([_normal_chord(suction, pressure, xs, ym, float(xx))[0] if xx > xm else np.inf
                               for xx in xs])
            thin = np.nonzero((xs > xm) & (across <= t_min))[0]
            if len(thin):
                j = int(thin[0])
                if j == 0 or xs[j - 1] < xm:
                    xt = xm
                else:
                    f_t = lambda xx: _normal_chord(suction, pressure, xs, ym, xx)[0] - t_min
                    a_, b_ = float(xs[j - 1]), float(xs[j])
                    for _ in range(60):  # bisection: the chord is monotone over one sample
                        mid_ = 0.5 * (a_ + b_)
                        a_, b_ = (mid_, b_) if f_t(mid_) > 0.0 else (a_, mid_)
                    xt = 0.5 * (a_ + b_)
            elif has_arc and face_height < t_min:
                xt = float(xs[-1])
            if xt is not None:
                cut_ends = _normal_chord(suction, pressure, xs, ym, float(xt))[1]
        end = xs[-1] if xt is None else xt
        keep = (xs > xm) & (xs < end)
        pts = np.vstack([[xm, np.interp(xm, xs, ym)], np.column_stack([xs[keep], ym[keep]])])
        hh = np.concatenate([[np.interp(xm, xs, h)], h[keep]])
        if xt is not None:
            truncation_point = (float(xt), float(np.interp(xt, xs, ym)))
            if cut_ends is not None:
                truncation_ends = ((float(cut_ends[0][0]), float(cut_ends[0][1])),
                                   (float(cut_ends[1][0]), float(cut_ends[1][1])))
            if xt > pts[-1, 0] + _TOL.coincident * c:
                pts = np.vstack([pts, truncation_point])
                hh = np.concatenate([hh, [max(t_min, float(np.interp(xt, xs, h)))]])
        elif np.linalg.norm(pts[-1] - te) > 1e-12 * c:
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
        mid_points=np.column_stack([xs, ym]),
        mid_thickness=np.maximum(h, 0.0),
        min_thickness=t_min,
        truncation_point=truncation_point,
        truncation_ends=truncation_ends,
    )


def _piecewise_linear(x: np.ndarray, y: np.ndarray) -> Callable[[float], float]:
    """``np.interp`` on fixed ``x``, ``y`` for one point at a time, to the last bit.

    A root search asks for thousands of single points, where a call into NumPy costs far more than
    the interpolation. Where ``x`` falls anywhere, ``np.interp`` itself answers.
    """
    if len(x) < 2 or not (np.all(np.diff(x) >= 0.0) and np.all(np.isfinite(x)) and np.all(np.isfinite(y))):
        return lambda v: float(np.interp(v, x, y))
    xl, yl, last = x.tolist(), y.tolist(), len(x) - 1

    def at(v: float) -> float:
        if v >= xl[last]:
            return yl[last]
        if v < xl[0]:
            return yl[0]
        j = bisect_right(xl, v) - 1
        if xl[j] == v:
            return yl[j]
        return (yl[j + 1] - yl[j]) / (xl[j + 1] - xl[j]) * (v - xl[j]) + yl[j]

    return at


def _normal_chord(suction: Callable[[float], float], pressure: Callable[[float], float], xs, ym, x0: float):
    """The section's chord through the mid-line point at ``x0`` along the mid-line's normal.

    ``suction`` and ``pressure`` give each surface's height at a chordwise position
    (:func:`_piecewise_linear`). Returns the chord's length and its ends on the two surfaces.
    """
    y0 = float(np.interp(x0, xs, ym))
    dx = max(1e-9, 1e-6 * float(xs[-1] - xs[0]))
    a, b = max(float(xs[0]), x0 - dx), min(float(xs[-1]), x0 + dx)
    slope = (float(np.interp(b, xs, ym)) - float(np.interp(a, xs, ym))) / max(b - a, 1e-300)
    n = np.array([-slope, 1.0]) / np.hypot(slope, 1.0)

    nx, ny = float(n[0]), float(n[1])

    def hit(side: Callable[[float], float], sign: float) -> np.ndarray:
        def g(s_: float) -> float:
            return side(x0 + s_ * nx) - (y0 + s_ * ny)

        lo_, g_lo = 0.0, g(0.0)
        hi_ = sign * max(1e-12, 2.0 * abs(g_lo) + 1e-9)
        for _ in range(60):
            if g_lo * g(hi_) <= 0.0:
                break
            hi_ *= 2.0
        for _ in range(80):
            mid_ = 0.5 * (lo_ + hi_)
            if mid_ in (lo_, hi_):  # the two are neighbouring floats
                break
            g_mid = g(mid_)
            if g_lo * g_mid > 0.0:
                lo_, g_lo = mid_, g_mid
            else:
                hi_ = mid_
        s_ = 0.5 * (lo_ + hi_)
        return np.array([x0 + s_ * nx, y0 + s_ * ny])

    pu, pl = hit(suction, 1.0), hit(pressure, -1.0)
    return float(np.linalg.norm(pu - pl)), (pu, pl)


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
    min_thickness: float | None = None,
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
    min_thickness : float, optional
        Thinnest structure resolved, metres. Default: ``2 *
        geo.trailing_edge_ply_thickness`` (amendment 1).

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
        min_thickness=structural_min_thickness(geo) if min_thickness is None else float(min_thickness),
    )


def structural_min_thickness(geo) -> float:
    """``2 t_ply`` of a blade: the thinnest structure resolved at its trailing edge."""
    return 2.0 * float(getattr(geo, "trailing_edge_ply_thickness", DEFAULT_PLY_THICKNESS))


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


# --- the shell graph under ``trailing_edge="medial"`` (plan TE2) -------------------------

#: names of the two trailing-edge members on the shell graph (decision 0030)
CLOSURE_NAME = "trailing_edge_closure"
BOND_NAME = "trailing_edge_bond"


def _depths(cut, depth) -> tuple[float, float]:
    if depth is None:
        return _side_thickness(cut, "suction"), _side_thickness(cut, "pressure")
    if callable(depth):
        depth = depth(float(cut.z))
    arr = np.atleast_1d(np.asarray(depth, dtype=float))
    if arr.size == 1:
        return float(arr[0]), float(arr[0])
    if arr.size == 2:
        return float(arr[0]), float(arr[1])
    raise ValueError("trailing_edge_depth must be a float, a pair or a callable of z returning one")


def measures_for_cut(cut, x, upper, lower, depth=None, min_thickness: float = 0.0) -> TrailingEdgeMeasures:
    """Measures of a cut from its interpolated surfaces (``BladeGeometry.section_at``)."""
    ts, tp = _depths(cut, depth)
    return trailing_edge_measures_of_surfaces(x, upper, x, lower, chord=float(cut.chord),
                                              t_suction=ts, t_pressure=tp, min_thickness=min_thickness)


def _to_blade(cut, pts) -> np.ndarray:
    """Section-frame points (leading edge at the origin) to the cut's blade frame."""
    p = np.atleast_2d(np.asarray(pts, dtype=float))
    return np.asarray(cut.to_blade(p[:, 0] - float(cut.pitch_axis) * float(cut.chord), p[:, 1]))


def _to_section(cut, xy) -> np.ndarray:
    """Inverse of :func:`_to_blade`."""
    xy = np.atleast_2d(np.asarray(xy, dtype=float))[:, :2]
    o = _to_blade(cut, np.zeros((1, 2)))[0]
    ex = _to_blade(cut, np.array([[1.0, 0.0]]))[0] - o
    ey = _to_blade(cut, np.array([[0.0, 1.0]]))[0] - o
    M = np.column_stack([ex, ey])
    return np.linalg.solve(M, (xy - o).T).T


def _available_depth(cut, run_points, m: TrailingEdgeMeasures, thickness: float) -> tuple[float, ...]:
    """Depth from the mould line to the mid-line at each run point (``inf`` ahead of it)."""
    q = _to_section(cut, run_points)
    mid = m.mid_points
    if len(mid) < 2:
        return tuple(float("inf") for _ in q)
    a, b = mid[:-1], mid[1:]
    d = b - a
    L2 = np.einsum("ij,ij->i", d, d)
    out = []
    for p in q:
        if p[0] < mid[0, 0]:
            out.append(float("inf"))
            continue
        t = segment_param(np.einsum("ij,ij->i", p - a, d), L2)
        dist = np.min(np.linalg.norm(a + t[:, None] * d - p, axis=1))
        out.append(float(0.5 * thickness + dist))
    return tuple(out)


def _nearest(points, target) -> int:
    return int(np.argmin(np.linalg.norm(np.asarray(points, float)[:, :2] - target[:2], axis=1)))


def apply_trailing_edge(graph, cut):
    """The shell graph of ``trailing_edge="medial"`` (decision 0030, plan TE2).

    The loop's first and last runs are the suction and pressure runs that meet at
    the trailing edge. A closure section splits the aft-facing face out of them as
    the partition ``trailing_edge_closure``, on the same mid ring (decision 0016);
    a bond section adds the branch ``trailing_edge_bond`` from the ring's
    trailing-edge vertex along the mid-line to the trailing-edge point, or to the
    truncation point where the section is thinner than two plies behind it, with
    its thickness at each point. Both trailing-edge runs get their available depth.

    Returns
    -------
    graph : ShellGraph
        With the closure split out and the available depths set.
    bond : tuple of ShellRun
        The bond branch, or empty.
    """
    from dataclasses import replace

    m: TrailingEdgeMeasures | None = getattr(cut, "_te_measures", None)
    loop = list(graph.loop)
    if m is None or len(loop) < 2:
        return graph, ()
    # The ring's trailing-edge vertex is where the suction run ends and the pressure
    # run starts, the junction furthest aft in the section frame. The loop builder
    # does not always list those two runs first and last (at a high twist a sliver
    # cap run can come first), so they are found and moved there (BG-111).
    tails = _to_section(cut, np.array([np.asarray(r.points, float)[-1, :2] for r in loop]))[:, 0]
    heads = _to_section(cut, np.array([np.asarray(r.points, float)[0, :2] for r in loop]))[:, 0]
    i, j = int(np.argmax(tails)), int(np.argmax(heads))
    if i != j:
        loop = [loop[i], *(r for k, r in enumerate(loop) if k not in (i, j)), loop[j]]
    first, last = loop[0], loop[-1]
    pf, pl = np.asarray(first.points, float), np.asarray(last.points, float)
    z = float(cut.z)
    if np.linalg.norm(pf[-1, :2] - pl[0, :2]) > 1e-6 * max(float(cut.chord), 1.0):
        raise ValueError(f"z = {z}: the loop does not start and end at the trailing edge")

    aft_face_vertex = None
    bond: tuple = ()
    if m.closure and m.face_ends is not None:
        aft_face_vertex = (float(pf[-1, 0]), float(pf[-1, 1]))
        ends = _to_blade(cut, np.asarray(m.face_ends))
        path = np.vstack([pf, pl[1:]])  # suction run then pressure run, through the TE vertex
        n_f = len(pf)
        # A terminal cap can extend all the way to the seam as a new web
        # enters. The opposite skin still supplies its own half of the face.
        ip = n_f - 1 if first.kind == "cap" else _nearest(pf, ends[0])
        jp = n_f - 1 if last.kind == "cap" else n_f - 1 + _nearest(pl, ends[1])
        # A cap may reach inside the aft-facing arc on either side. Split
        # the exposed skin up to that material boundary, retaining the cap
        # and its foot. A consumed skin run has no residual segment.
        clipped = ip == 0 or jp == len(path) - 1 or first.kind == "cap" or last.kind == "cap"
        if ip < jp:
            hosts = [r for r, present in ((first, ip < n_f - 1), (last, jp > n_f - 1)) if present]
            closure = replace(hosts[0], name=CLOSURE_NAME, kind=CLOSURE_NAME, points=path[ip:jp + 1],
                              layers=tuple(dict.fromkeys(layer for r in hosts for layer in r.layers)), skin_side=None,
                              available_depth_m=())
            runs = list(loop[1:-1])
            if ip:
                pts = path[:ip + 1]
                runs.insert(0, replace(first, points=pts, available_depth_m=_available_depth(cut, pts, m, first.thickness)))
            if jp < len(path) - 1:
                pts = path[jp:]
                runs.append(replace(last, points=pts, available_depth_m=_available_depth(cut, pts, m, last.thickness)))
            return replace(graph, loop=(closure, *runs), _aft_face_vertex=aft_face_vertex,
                           _aft_face_clipped=clipped), bond
    else:
        pf, pl = _split_on_mid_line(cut, pf, pl, m)
        first, last = replace(first, points=pf), replace(last, points=pl)
        loop[0], loop[-1] = first, last
        te_vertex = pf[-1]
        start = _to_section(cut, te_vertex[None, :])[0]
        aft = m.bond_points[:, 0] > start[0] + _TOL.coincident * float(cut.chord)
        sec = np.vstack([start, m.bond_points[aft]])
        h = np.concatenate([[float(np.interp(start[0], m.mid_points[:, 0], m.mid_thickness))
                             if len(m.mid_points) else 0.0], m.bond_thickness[aft]])
        if len(sec) >= 2:
            xy = _to_blade(cut, sec)
            xy[0] = te_vertex[:2]
            pts = np.column_stack([xy, np.full(len(xy), z)])
            bond = (_bond_run(first, pts, h, _stack_of(first) + _stack_of(last)),)

    ts, tp = float(first.thickness), float(last.thickness)
    loop[loop.index(first)] = replace(first, available_depth_m=_available_depth(cut, first.points, m, ts))
    loop[-1] = replace(loop[-1], available_depth_m=_available_depth(cut, loop[-1].points, m, tp))
    return replace(graph, loop=tuple(loop), _aft_face_vertex=aft_face_vertex), bond


#: ring segments either side of the trailing-edge junction searched for the mid-line
_SPLIT_REACH = 8
#: a ring segment is part of an aft face when it lies more than 45 degrees off the mid-line
_FACE_COSINE = float(np.cos(np.pi / 4.0))


def _split_on_mid_line(cut, pf: np.ndarray, pl: np.ndarray, m: TrailingEdgeMeasures):
    """The suction and pressure runs split where the mid ring crosses the section's mid-line.

    The two runs meet at a vertex of the ring. Past a closure the ring still has a short
    aft face, and that vertex is one of its corners, up to half the face off the
    mid-line the bond follows (BG-115). The ring is cut where it crosses the mid-line
    instead: the crossing nearest the old junction becomes the last point of the suction
    run and the first of the pressure run, and the ring's points between the two change
    run. Without a crossing within ``_SPLIT_REACH`` segments the runs are returned as given.
    """
    line = np.vstack([m.mid_points, m.bond_points]) if len(m.mid_points) else np.asarray(m.bond_points, float)
    if len(line) < 2:
        return pf, pl
    line = line[np.unique(line[:, 0], return_index=True)[1]]  # sorted on x, the join listed once
    if len(line) < 2:
        return pf, pl
    z = float(pf[-1, 2]) if pf.shape[1] > 2 else float(cut.z)
    path = np.vstack([pf[:, :2], pl[1:, :2]])
    k0 = len(pf) - 1
    lo, hi = max(k0 - _SPLIT_REACH, 0), min(k0 + _SPLIT_REACH, len(path) - 1)
    sec = _to_section(cut, path[lo:hi + 1])
    if sec[:, 0].min() < line[0, 0] or sec[:, 0].max() > line[-1, 0]:
        return pf, pl  # the mid-line does not reach this part of the ring
    off = sec[:, 1] - np.interp(sec[:, 0], line[:, 0], line[:, 1])
    # Only a segment across the mid-line is a face. On a ring that ends on an apex the
    # walls run along the mid-line and cross it, by the round-off of its samples, a
    # fraction of a millimetre before the apex: that apex is already the junction.
    slope = np.gradient(line[:, 1], line[:, 0])
    seg = np.diff(sec, axis=0)
    along = np.column_stack([np.ones(len(seg)), np.interp(0.5 * (sec[:-1, 0] + sec[1:, 0]), line[:, 0], slope)])
    cosine = np.abs(np.einsum("ij,ij->i", seg, along)) / np.maximum(
        np.linalg.norm(seg, axis=1) * np.linalg.norm(along, axis=1), np.finfo(float).tiny)
    cross = [i for i in range(len(off) - 1)
             if (off[i] == 0.0 or off[i] * off[i + 1] < 0.0) and cosine[i] < _FACE_COSINE]
    if not cross:
        return pf, pl
    i = min(cross, key=lambda c: abs(lo + c + 0.5 - k0))
    w = 0.0 if off[i] == 0.0 else float(off[i] / (off[i] - off[i + 1]))
    a, b = path[lo + i], path[lo + i + 1]
    point = a + w * (b - a)
    # a crossing within the solve tolerance of a ring vertex is that vertex: no sliver segment
    tol = _TOL.solve * max(float(cut.chord), 1.0)
    before = path[: lo + i + 1]
    after = path[lo + i + 1:]
    if np.linalg.norm(point - before[-1]) <= tol:
        point, before = before[-1], before[:-1]
    elif np.linalg.norm(point - after[0]) <= tol:
        point, after = after[0], after[1:]
    if len(before) < 1 or len(after) < 1:
        return pf, pl

    def with_z(xy: np.ndarray) -> np.ndarray:
        return np.column_stack([xy, np.full(len(xy), z)]) if pf.shape[1] > 2 else xy

    return with_z(np.vstack([before, point])), with_z(np.vstack([point, after]))


def _stack_of(run) -> list[tuple[str, float]]:
    """A run's ``(layer, thickness)`` pairs; a run without layer thicknesses is one layer of its gauge."""
    names, ts = tuple(run.layers), tuple(run.layer_thicknesses_m)
    if len(ts) == len(names) and names:
        return list(zip(names, (float(t) for t in ts)))
    return [(name, float(run.thickness) / max(len(names), 1)) for name in names]


def _bond_run(template, points, node_thickness, stack):
    """The ``trailing_edge_bond`` branch run, made from a skin run of the same graph.

    Built with ``dataclasses.replace`` on ``template`` so that this module does not
    import the shell graph (which imports it). Its thickness is the mean of its nodes'.
    Its layers are the two sides' stacks, suction then pressure, each layer's
    thickness scaled so that they sum to that mean: the bond is both stacks pressed
    into the section's thickness ``h``.
    """
    from dataclasses import replace

    h = np.asarray(node_thickness, float)
    mean = float(np.mean(h)) if len(h) else 0.0
    merged: dict[str, float] = {}
    for name, t in stack:
        merged[name] = merged.get(name, 0.0) + t
    total = sum(merged.values())
    scale = mean / total if total > 0.0 else 0.0
    return replace(template, name=BOND_NAME, surface="skin", kind=BOND_NAME,
                   layers=tuple(merged), points=points,
                   thickness=mean, requires_eccentricity=False,
                   eccentricity_m=0.0, layer_thicknesses_m=tuple(t * scale for t in merged.values()),
                   skin_side=None,
                   reference_surface="skin_mid", node_thickness_m=tuple(h.tolist()),
                   available_depth_m=())
