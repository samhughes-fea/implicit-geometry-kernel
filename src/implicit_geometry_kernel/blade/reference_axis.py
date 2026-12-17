"""The blade reference axis: its curve, arc length and frames (decision 0024).

The reference axis is the line through every section's pitch-axis point,
``r(z) = (offset_x(z), offset_y(z), z)``: straight for a plain blade, bent by
prebend and sweep offsets. Each section is still cut in a plane of constant
``z`` (the authored plane); this module describes the axis itself.

:func:`reference_axis` returns a :class:`ReferenceAxis`: points, derivatives in
``z`` taken from the offset laws' own derivatives (decision 0017; smooth offsets
are C2 cubic splines, decision 0034, so the curvature is continuous; linear tables
have kinks at their knots, which :meth:`ReferenceAxis.kinks` lists), tangent, curvature, arc length ``s(z)`` and its inverse, and two frames:

* ``"rmf"``: the rotation-minimising frame (double reflection, Wang et al. 2008)
  seeded at the root with ``+x``, turned about the tangent by the section twist,
  so ``e1 = cos(tau) u1 - sin(tau) u2`` (R8.26). ``tau`` is the chord line's angle
  in the plane normal to the axis, the twist the normal cut measures
  (decision 0035, R8.29); on a straight axis it is the placed twist. The frame
  turns only as much as the axis bends plus that twist: its Darboux vector is
  analytic (R8.27).
* ``"projected"``: the placed chord direction projected normal to the tangent
  (R8.23). On a straight axis the two agree; on a bent one the projection turns
  the twist ``tau`` into ``atan(cos(theta) tan(tau))``, and when prebend and
  sweep combine it picks up twist that is in no law.

:func:`reference_axis_frames` gives either frame at many ``z`` with its Darboux
vector, ``kappa_0 = axial(R^T dR/ds)``, the initial curvature and twist of a
geometrically exact beam, in the frame itself: ``kappa_0[2]`` is the twist rate
(rad/m) and ``kappa_0[0:2]`` the bending curvatures (1/m). Geometry only
(decision 0001).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar, Optional, Sequence

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL

#: Release in which ``reference_axis_frames`` started to default to ``frame="rmf"``.
FRAME_FLIP_RELEASE = "0.9.9"
FRAMES = ("projected", "rmf")


@dataclass(frozen=True)
class AxisFrames:
    """Frames and Darboux vectors along the reference axis.

    ``FIELD_FRAMES`` says each array's frame and kind (plan CR14):
    ``frames.typed_field(af, "kappa").to("B")`` gives the Darboux vectors in B
    with the pseudo-vector sign of decision 0025, using these rows as the ``D`` bases.

    Attributes
    ----------
    z:
        Span positions, ``(n,)``.
    point:
        Axis point ``r(z)``, ``(n, 3)``.
    frame:
        ``(n, 3, 3)``, rows ``e1`` (chord direction), ``e2``, ``e3`` (axis tangent).
    kappa:
        Darboux vector in the frame, ``(n, 3)``: bending curvatures about
        ``e1`` and ``e2`` (1/m) and the twist rate about ``e3`` (rad/m).
    ds_dz:
        Axis arc length per unit z, ``(n,)``.
    s:
        Axis arc length from the root, ``(n,)``.
    kind:
        ``"projected"`` or ``"rmf"``.
    """

    FIELD_FRAMES: ClassVar[dict] = {
        "z": (None, "scalar", "m"), "point": ("xyz", "point", "m"), "frame": ("xyz", "vector", "1"),
        "kappa": ("D", "pseudo", "1/m"), "ds_dz": (None, "scalar", "1"), "s": (None, "scalar", "m"),
    }
    FIELD_ATLAS: ClassVar[dict] = {"D": "frame"}

    z: np.ndarray
    point: np.ndarray
    frame: np.ndarray
    kappa: np.ndarray
    ds_dz: np.ndarray
    s: Optional[np.ndarray] = None
    kind: str = "projected"


# ----------------------------------------------------------------------------- laws


def _law_derivative(law, z: np.ndarray, order: int) -> np.ndarray:
    """``order``-th derivative of a ``SpanLaw`` in z (linear tables: the bay's slope)."""
    from implicit_geometry_kernel.structure.laws import ConstantLaw, PchipLaw, TableLaw

    z = np.asarray(z, float)
    if isinstance(law, PchipLaw):
        return np.asarray(law.derivative(z, order), float)
    if isinstance(law, ConstantLaw):
        return np.zeros_like(z)
    if isinstance(law, TableLaw):
        if order == 2 or law.z.size < 2:
            return np.zeros_like(z)
        slope = np.diff(law.values) / np.diff(law.z)
        k = np.clip(np.searchsorted(law.z, z, side="right") - 1, 0, law.z.size - 2)
        inside = (z >= law.z[0]) & (z <= law.z[-1])
        return np.where(inside, slope[k], 0.0)
    raise TypeError(f"no analytic derivative for {type(law).__name__}")


def _station_table(geo, values):
    from implicit_geometry_kernel.structure.laws import TableLaw

    zs = [float(s.z) for s in geo.stations]
    return TableLaw(zs, [float(v) for v in values])


def _offset_laws(geo):
    """The two offset laws, or ``None`` for a callable the kernel cannot differentiate."""
    lookup = getattr(geo, "_offset", None)
    if lookup is None:
        return (
            _station_table(geo, [s.offset[0] for s in geo.stations]),
            _station_table(geo, [s.offset[1] for s in geo.stations]),
        )
    return getattr(lookup, "span_laws", None)


def _twist_law(geo):
    lookup = getattr(geo, "_twist", None)
    if lookup is None:
        return _station_table(geo, [s.twist for s in geo.stations])
    laws = getattr(lookup, "span_laws", None)
    return None if laws is None else laws[0]


def _rotate_about(e3: np.ndarray, u1: np.ndarray, tau: np.ndarray) -> np.ndarray:
    """Frames with ``e1 = cos(tau) u1 - sin(tau) u2``, ``u2 = e3 x u1`` (rows e1 e2 e3)."""
    u2 = np.cross(e3, u1)
    c, s = np.cos(tau)[:, None], np.sin(tau)[:, None]
    e1 = c * u1 - s * u2
    e2 = s * u1 + c * u2
    return np.stack([e1, e2, e3], axis=1)


# ----------------------------------------------------------------------------- axis


class ReferenceAxis:
    """The reference axis of a blade: curve, arc length, rotation-minimising frames.

    Build it with :func:`reference_axis`. Offsets given as tables or stations
    (linear, PCHIP or C2 spline; decisions 0014, 0034) are differentiated analytically; offsets
    given as a callable are differentiated by central differences of step
    ``h`` (default 1e-4 of the blade length).

    Parameters
    ----------
    geo:
        A blade (``BladeGeometry``).
    h:
        Difference step in metres for laws without analytic derivatives.
    n_steps:
        Double-reflection steps from root to tip for the rotation-minimising
        frame (the law knots are always steps too).
    """

    def __init__(self, geo, *, h: Optional[float] = None, n_steps: int = 2000) -> None:
        self.geo = geo
        zst = np.asarray([s.z for s in geo.stations], float)
        self.z_root, self.z_tip = float(zst[0]), float(zst[-1])
        self.length = self.z_tip - self.z_root
        self.h = 1e-4 * self.length if h is None else float(h)
        self._offset_laws = _offset_laws(geo)
        self._twist_law = _twist_law(geo)
        knots = [zst]
        for law in self._offset_laws or ():
            if hasattr(law, "z"):
                knots.append(np.asarray(law.z, float))
        grid = np.unique(np.concatenate([np.linspace(self.z_root, self.z_tip, int(n_steps) + 1), *knots]))
        self._grid = grid[(grid >= self.z_root) & (grid <= self.z_tip)]
        self._grid_rmf: Optional[np.ndarray] = None
        self._grid_s: Optional[np.ndarray] = None

    # -- the curve ---------------------------------------------------------

    @property
    def analytic(self) -> bool:
        """True when the offsets are laws the kernel differentiates itself."""
        return self._offset_laws is not None

    def _check(self, z) -> np.ndarray:
        zq = np.atleast_1d(np.asarray(z, float)).ravel()
        tol = 1e-12 * max(1.0, abs(self.z_root), abs(self.z_tip))
        if zq.size and (zq.min() < self.z_root - tol or zq.max() > self.z_tip + tol):
            raise ValueError(f"z must lie inside the blade's stations ({self.z_root} to {self.z_tip})")
        return np.clip(zq, self.z_root, self.z_tip)

    def _offsets(self, z: np.ndarray) -> np.ndarray:
        if self._offset_laws is not None and getattr(self.geo, "_section_samples", None) is None:
            return np.column_stack([np.asarray(law(z), float).reshape(-1) for law in self._offset_laws])
        return np.asarray(self.geo.interpolate_many(z)[3], float).reshape(-1, 2)

    def point(self, z) -> np.ndarray:
        """Axis points ``r(z)``, ``(n, 3)``.

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.

        Returns
        -------
        ndarray
            Axis points in xyz, shape (n, 3).
        """
        zq = self._check(z)
        return np.column_stack([self._offsets(zq), zq])

    def derivative(self, z, order: int = 1) -> np.ndarray:
        """``d^order r / dz^order``, ``(n, 3)``; ``order`` is 1 or 2.

        A spline offset (decision 0034) is C2; a PCHIP one, built by hand, is only
        C1 and its second derivative may jump at its knots; a
        linear one is zero inside each bay and its slope jumps at the knots
        (:meth:`kinks`). At a knot the bay to the right is used.

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.
        order : int, optional
            1 or 2 (default 1).

        Returns
        -------
        ndarray
            The derivative with respect to z, shape (n, 3).

        Raises
        ------
        ValueError
            If ``order`` is not 1 or 2.
        """
        if order not in (1, 2):
            raise ValueError("order must be 1 or 2")
        zq = self._check(z)
        if self._offset_laws is not None:
            o = np.column_stack([_law_derivative(law, zq, order) for law in self._offset_laws])
        else:
            h = self.h
            lo = np.clip(zq - h, self.z_root, self.z_tip)
            hi = np.clip(zq + h, self.z_root, self.z_tip)
            if order == 1:
                o = (self._offsets(hi) - self._offsets(lo)) / (hi - lo)[:, None]
            else:
                mid = 0.5 * (lo + hi)
                half = 0.5 * (hi - lo)
                o = (self._offsets(hi) - 2.0 * self._offsets(mid) + self._offsets(lo)) / (half**2)[:, None]
        last = np.ones(len(zq)) if order == 1 else np.zeros(len(zq))
        return np.column_stack([o, last])

    def tangent(self, z) -> np.ndarray:
        """Unit tangent ``e3``, ``(n, 3)``.

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.

        Returns
        -------
        ndarray
            Unit tangents, shape (n, 3).
        """
        d1 = self.derivative(z, 1)
        return d1 / np.linalg.norm(d1, axis=1)[:, None]

    def ds_dz(self, z) -> np.ndarray:
        """Arc length per unit z, ``|r'(z)|``.

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.

        Returns
        -------
        ndarray
            Arc length per unit z, shape (n,).
        """
        return np.linalg.norm(self.derivative(z, 1), axis=1)

    def curvature(self, z) -> np.ndarray:
        """Curvature ``|r' x r''| / |r'|^3`` (1/m).

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.

        Returns
        -------
        ndarray
            Curvature in 1/m, shape (n,).
        """
        d1, d2 = self.derivative(z, 1), self.derivative(z, 2)
        return np.linalg.norm(np.cross(d1, d2), axis=1) / np.linalg.norm(d1, axis=1) ** 3

    def slope_deg(self, z) -> np.ndarray:
        """Angle between the tangent and ``+z``, degrees.

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.

        Returns
        -------
        ndarray
            Tangent angle from +z in degrees, shape (n,).
        """
        return np.degrees(np.arccos(np.clip(self.tangent(z)[:, 2], -1.0, 1.0)))

    def kinks(self) -> list[tuple[float, float]]:
        """``(z, angle in degrees)`` at every interior knot where the tangent jumps.

        Empty for a C1 axis (PCHIP or constant offsets). A linear offset law
        (``span_interp="linear"``, or ``"auto"`` where its knots fail the
        density check) kinks at each knot whose two bays differ in slope. For a
        callable offset the kernel cannot tell and returns an empty list.

        Returns
        -------
        list of tuple of float
            ``(z, angle_deg)`` per kinked knot, root to tip.
        """
        from implicit_geometry_kernel.structure.laws import TableLaw

        laws = self._offset_laws or ()
        zk = sorted({float(v) for law in laws if isinstance(law, TableLaw) for v in law.z[1:-1]})
        out = []
        for z in zk:
            if not self.z_root < z < self.z_tip:
                continue
            eps = 1e-9 * max(1.0, self.length)
            a, b = self.tangent([z - eps])[0], self.tangent([z])[0]
            ang = float(np.degrees(np.arccos(np.clip(a @ b, -1.0, 1.0))))
            if ang > 1e-9:
                out.append((z, ang))
        return out

    @property
    def is_c1(self) -> Optional[bool]:
        """True for a C1 axis, False when it has kinks, None for a callable offset."""
        if self._offset_laws is None:
            return None
        return not self.kinks()

    # -- arc length --------------------------------------------------------

    def _arc_grid(self) -> np.ndarray:
        if self._grid_s is None:
            g = self._grid
            # three-point Gauss-Legendre on each step of the grid
            xg = np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)])
            wg = np.array([5.0, 8.0, 5.0]) / 9.0
            half = 0.5 * np.diff(g)
            mid = 0.5 * (g[1:] + g[:-1])
            pts = (mid[:, None] + half[:, None] * xg[None, :]).ravel()
            f = self.ds_dz(pts).reshape(-1, 3)
            seg = half * (f @ wg)
            self._grid_s = np.concatenate([[0.0], np.cumsum(seg)])
        return self._grid_s

    def arc_length(self, z) -> np.ndarray:
        """Axis arc length from the root, ``s(z)``.

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.

        Returns
        -------
        ndarray
            Arc length from the root in metres, shape (n,).
        """
        zq = self._check(z)
        g, sg = self._grid, self._arc_grid()
        k = np.clip(np.searchsorted(g, zq, side="right") - 1, 0, g.size - 2)
        xg = np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)])
        wg = np.array([5.0, 8.0, 5.0]) / 9.0
        half = 0.5 * (zq - g[k])
        mid = 0.5 * (zq + g[k])
        f = self.ds_dz((mid[:, None] + half[:, None] * xg[None, :]).ravel()).reshape(-1, 3)
        return sg[k] + half * (f @ wg)

    def z_at(self, s) -> np.ndarray:
        """The span position at arc length ``s`` from the root (inverse of :meth:`arc_length`).

        Parameters
        ----------
        s : float or array_like
            Arc lengths from the root in metres, within ``[0, arc_length(z_tip)]``.

        Returns
        -------
        ndarray
            Span positions z, shape (n,).
        """
        sq = np.atleast_1d(np.asarray(s, float)).ravel()
        sg = self._arc_grid()
        if sq.size and (sq.min() < -_TOL.coincident or sq.max() > sg[-1] + _TOL.coincident * max(1.0, abs(sg[-1]))):
            raise ValueError(f"s must lie in [0, {sg[-1]}]")
        z = np.interp(sq, sg, self._grid)
        for _ in range(3):
            z = np.clip(z - (self.arc_length(z) - sq) / self.ds_dz(z), self.z_root, self.z_tip)
        return z

    # -- frames ------------------------------------------------------------

    def _reflect(self, x0, t0, r0, x1, t1):
        v1 = x1 - x0
        c1 = v1 @ v1
        if c1 <= 0.0:
            return r0
        rl = r0 - (2.0 / c1) * (v1 @ r0) * v1
        tl = t0 - (2.0 / c1) * (v1 @ t0) * v1
        v2 = t1 - tl
        c2 = v2 @ v2
        r = rl - (2.0 / c2) * (v2 @ rl) * v2 if c2 > 1e-30 else rl
        r = r - (r @ t1) * t1
        return r / np.linalg.norm(r)

    def _rmf_grid(self) -> np.ndarray:
        if self._grid_rmf is None:
            g = self._grid
            x, t = self.point(g), self.tangent(g)
            r = np.array([1.0, 0.0, 0.0]) - t[0, 0] * t[0]
            r /= np.linalg.norm(r)
            u1 = np.empty((g.size, 3))
            u1[0] = r
            for i in range(g.size - 1):
                u1[i + 1] = self._reflect(x[i], t[i], u1[i], x[i + 1], t[i + 1])
            self._grid_rmf = u1
        return self._grid_rmf

    def rmf(self, z) -> np.ndarray:
        """Untwisted rotation-minimising frames, rows ``u1``, ``u2``, ``e3``, ``(n, 3, 3)`` (R8.26).

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.

        Returns
        -------
        ndarray
            Frames, one row per axis vector, rows in xyz, shape (n, 3, 3).
        """
        zq = self._check(z)
        g, u = self._grid, self._rmf_grid()
        k = np.clip(np.searchsorted(g, zq, side="right") - 1, 0, g.size - 1)
        x0, t0 = self.point(g[k]), self.tangent(g[k])
        x1, t1 = self.point(zq), self.tangent(zq)
        u1 = np.array([self._reflect(x0[i], t0[i], u[k[i]], x1[i], t1[i]) for i in range(zq.size)])
        return np.stack([u1, np.cross(t1, u1), t1], axis=1)

    def placed_twist(self, z) -> np.ndarray:
        """The placed twist ``tau`` in radians (nose up positive; ``twist_sense`` applied).

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.

        Returns
        -------
        ndarray
            Placed twist in radians, shape (n,).
        """
        zq = self._check(z)
        if self._twist_law is not None and getattr(self.geo, "_section_samples", None) is None:
            tw = np.asarray(self._twist_law(zq), float).reshape(-1)
        else:
            tw = np.asarray(self.geo.interpolate_many(zq)[1], float)
        return np.radians([self.geo._placement_twist(float(v)) for v in tw])

    def _twist_rate_dz(self, z: np.ndarray) -> np.ndarray:
        """d(placed twist)/dz in rad/m."""
        sign = 1.0 if getattr(self.geo, "twist_sense", "nose_up") != "nose_down" else -1.0
        if self._twist_law is not None:
            return sign * np.radians(_law_derivative(self._twist_law, z, 1))
        h = self.h
        lo = np.clip(z - h, self.z_root, self.z_tip)
        hi = np.clip(z + h, self.z_root, self.z_tip)
        return (self.placed_twist(hi) - self.placed_twist(lo)) / (hi - lo)

    # -- the section twist (decision 0035) --------------------------------

    def _rate(self, lookup_name: str, column: int, z: np.ndarray) -> np.ndarray:
        """d/dz of the chord (``column`` 0) or pitch-axis (2) law: analytic where it is a law."""
        laws = getattr(getattr(self.geo, lookup_name, None), "span_laws", None)
        if laws is not None and getattr(self.geo, "_section_samples", None) is None:
            try:
                return np.asarray(_law_derivative(laws[0], z, 1), float).reshape(-1)
            except TypeError:
                pass
        h = self.h
        lo = np.clip(z - h, self.z_root, self.z_tip)
        hi = np.clip(z + h, self.z_root, self.z_tip)
        v_lo = np.asarray(self.geo.interpolate_many(lo)[column], float).reshape(-1)
        v_hi = np.asarray(self.geo.interpolate_many(hi)[column], float).reshape(-1)
        return (v_hi - v_lo) / (hi - lo)

    def _chord_line(self, z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Placed leading and trailing ends of the chord line at each ``z`` and their z-derivatives.

        Both ``(n, 2, 3)``, leading end first: the two rulings ``section_at`` places
        the chord line with. Outside the blade they run on along their end tangents,
        so a plane through a root or tip axis point still meets them.
        """
        zq = np.asarray(z, float).reshape(-1)
        zc = np.clip(zq, self.z_root, self.z_tip)
        chord, _twist, pitch = (np.asarray(v, float).reshape(-1) for v in self.geo.interpolate_many(zc)[:3])
        tau = self.placed_twist(zc)
        dtau = self._twist_rate_dz(zc)
        off = self.point(zc)[:, :2]
        doff = self.derivative(zc, 1)[:, :2]
        dchord = self._rate("_chord", 0, zc)
        dpitch = self._rate("_pitch", 2, zc)
        ends = np.array([0.0, 1.0])[None, :]
        lx = (ends - pitch[:, None]) * chord[:, None]
        dlx = -dpitch[:, None] * chord[:, None] + (ends - pitch[:, None]) * dchord[:, None]
        c, s = np.cos(tau)[:, None], np.sin(tau)[:, None]
        p = np.stack([c * lx + off[:, :1], -s * lx + off[:, 1:], np.broadcast_to(zc[:, None], lx.shape)], axis=-1)
        dp = np.stack([-s * dtau[:, None] * lx + c * dlx + doff[:, :1],
                       -c * dtau[:, None] * lx - s * dlx + doff[:, 1:],
                       np.ones_like(lx)], axis=-1)
        return p + (zq - zc)[:, None, None] * dp, dp

    def _section_twist(self, zq: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """The section twist and its z-derivative at axis points ``zq`` (decision 0035).

        The twist is the angle of the chord line in the plane normal to the axis,
        from the rotation-minimising ``u1``: where the leading- and trailing-edge
        rulings meet that plane, as the normal cut measures it. Its rate
        follows by differentiating the two meeting points with the plane.
        """
        r0, d1, d2 = self.point(zq), self.derivative(zq, 1), self.derivative(zq, 2)
        speed = np.linalg.norm(d1, axis=1)
        t = d1 / speed[:, None]
        dt = (d2 - np.sum(d2 * t, axis=1)[:, None] * t) / speed[:, None]  # dt/dz
        base = self.rmf(zq)
        u1, u2 = base[:, 0], base[:, 1]
        du1 = -np.sum(u1 * dt, axis=1)[:, None] * t
        du2 = np.cross(dt, u1) + np.cross(t, du1)
        zz = np.stack([zq, zq], axis=1)  # where each ruling meets the plane
        tol = 1e-14 * max(1.0, abs(self.z_root), abs(self.z_tip))
        for _ in range(20):
            p_l, dp_l = self._chord_line(zz[:, 0])
            p_t, dp_t = self._chord_line(zz[:, 1])
            p = np.stack([p_l[:, 0], p_t[:, 1]], axis=1)
            dp = np.stack([dp_l[:, 0], dp_t[:, 1]], axis=1)
            g = np.einsum("nej,nj->ne", p - r0[:, None, :], t)
            step = g / np.einsum("nej,nj->ne", dp, t)
            zz = zz - step
            if np.max(np.abs(step)) <= tol:
                break
        p_l, dp_l = self._chord_line(zz[:, 0])
        p_t, dp_t = self._chord_line(zz[:, 1])
        p = np.stack([p_l[:, 0], p_t[:, 1]], axis=1)
        dp = np.stack([dp_l[:, 0], dp_t[:, 1]], axis=1)
        # the plane moves with z: d(meeting z)/dz from (P(z_e) - r(z)) . t(z) = 0
        g_z = -np.sum(d1 * t, axis=1)[:, None] + np.einsum("nej,nj->ne", p - r0[:, None, :], dt)
        dz_e = -g_z / np.einsum("nej,nj->ne", dp, t)
        dpoint = dp * dz_e[:, :, None]
        c = p[:, 1] - p[:, 0]
        dc = dpoint[:, 1] - dpoint[:, 0]
        a, b = np.sum(c * u1, axis=1), np.sum(c * u2, axis=1)
        da = np.sum(dc * u1, axis=1) + np.sum(c * du1, axis=1)
        db = np.sum(dc * u2, axis=1) + np.sum(c * du2, axis=1)
        tau = -np.arctan2(b, a)
        dtau = -(a * db - b * da) / (a * a + b * b)
        return tau, dtau

    def section_twist(self, z) -> np.ndarray:
        """The section twist in radians: the chord line's angle in the plane normal to the axis (decision 0035).

        Measured from the rotation-minimising ``u1``, with the same sign as
        :meth:`placed_twist`; it is the twist the normal cut recovers.
        On a straight axis it equals :meth:`placed_twist`; on a bent one it differs
        from it, and it is the twist :meth:`frames` turns the frame by.

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.

        Returns
        -------
        ndarray
            Section twist in radians, shape (n,).
        """
        return self._section_twist(self._check(z))[0]

    def section_twist_rate(self, z) -> np.ndarray:
        """d(:meth:`section_twist`)/ds in rad per metre of axis arc (decision 0035).

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.

        Returns
        -------
        ndarray
            Twist rate in rad/m of arc, shape (n,).
        """
        zq = self._check(z)
        return self._section_twist(zq)[1] / self.ds_dz(zq)

    def frames(self, z) -> AxisFrames:
        """Rotation-minimising frames turned by the section twist, with the analytic Darboux vector (R8.27).

        The twist is :meth:`section_twist`, the chord angle in the plane normal to
        the axis (decision 0035), so ``kappa[:, 2]`` is minus its rate along the arc.

        Parameters
        ----------
        z : float or array_like
            Span positions in metres, within the blade.

        Returns
        -------
        AxisFrames
            Points, frames (rows in xyz), Darboux vectors ``kappa`` (in the section
            frame D), ``ds_dz`` and arc length at ``z``.
        """
        zq = self._check(z)
        base = self.rmf(zq)
        tau, dtau_dz = self._section_twist(zq)
        frame = _rotate_about(base[:, 2], base[:, 0], tau)
        d1, d2 = self.derivative(zq, 1), self.derivative(zq, 2)
        speed = np.linalg.norm(d1, axis=1)
        t = d1 / speed[:, None]
        dt_ds = (d2 - np.sum(d2 * t, axis=1)[:, None] * t) / (speed**2)[:, None]
        omega = np.cross(t, dt_ds)  # angular velocity of the RMF, normal to t
        kappa = np.column_stack([
            np.sum(omega * frame[:, 0], axis=1),
            np.sum(omega * frame[:, 1], axis=1),
            -dtau_dz / speed,
        ])
        return AxisFrames(zq.copy(), self.point(zq), frame, kappa, speed, self.arc_length(zq), "rmf")


def reference_axis(geo, *, h: Optional[float] = None, n_steps: int = 2000) -> ReferenceAxis:
    """The blade's reference axis (decision 0024). See :class:`ReferenceAxis`.

    Parameters
    ----------
    geo : BladeGeometry
        The blade.
    h : float, optional
        Difference step in metres for offset laws without analytic derivatives (default
        1e-4 of the blade length).
    n_steps : int, optional
        Double-reflection steps from root to tip for the rotation-minimising frame
        (default 2000; law knots are always steps too).

    Returns
    -------
    ReferenceAxis
        The axis of ``geo``.
    """
    return ReferenceAxis(geo, h=h, n_steps=n_steps)


# ----------------------------------------------------------------------------- projected frames


def _state(geo, z: float) -> tuple[np.ndarray, np.ndarray]:
    _, twist, _, offset, _ = geo.interpolate(float(z))
    placed = geo._placement_twist(float(twist)) if hasattr(geo, "_placement_twist") else float(twist)
    tau = np.radians(placed)
    point = np.array([float(offset[0]), float(offset[1]), float(z)])
    chord = np.array([np.cos(tau), -np.sin(tau), 0.0])  # the local +x (towards the TE) as placed
    return point, chord


def _frame(point_m, point_p, chord, h2: float) -> np.ndarray:
    t = (point_p - point_m) / h2
    e3 = t / np.linalg.norm(t)
    e1 = chord - (chord @ e3) * e3
    e1 = e1 / np.linalg.norm(e1)
    return np.stack([e1, np.cross(e3, e1), e3])


def _projected_frames(geo, zq: np.ndarray, h: Optional[float]) -> AxisFrames:
    zst = np.asarray([s.z for s in geo.stations], float)
    length = float(zst[-1] - zst[0])
    base = 1e-4 * length if h is None else float(h)
    n = zq.size
    point = np.empty((n, 3))
    frame = np.empty((n, 3, 3))
    kappa = np.empty((n, 3))
    ds_dz = np.empty(n)
    for i, z in enumerate(zq):
        k = int(np.clip(np.searchsorted(zst, z, side="right") - 1, 0, zst.size - 2))
        lo, hi = float(zst[k]), float(zst[k + 1])
        step = min(base, 0.25 * (hi - lo))
        zc = float(np.clip(z, lo + 2 * step, hi - 2 * step)) if hi - lo > 4 * step else 0.5 * (lo + hi)
        # Frames at zc - step and zc + step, each from its own central difference.
        samples = {}
        for off in (-2, -1, 0, 1, 2):
            samples[off] = _state(geo, zc + off * step)
        f_m = _frame(samples[-2][0], samples[0][0], samples[-1][1], 2 * step)
        f_p = _frame(samples[0][0], samples[2][0], samples[1][1], 2 * step)
        p0, c0 = _state(geo, float(z))
        pm, _ = _state(geo, max(lo, float(z) - step))
        pp, _ = _state(geo, min(hi, float(z) + step))
        f0 = _frame(pm, pp, c0, (min(hi, float(z) + step) - max(lo, float(z) - step)))
        dz_ds = 1.0 / np.linalg.norm((samples[1][0] - samples[-1][0]) / (2 * step))
        d_frame = (f_p.T - f_m.T) / (2 * step) * dz_ds  # dR/ds, columns e1 e2 e3
        w = f0 @ d_frame  # R^T dR/ds with R = f0.T
        w = 0.5 * (w - w.T)
        kappa[i] = (w[2, 1], w[0, 2], w[1, 0])
        point[i], frame[i], ds_dz[i] = p0, f0, 1.0 / dz_ds
    return AxisFrames(zq.copy(), point, frame, kappa, ds_dz, None, "projected")


def reference_axis_frames(geo, zs: Sequence[float], *, h: float | None = None,
                          frame: str = "rmf") -> AxisFrames:
    """Frames and Darboux vectors of the blade reference axis at ``zs``.

    Parameters
    ----------
    geo:
        A blade (``BladeGeometry``).
    zs:
        Span positions inside the blade.
    h:
        Difference step in metres (default: 1e-4 of the blade length, and at
        most a quarter of the bay holding each ``z``), for the projected frame
        and for laws without analytic derivatives.
    frame:
        ``"rmf"``: the rotation-minimising frame turned by the section twist
        (decision 0035),
        with the analytic Darboux vector (R8.26, R8.27; decision 0024).
        ``"projected"``: the placed chord direction projected normal to the
        tangent (R8.23), differentiated by central differences inside the
        station bay that holds ``z``. The default is ``"rmf"`` since 0.9.9
        (it was ``"projected"`` before).
    """
    if frame not in FRAMES:
        raise ValueError(f"frame must be one of {FRAMES}; got {frame!r}")
    zst = np.asarray([s.z for s in geo.stations], float)
    zq = np.asarray(zs, float).ravel()
    if zq.size and (zq.min() < zst[0] - _TOL.coincident or zq.max() > zst[-1] + _TOL.coincident):
        raise ValueError("zs must lie inside the blade's stations")
    if frame == "rmf":
        return reference_axis(geo, h=h).frames(zq)
    out = _projected_frames(geo, zq, h)
    return AxisFrames(out.z, out.point, out.frame, out.kappa, out.ds_dz,
                      reference_axis(geo, h=h).arc_length(zq) if zq.size else zq.copy(), "projected")


__all__ = ["AxisFrames", "FRAME_FLIP_RELEASE", "ReferenceAxis", "reference_axis", "reference_axis_frames"]
