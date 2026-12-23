"""A section is a probe of the blade field; it returns a section jet (decision 0041).

``probe(field, s, plane)`` reads the blade field at arc length ``s`` along the reference
axis (decision 0044) and returns a :class:`SectionJet`. The plane is the authored
constant-``z`` plane (``"z"``) or the plane through the axis point normal to the axis
(``"normal"``, decision 0024). The jet carries

1. its placement: axis point, frame with the measured twist, Darboux vector, ``ds/dz``;
2. its walls: every run of the shell graph as a curve in the plane, with its arc
   parameter ``t``, arc length ``a`` in metres (decision 0037), unit tangent and signed
   curvature; and the mid-surface graph a section model reads (``mid_surface()``,
   ``wall(label)``), every vertex on the field;
3. through the wall: :meth:`SectionJet.layer_assignment` and :meth:`SectionJet.point_layers`
   give each segment's or point's layer intervals (decision 0036) for the caller's extents;
4. cells and integrals: the closed cell wall loops on the field, and the thin-wall
   integrals of the jet's own walls (area, centroid, second moments);
5. rates: :meth:`SectionJet.rates`, each run point's span rate split into its normal,
   tangential and shape parts, and the placement's screw (plan CR10), and the second
   span rates of the points and the wall gauges (plan CR10c);
6. topology context: the runs at ``s``, the nearest events either side, and whether
   ``s`` lies inside an event's bracket (the jet then reads the nearer side);
7. provenance: the source, the gap to the builder in its bay, the stations used.

Coordinates. On the ``"z"`` plane a jet's points are blade-frame ``x, y``, as a
``section_at`` cut's are. On the ``"normal"`` plane they are coordinates along the
plane's rotation-minimising basis ``u1, u2`` measured from the axis point, as a
:class:`~implicit_geometry_kernel.blade.NormalSectionCut`'s are;
:meth:`SectionJet.to_blade` places either in the blade frame. On a straight axis the two
planes give the same section, measured from different origins.

The walls' kinds, labels and thicknesses (``wall``, ``walls``), the cut's structure and
the layer report come from the builder's ``z`` cut at the axis point: the field moves
positions, not structure. A section model that reads ``SectionCut.mid_surface()`` reads a
jet the same way; ``SECTION_JET_VERSION`` names the protocol.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Any, Callable, ClassVar, Mapping, Sequence, Tuple

import numpy as np

from implicit_geometry_kernel.integration import ThinWallIntegrals, strip_integrals
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL
from implicit_geometry_kernel.blade.field import BladeField, FieldEvent, spline_derivatives
from implicit_geometry_kernel.blade.patch import _dedupe
from implicit_geometry_kernel.blade.reference_axis import reference_axis
from implicit_geometry_kernel.blade.skeleton import field_runs, run_t
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__ = [
    "SECTION_JET_VERSION",
    "JetCell",
    "JetRegion",
    "JetRates",
    "RunRates",
    "JetPlacement",
    "JetProvenance",
    "JetRun",
    "JetTopology",
    "PointRecord",
    "SectionJet",
    "probe",
]

SECTION_JET_VERSION = (0, 9)
"""Version of the section-jet protocol: (major, minor). Minors add members.

0.1: placement, ``mid_surface()``, ``wall()``, provenance (plan CR7s).
0.2: the normal plane, runs with arc length, tangent and curvature, cells, wall
integrals, layer reports, topology context (plan CR9).
0.3: ``rates()`` on the ``z`` plane, with the screw (plan CR10).
0.4: ``point_record()``, points of a run with the through-thickness metric (plan CR8).
0.5: ``rates()`` on the normal plane, in the moving basis (plan CR10b).
0.6: ``RunRates.thickness``, the rate of each run's wall gauge (plan CR10, gap G33).
0.7: ``regions()``, the section's solid regions by partition (plan CR9).
0.8: ``RunRates.second``, ``shape_second`` and ``thickness_second``, the second span rates
(plan CR10c).
0.9: ``integrals()`` integrates each layer at its own depth, with ``eccentric=False`` for
the sums on the mid-surface (BG-116); a jet keeps its wall gauges, so one loaded from an
archive answers ``integrals()`` (BG-120).
"""


@dataclass(frozen=True)
class JetPlacement:
    """Where the section sits: on the axis at ``s`` with its frame (decisions 0035, 0044).

    ``frame`` rows are ``d1`` (chord direction, measured twist), ``d2`` and ``d3`` (the
    axis tangent), in the kernel's Cartesian order ``xyz``: they are the axis section
    frame D. ``kappa`` is the Darboux vector in D per metre of arc, so
    ``frames.typed_field(placement, "kappa").to("B")`` reads it in B (``FIELD_FRAMES``,
    plan CR14). ``basis`` rows are the plane's coordinate axes and its normal, in
    ``xyz``; ``origin`` the point plane coordinates are measured from (see
    :meth:`SectionJet.to_blade`).
    """

    FIELD_FRAMES: ClassVar[dict] = {
        "point": ("xyz", "point", "m"), "frame": ("xyz", "vector", "1"), "kappa": ("D", "pseudo", "1/m"),
        "origin": ("xyz", "point", "m"), "basis": ("xyz", "vector", "1"),
    }
    FIELD_ATLAS: ClassVar[dict] = {"D": "frame"}

    s: float
    z: float
    point: np.ndarray
    frame: np.ndarray
    kappa: np.ndarray
    ds_dz: float
    origin: np.ndarray = field(default_factory=lambda: np.zeros(3))
    basis: np.ndarray = field(default_factory=lambda: np.eye(3))


@dataclass(frozen=True)
class JetProvenance:
    """Where the jet's numbers come from.

    ``source`` is ``"field"``. ``gap_bound_m`` is the largest gap between the field and
    the builder measured in the bay holding ``z``; it is zero at a station on the ``z``
    plane. ``stations`` are the bay's two stations. ``unmatched`` counts wall vertices
    that lie on no run of the shell graph and keep the builder's position.
    """

    source: str
    gap_bound_m: float
    stations: tuple[float, float]
    fidelity: float
    unmatched: int = 0
    record: Any = field(default=None, compare=False, repr=False)
    """The kernel-wide :class:`~implicit_geometry_kernel.provenance.Provenance` (decision
    0047): versions, tolerance set, events, ``inputs_digest`` (the blade's geometry
    digest at its defining stations) and the probe key ``{s, z, plane}`` in ``details``,
    so the jet can be made again with ``probe(field, s, plane=plane)``."""


@dataclass(frozen=True)
class JetRun:
    """One run of the shell graph in the jet's plane (decision 0037 for ``a``).

    ``points`` ``(n, 2)`` are in plane coordinates, ``t`` their normalised arc parameter on
    the builder's run, ``a`` the arc length in metres along the jet's own polyline from
    the run's first point. ``tangent`` is the unit tangent and ``curvature`` the signed
    curvature (positive turning anticlockwise in the plane) of the cubic through the
    points. ``z`` is each point's span position (constant on the ``z`` plane).
    """

    name: str
    surface: str
    kind: str
    points: np.ndarray
    t: np.ndarray
    a: np.ndarray
    tangent: np.ndarray
    curvature: np.ndarray
    z: np.ndarray

    @property
    def length(self) -> float:
        return float(self.a[-1]) if self.a.size else 0.0


@dataclass(frozen=True)
class JetCell:
    """A closed cell of the section: its wall-loop polygon on the field and its walls."""

    id: int
    points: np.ndarray  # (n, 2), first point repeated at the end
    area: float
    wall_labels: tuple[str, ...]


@dataclass(frozen=True)
class JetRegion:
    """One solid region of the jet's section, with its own section properties (decisions 0040, 0042).

    The regions are the cut's exact solid split by shell-graph partition
    (:func:`~implicit_geometry_kernel.blade.solid_regions`), in plane coordinates.
    ``area``, ``centroid`` and the second moments ``ixx``, ``iyy``, ``ixy`` (about the
    region's own centroid: the integrals of ``y^2``, ``x^2`` and ``x y`` over its area)
    are the boundary (Green) integrals of its rings, the shoelace values. ``layers``
    are the partition's layer keys, never a laminate. ``rings`` are its outer rings
    then holes, ``(n, 2)`` each, in plane coordinates.
    """

    name: str
    kind: str
    layers: tuple[str, ...]
    area: float
    centroid: tuple[float, float]
    ixx: float
    iyy: float
    ixy: float
    rings: Tuple[Any, ...]


@dataclass(frozen=True)
class RunRates:
    """Span rates of one run at its points, per metre of axis arc (decision 0041, plan CR10).

    ``total`` ``(n, 2)`` is ``d(x, y)/ds`` of each point at fixed ``t`` in plane
    coordinates. ``normal`` is its component along the run's in-plane normal (the left
    normal of ``tangent``), the part no reparametrisation changes; ``tangential`` the
    rest, which only says how ``t`` slides. ``shape`` is ``total`` minus the rigid motion
    of the section's frame (the screw), the rate the section itself changes by; its
    normal part is zero on a prismatic blade on a straight axis, whatever its twist. ``ends`` are the full rates at ``t = 0`` and
    ``t = 1``, the velocities of the partition's ends (web feet, cap and band edges).
    ``thickness`` is the rate of the run's wall gauge per metre of axis arc (plan CR10,
    the rest of gap G33), NaN where the run is not on both sides of the jet.

    The second span rates, per square metre of axis arc (plan CR10c): ``second`` ``(n, 2)``
    is ``d2(x, y)/ds2`` of each point at fixed ``t``, ``shape_second`` the same in the
    section's own frame (the frame's rigid motion taken out to second order, so it is
    zero for a prismatic blade turning and bending rigidly), and ``thickness_second`` the
    second rate of the run's wall gauge. A tapered section model reads ``shape`` and
    ``shape_second`` as its nodes' rates and accelerations along the span.
    """

    total: np.ndarray
    normal: np.ndarray
    tangential: np.ndarray
    shape: np.ndarray
    ends: np.ndarray
    thickness: float = float("nan")
    second: np.ndarray | None = None
    shape_second: np.ndarray | None = None
    thickness_second: float = float("nan")


@dataclass(frozen=True)
class JetRates:
    """Span rates of a section jet, per metre of axis arc (decisions 0035, 0041).

    ``screw`` is the rigid rate of the section's placement: the frame's angular
    velocity (in ``xyz``, the basis ``placement.frame``'s rows are given in; its frame
    components are ``placement.kappa``) and the axis point's velocity, the unit
    tangent (R12.5). ``runs`` are each run's point rates.
    """

    screw: Any
    runs: dict[str, RunRates]


@dataclass(frozen=True)
class JetTopology:
    """The topology around ``s`` (decision 0039).

    ``runs`` are the runs the jet reads; ``before`` and ``after`` the nearest events on
    either side, or ``None``; ``one_sided`` is True inside an event's bracket, where the
    jet reads the nearer side.
    """

    runs: tuple[str, ...]
    before: FieldEvent | None
    after: FieldEvent | None
    one_sided: bool


@dataclass(frozen=True)
class PointRecord:
    """Points of one run of a section jet, with what a wall model needs there (decision 0036, plan CR8).

    One entry per ``t``. ``s`` is the jet's axis arc length, ``a`` the arc length in metres
    along the run from its first point (decision 0037), ``x`` the point in plane
    coordinates and ``X`` in blade coordinates. ``tangent`` and ``normal`` are unit
    vectors in the plane: ``normal`` is the laminate normal ``n`` is measured along, out
    of the section on a skin run, the left normal of the run on a web. ``curvature`` is
    signed so that the parallel curve at ``n`` has length ``1 - n κ`` per unit ``a``
    (the through-thickness metric, the shifter of ``SurfaceTensors.offset`` in the plane).
    ``intervals`` holds each point's layers as ``(k, 2)`` intervals of ``n`` when
    extents were given (:func:`point_layers`), else ``None``.
    """

    host: str
    kind: str
    s: float
    t: np.ndarray
    a: np.ndarray
    x: np.ndarray
    X: np.ndarray
    tangent: np.ndarray
    normal: np.ndarray
    curvature: np.ndarray
    intervals: tuple[np.ndarray, ...] | None = None
    layers: tuple[tuple[str, ...], ...] | None = None

    def metric(self, n: Any) -> np.ndarray:
        """``1 - n κ``: length of the parallel curve at ``n`` per unit length of the run."""
        return 1.0 - np.asarray(n, float) * self.curvature

    def band_area(self, n0: Any, n1: Any) -> np.ndarray:
        """Area per unit ``a`` between ``n0`` and ``n1``: ``∫ (1 - n κ) dn``, exact for the metric."""
        a, b = np.asarray(n0, float), np.asarray(n1, float)
        return (b - a) - 0.5 * self.curvature * (b * b - a * a)

    def layer_areas(self) -> tuple[np.ndarray, ...]:
        """Per point, the area per unit ``a`` of each layer interval (needs ``intervals``)."""
        if self.intervals is None:
            raise ValueError("no layer intervals: pass extents to SectionJet.point_record")
        return tuple(
            (iv[:, 1] - iv[:, 0]) - 0.5 * k * (iv[:, 1] ** 2 - iv[:, 0] ** 2)
            for iv, k in zip(self.intervals, self.curvature)
        )


def _inside(polygon: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Even-odd test of points ``q`` ``(n, 2)`` against a closed polygon ``(m, 2)``."""
    x0, y0 = polygon[:-1, 0], polygon[:-1, 1]
    x1, y1 = polygon[1:, 0], polygon[1:, 1]
    out = np.zeros(len(q), bool)
    for i, (qx, qy) in enumerate(q):
        cross = (y0 > qy) != (y1 > qy)
        with np.errstate(divide="ignore", invalid="ignore"):
            xs = x0 + (qy - y0) * (x1 - x0) / (y1 - y0)
        out[i] = bool(np.count_nonzero(cross & (qx < xs)) % 2)
    return out


@dataclass(frozen=True)
class SectionJet:
    """The section of the blade field at ``s`` (decision 0041). See :func:`probe`."""

    s: float
    z: float
    plane: str
    placement: JetPlacement
    provenance: JetProvenance
    cut: Any = field(repr=False)
    _mid: Any = field(repr=False)
    _field: Any = field(default=None, repr=False)
    runs: dict[str, JetRun] = field(default_factory=dict, repr=False)
    cells: Tuple[JetCell, ...] = field(default=(), repr=False)
    topology: JetTopology | None = None
    geo: Any = field(default=None, repr=False)
    version: Tuple[int, int] = SECTION_JET_VERSION
    #: wall gauges by label at the jet's ``z``; kept so a jet loaded from an archive
    #: (without its cut) still answers :meth:`integrals` (BG-120)
    _gauges: dict[str, float] = field(default_factory=dict, repr=False)

    def _source(self, what: str) -> None:
        """Refuse a method that reads the builder cut or the field when the jet has neither."""
        if self.cut is None or self._field is None:
            raise ValueError(f"{what} reads the blade field, which a jet loaded from an archive does not carry; "
                             "probe it again with Archive.reprobe(i)")

    def mid_surface(self) -> Any:
        """The walls as one graph of mid-surface segments, every vertex on the field."""
        return self._mid

    def wall(self, label: str) -> Any:
        """The wall ``label`` (kind, thickness, side) as the builder gives it at ``z``."""
        return self.cut.wall(label)

    @property
    def walls(self) -> tuple[Any, ...]:
        return tuple(self.cut.walls)

    def to_blade(self, xy: Any) -> np.ndarray:
        """Blade-frame points ``(n, 3)`` of plane coordinates ``xy``."""
        q = np.atleast_2d(np.asarray(xy, float))[:, :2]
        if self.plane == "z":
            return np.column_stack([q, np.full(len(q), self.z)])
        b = self.placement.basis
        return self.placement.origin[None, :] + q[:, :1] * b[0][None, :] + q[:, 1:2] * b[1][None, :]

    def rates(self) -> JetRates:
        """Span rates of the section per metre of axis arc (plan CR10, CR10b).

        Each run point's rate at fixed ``t`` is split into its normal and tangential parts
        and, by removing the frame's rigid motion (the screw), into the shape rate.

        On the ``z`` plane the rate is the field's analytic span slope divided by ``ds/dz``,
        in blade ``x, y``. On the normal plane it is the rate of the point's plane
        coordinates as the plane slides along the axis (a centred difference in ``s`` of
        the plane solve, step ``Tolerances.gap``), so it is in the moving, rotation-minimising
        basis: bending of the axis carries no rate there, and the rigid part is the twist
        rate ``κ₃`` turning the section about the axis point. At a station the rates are
        one-sided (the field's bay towards the tip).

        The second rates (plan CR10c): on the ``z`` plane ``second`` is analytic, the
        field's second span derivative and the axis's ``d2z/ds2``; on the normal plane it is
        a second difference of the plane solve (step ``_SECOND_STEP`` of the arc, solved to
        round-off). ``shape_second`` takes out the second difference of the points carried
        rigidly with the axis frames, and ``thickness_second`` is a second difference of
        the builder's gauges. Inside a bay they are smooth; at a station they are one-sided
        and first-order accurate in the step, and a PCHIP field's second rate jumps there.
        """
        from implicit_geometry_kernel.frames.rotations import Screw

        self._source("SectionJet.rates()")
        pl = self.placement
        omega = pl.frame.T @ pl.kappa  # Darboux vector in xyz (the frame's rows are in xyz)
        screw = Screw(omega, pl.frame[2].copy())
        gauge, gauge2 = self._gauge_rates(), self._gauge_second_rates()
        rigid2 = self._rigid_second_rates()
        if self.plane == "normal":
            normal_rates = self._normal_rates()
            second = self._normal_second_rates()
            return JetRates(screw, {k: replace(v, thickness=gauge.get(k, float("nan")), second=second[k],
                                               shape_second=second[k] - rigid2[k],
                                               thickness_second=gauge2.get(k, float("nan")))
                                    for k, v in normal_rates.items()})
        axis = reference_axis(self._field.geo)
        d1, d2 = axis.derivative([self.z], 1)[0], axis.derivative([self.z], 2)[0]
        z_ss = -float(d1 @ d2) / pl.ds_dz ** 4                # d2z/ds2 = -(d|r'|/dz) / |r'|^3
        out: dict[str, RunRates] = {}
        for name, run in self.runs.items():
            x_z = self._field.point_rate(name, run.t, self.z)
            total = x_z / pl.ds_dz
            second = self._field.point_rate2(name, run.t, self.z) / pl.ds_dz ** 2 + x_z * z_ss
            nrm = np.column_stack([-run.tangent[:, 1], run.tangent[:, 0]])
            vn = np.sum(total * nrm, axis=1)
            vt = np.sum(total * run.tangent, axis=1)
            P = np.column_stack([run.points, np.full(len(run.points), self.z)])
            rigid = screw.point_velocity(pl.point, P)
            # the z plane moves at dz/ds = d3_z; a rigidly carried point that runs ahead of it or
            # behind it is followed back to the plane along the axis tangent
            d3 = pl.frame[2]
            rigid_xy = rigid[:, :2] - (rigid[:, 2:3] - d3[2]) * d3[None, :2] / max(d3[2], self._field.tolerances.solve)
            shape = total - rigid_xy
            out[name] = RunRates(total, vn, vt, shape, total[[0, -1]], gauge.get(name, float("nan")),
                                 second, second - rigid2[name], gauge2.get(name, float("nan")))
        return JetRates(screw, out)

    #: step of the second differences, as a fraction of ``max(1, s)`` metres of axis arc
    _SECOND_STEP = 1e-3

    def _second_stencil(self) -> tuple[np.ndarray, float, int]:
        """Three arc lengths a step ``h`` apart for a second difference at ``s``: centred
        inside a bay, one-sided at a station (towards the tip, or the root at the tip),
        so the stencil never crosses a knot. Returns ``(s values, h, index of s)``."""
        fld = self._field
        axis = reference_axis(fld.geo)
        z0, z1 = fld._bay(self.z)
        s0, s1 = (float(v) for v in np.atleast_1d(axis.arc_length([z0, z1])))
        h = min(self._SECOND_STEP * max(1.0, abs(self.s)), 0.25 * (s1 - s0))
        if self.s - h >= s0 and self.s + h <= s1 and self.z not in (z0, z1):
            return np.array([self.s - h, self.s, self.s + h]), h, 1
        if self.s + 2 * h <= s1 + _TOL.coincident:
            return np.array([self.s, self.s + h, self.s + 2 * h]), h, 0
        return np.array([self.s - 2 * h, self.s - h, self.s]), h, 2

    def _second_difference(self, values: list[Any], h: float) -> Any:
        return (values[0] - 2.0 * values[1] + values[2]) / (h * h)

    def _rigid_second_rates(self) -> dict[str, np.ndarray]:
        """``d2/ds2`` of each run point carried rigidly with the axis frames (point and frame
        at each ``s``), read in the plane at that ``s`` as the jet reads its points: on the
        ``z`` plane followed back along the axis tangent, on the normal plane in its
        rotation-minimising basis."""
        fld = self._field
        axis = reference_axis(fld.geo)
        ss, h, _ = self._second_stencil()
        zs = np.asarray(axis.z_at(ss), float)
        fr = axis.frames(zs)
        F0, O0 = self.placement.frame, self.placement.point
        out: dict[str, np.ndarray] = {}
        for name, run in self.runs.items():
            X = self.to_blade(run.points)
            if self.plane == "z":
                X[:, 2] = run.z
            c = (X - O0[None, :]) @ F0.T                      # frame components at s
            q = []
            for k in range(3):
                Xk = fr.point[k][None, :] + c @ fr.frame[k]
                if self.plane == "z":
                    d3 = fr.frame[k][2]
                    Xk = Xk - ((Xk[:, 2] - zs[k]) / max(d3[2], fld.tolerances.solve))[:, None] * d3[None, :]
                    q.append(Xk[:, :2])
                else:
                    u = axis.rmf(zs[k])[0]
                    d = Xk - fr.point[k][None, :]
                    q.append(np.column_stack([d @ u[0], d @ u[1]]))
            out[name] = self._second_difference(q, h)
        return out

    def _normal_second_rates(self) -> dict[str, np.ndarray]:
        """``d2/ds2`` of the normal plane's points: a second difference of the plane solve,
        solved to round-off so the difference carries no solve tolerance."""
        fld = self._field
        axis = reference_axis(fld.geo)
        ss, h, _ = self._second_stencil()
        readers = []
        for s in ss:
            z = float(axis.z_at(float(s))[0])
            reader = _Plane(fld, z, "normal", axis.frames(z).point[0], axis.rmf(z)[0])
            reader.tol = 1e-4 * reader.tol
            readers.append(reader)
        return {name: self._second_difference([r.points(name, run.t)[0] for r in readers], h)
                for name, run in self.runs.items()}

    def _gauge_second_rates(self) -> dict[str, float]:
        """Second rate of each run's wall gauge per square metre of axis arc."""
        fld = self._field
        axis = reference_axis(fld.geo)
        ss, h, _ = self._second_stencil()

        def gauges(s: float) -> dict[str, float]:
            graph = fld.cut(float(axis.z_at(float(s))[0])).shell_graph()
            return {r.name: float(r.thickness) for r in field_runs(graph)}

        g = [gauges(s) for s in ss]
        return {k: self._second_difference([gi[k] for gi in g], h) for k in self.runs if all(k in gi for gi in g)}

    def _gauge_rates(self) -> dict[str, float]:
        """Rate of each run's wall gauge per metre of axis arc (one-sided at a station)."""
        fld = self._field
        h = fld.tolerances.gap * max(1.0, abs(self.z))
        z0, z1 = fld._bay(self.z)
        lo = self.z if self.z in (z0, z1) or self.z - h < fld.stations[0] else self.z - h
        hi = min(self.z + h, fld.stations[-1])
        if hi <= lo:
            lo, hi = max(self.z - h, fld.stations[0]), self.z

        def gauges(z: float) -> dict[str, float]:
            graph = fld.cut(z).shell_graph()
            return {r.name: float(r.thickness) for r in field_runs(graph)}

        a, b = gauges(lo), gauges(hi)
        rate = 1.0 / ((hi - lo) * self.placement.ds_dz)
        return {k: (b[k] - a[k]) * rate for k in self.runs if k in a and k in b}

    def _normal_rates(self) -> dict[str, RunRates]:
        """Rates of a normal-plane jet in its moving basis (plan CR10b)."""
        fld = self._field
        axis = reference_axis(fld.geo)
        s_lo, s_hi = (float(v) for v in np.atleast_1d(axis.arc_length([fld.stations[0], fld.stations[-1]])))
        h = fld.tolerances.gap * max(1.0, abs(self.s))
        z0, z1 = fld._bay(self.z)
        at_station = self.z in (z0, z1)
        lo = self.s if at_station or self.s - h < s_lo else self.s - h
        hi = min(self.s + h, s_hi)

        def reader(s: float) -> _Plane:
            z = float(axis.z_at(float(s))[0])
            return _Plane(fld, z, "normal", axis.frames(z).point[0], axis.rmf(z)[0])

        a, b = reader(lo), reader(hi)
        twist = float(self.placement.kappa[2])
        out: dict[str, RunRates] = {}
        for name, run in self.runs.items():
            total = (b.points(name, run.t)[0] - a.points(name, run.t)[0]) / (hi - lo)
            nrm = np.column_stack([-run.tangent[:, 1], run.tangent[:, 0]])
            rigid = twist * np.column_stack([-run.points[:, 1], run.points[:, 0]])
            out[name] = RunRates(total, np.sum(total * nrm, axis=1), np.sum(total * run.tangent, axis=1),
                                 total - rigid, total[[0, -1]])
        return out

    def layer_assignment(self, extents: Sequence[Any]) -> Any:
        """Each mid-surface segment's layers and thicknesses from ``extents`` (decision 0036).

        Segments are the jet's own, in the same order, so the report binds to
        ``mid_surface().segments`` on either plane.
        """
        from implicit_geometry_kernel.blade.cut_layers import _cut_layer_assignment

        return _cut_layer_assignment(self.cut, self.geo, extents)

    def point_layers(self, extents: Sequence[Any], host: str, t: Any) -> Any:
        """The layers at points ``t`` along run ``host`` (``blade.point_layers``)."""
        from implicit_geometry_kernel.blade.cut_layers import point_layers

        return point_layers(self.cut, self.geo, extents, host, t)

    def point_record(self, host: str, t: Any, extents: Sequence[Any] | None = None) -> PointRecord:
        """Points ``t`` of run ``host`` with arc length, frame, curvature and layers (plan CR8).

        Read from the jet's own run (``runs``) through the same cubic that gives its
        tangent and curvature; ``extents`` adds each point's layer intervals of ``n``
        (``blade.point_layers``, decision 0036), which the record's metric turns into areas.
        """
        run = self.runs[host]
        tq = np.atleast_1d(np.asarray(t, float))
        x, d1, d2 = spline_derivatives(run.t, run.points, tq)
        speed = np.linalg.norm(d1, axis=1)
        tangent = d1 / np.where(speed > 0.0, speed, 1.0)[:, None]
        kappa = (d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]) / np.where(speed > 0.0, speed, 1.0) ** 3
        left = np.column_stack([-tangent[:, 1], tangent[:, 0]])
        sign = np.ones(tq.size)
        if run.kind != "web":
            loop = self._loop_polygon()
            step = max(float(np.ptp(loop, axis=0).max()), 1.0) * self._solve_tol()
            sign = np.where(_inside(loop, x + step * left), -1.0, 1.0)
        normal = left * sign[:, None]
        a = np.interp(tq, run.t, run.a)
        X = self.to_blade(x)
        intervals = layers = None
        if extents is not None:
            pl = self.point_layers(extents, host, tq)
            intervals, layers = tuple(pl.intervals), tuple(pl.layers)
        return PointRecord(host, run.kind, float(self.s), tq, a, x, X, tangent, normal, sign * kappa,
                           intervals, layers)

    def _solve_tol(self) -> float:
        fld = self._field
        return float((fld.tolerances if fld is not None else DEFAULT_TOLERANCES).solve)

    def _loop_polygon(self) -> np.ndarray:
        """The jet's skin loop as a closed polygon in plane coordinates."""
        chain = self.cut.shell_graph().closed_loop_chain()
        if chain is None:
            raise ValueError("the section's skin runs do not close a loop")
        parts = []
        for name, _, rev in chain:
            pts = self.runs[name].points
            parts.append(pts[::-1] if rev else pts)
        ring = np.vstack(parts)
        return np.vstack([ring, ring[:1]])

    def regions(self) -> tuple[JetRegion, ...]:
        """The section's solid regions by partition, with their properties (plan CR9, decision 0042).

        On the ``z`` plane they are the regions of the cut at the jet's ``z``. On the
        normal plane each region of that cut is projected along the axis tangent onto
        the plane, as the jet places a point no run carries: exact for a blade swept
        straight along its axis, and otherwise off by the span rates times a point's
        distance from the plane (``JetProvenance.gap_bound_m`` bounds the cut's own
        distance from the field between stations). The regions tile the material,
        so their areas and first moments add up to the whole section's.
        """
        from implicit_geometry_kernel.blade.solid_regions import solid_regions
        from implicit_geometry_kernel.integration.green import PolygonCurve, raw_moments

        self._source("SectionJet.regions()")
        out = []
        for r in solid_regions(self.cut):
            rings = tuple(self._plane_xy(ring) for ring in r.rings())
            raw = np.zeros(6)
            outer = _outer_index(r.polygon)
            for k, ring in enumerate(rings):
                m = raw_moments(PolygonCurve((ring[:-1] if np.allclose(ring[0], ring[-1]) else ring).tolist()))
                raw += m if (m[0] >= 0.0) == (k in outer) else -m
            area = float(raw[0])
            if area <= 0.0:
                out.append(JetRegion(r.name, r.kind, tuple(r.layers), 0.0, (0.0, 0.0), 0.0, 0.0, 0.0, rings))
                continue
            cx, cy = raw[1] / area, raw[2] / area
            iyy = float(raw[3] - area * cx * cx)
            ixx = float(raw[4] - area * cy * cy)
            ixy = float(raw[5] - area * cx * cy)
            out.append(JetRegion(r.name, r.kind, tuple(r.layers), area, (float(cx), float(cy)), ixx, iyy, ixy,
                                 rings))
        return tuple(out)

    def _plane_xy(self, xy: Any) -> np.ndarray:
        """Blade ``(x, y)`` points of the cut at ``z`` in plane coordinates (projected along the normal)."""
        xy = np.asarray(xy, float)[:, :2]
        if self.plane == "z":
            return xy
        o, b = self.placement.origin, self.placement.basis
        d = np.column_stack([xy, np.full(len(xy), self.z)]) - o
        return np.column_stack([d @ b[0], d @ b[1]])

    def thin_wall_strips(self, *, eccentric: bool = True) -> Tuple[np.ndarray, ...]:
        """The jet's layers as straight strips for :func:`~implicit_geometry_kernel.integration.thin_wall_integrals`.

        Each layer of a wall is a strip at its own depth below the mid-surface: a skin on
        its mid-line, a spar cap half the skin and half its own gauge further in. A web
        stops at the inner face of the wall it stands on, and a layer that ends on a web
        stops at the web's face (R11.12).

        Parameters
        ----------
        eccentric : bool
            ``False`` puts every layer of a segment on the mid-surface and runs the webs
            foot to foot.

        Returns
        -------
        tuple of ndarray
            Start points ``(n, 2)``, end points ``(n, 2)`` and signed thicknesses ``(n,)``
            in plane coordinates, metres; then the directions of the start and end faces,
            ``(n, 2)``, zero where the integration chooses (a mitre or a square end).
        """
        mid = self._mid
        P = np.asarray(mid.points, float)
        if not self._gauges:
            self._source("SectionJet.integrals()")  # an archive written before the gauges were saved
        thick = self._gauges or {w.label: float(w.thickness) for w in self.cut.walls}
        segs = mid.segments
        if eccentric:
            frame = self.placement
            across = np.array([float(frame.frame[1] @ frame.basis[0]), float(frame.frame[1] @ frame.basis[1])])
            a, b, t, _, start_face, end_face = _layer_strips(P, segs, thick, across)
            return a, b, t, start_face, end_face
        a, b = P[[seg.start for seg in segs]], P[[seg.end for seg in segs]]
        return a, b, np.array([sum(thick.get(lab, 0.0) for lab in seg.layers) for seg in segs]), 0.0 * a, 0.0 * a

    def integrals(self, *, eccentric: bool = True) -> ThinWallIntegrals:
        """Thin-wall area, centroid and second moments of the jet's walls (R11.12, R7.24).

        The strips of :meth:`thin_wall_strips`, integrated by the kernel's one thin-wall
        routine: each strip over its thickness, and a layer that continues through a
        point where its mid-line turns is mitred there. The result differs from the exact
        regions (:meth:`regions`) by a relative ``O((t/c)^2)`` with or without caps and
        webs (BG-116).

        ``eccentric=False`` gives the sums on the mid-surface itself: every layer of a
        segment on its mid-line and the webs foot to foot, nothing through the thickness,
        for a consumer that carries the cap eccentricity in its own equations (decision
        0004). That is first order in the gauge where a section has caps or webs.

        Parameters
        ----------
        eccentric : bool
            Whether each layer is integrated at its own depth.

        Returns
        -------
        ThinWallIntegrals
            Area, centroid and centroidal second moments in plane coordinates.
        """
        a, b, t, start_face, end_face = self.thin_wall_strips(eccentric=eccentric)
        return strip_integrals(a, b, t, start_face=start_face, end_face=end_face, through_thickness=eccentric)


def _inside_parity(Q: np.ndarray, A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Whether each point of ``Q`` is inside the closed curve of edges ``A -> B`` (crossing parity)."""
    x, y = Q[:, :1], Q[:, 1:2]
    xa, ya, xb, yb = A[None, :, 0], A[None, :, 1], B[None, :, 0], B[None, :, 1]
    straddle = (ya > y) != (yb > y)
    dy = np.where(straddle, yb - ya, 1.0)
    crossing = xa + (y - ya) * (xb - xa) / dy
    return (np.sum(straddle & (crossing > x), axis=1) % 2) == 1


#: smallest cosine or sine used to carry a depth along a slanted direction (a web foot or a
#: layer end closer to tangent than this is left on the mid-surface)
_MIN_SLANT = 0.2


def _layer_strips(P: np.ndarray, segs: Sequence[Any], thick: Mapping[str, float],
                  across: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """The layers of a mid-surface as strips at their own depths (R11.12): ends, signed gauge, normal, end faces.

    A strip whose trimmed end passes its other end (a segment shorter than the trim) keeps
    its length with a negative gauge, so it takes away from its neighbour what the trim
    still owes. ``across`` is the direction square to the chord in the plane: the end
    face of a layer that stops between webs.
    """
    a = P[[s.start for s in segs]]
    b = P[[s.end for s in segs]]
    skin = np.array([s.kind == "skin" for s in segs], bool)
    d = b - a
    length = np.linalg.norm(d, axis=1)
    tng = d / np.where(length > 0.0, length, 1.0)[:, None]
    nrm = np.column_stack([-tng[:, 1], tng[:, 0]])
    if not skin.any():
        return a, b, np.array([sum(thick.get(lab, 0.0) for lab in s.layers) for s in segs]), nrm, 0.0 * a, 0.0 * a
    # the inward normal of every skin segment: the side of it that is inside the skin loop
    step = DEFAULT_TOLERANCES.solve * float(max(np.ptp(P[:, 0]), np.ptp(P[:, 1])))
    inward = _inside_parity(0.5 * (a + b)[skin] + step * nrm[skin], a[skin], b[skin])
    nin = nrm.copy()
    nin[np.flatnonzero(skin)[~inward]] *= -1.0
    vn = np.zeros_like(P)
    at: dict[int, list[int]] = {}
    for i, s in enumerate(segs):
        if skin[i]:
            for v in (s.start, s.end):
                vn[v] += nin[i]
                at.setdefault(v, []).append(i)
    size = np.linalg.norm(vn, axis=1)
    vn = vn / np.where(size > 0.0, size, 1.0)[:, None]
    foot: dict[int, tuple[float, np.ndarray]] = {}  # skin vertex -> gauge and tangent of the web standing on it
    for i, s in enumerate(segs):
        if not skin[i]:
            for v in (s.start, s.end):
                if v in at:
                    foot[v] = (float(sum(thick.get(lab, 0.0) for lab in s.layers)), tng[i])
    out: list[tuple[np.ndarray, np.ndarray, float, np.ndarray, np.ndarray, np.ndarray]] = []
    none = np.zeros(2)  # an end face left to the integration: a mitre or a square end
    depth: dict[int, float] = {}  # wall depth under each web foot

    def end(i: int, v: int, p: np.ndarray, toward: float, lab: str, z: float) -> tuple[np.ndarray, np.ndarray]:
        """The end at vertex ``v`` of the strip of layer ``lab`` of segment ``i`` at depth ``z``, and its face."""
        others = [j for j in at[v] if j != i]
        through = bool(others) and all(lab in segs[j].layers for j in others)
        if v in foot and not through:
            web_gauge, wt = foot[v]
            wn = np.array([-wt[1], wt[0]])
            den = float(tng[i] @ wn)
            if abs(den) > _MIN_SLANT:  # the layer ends on the web's face
                side = np.sign(toward * den)
                return p + z * nin[i] + (side * 0.5 * web_gauge - z * float(nin[i] @ wn)) / den * tng[i], wt
        # a layer that goes on round the corner ends on the bisector; one that stops there is
        # cut square to the chord, as the section builder cuts it
        return p + z / max(float(vn[v] @ nin[i]), _MIN_SLANT) * vn[v], (vn[v] if through or across is None else across)

    for i, s in enumerate(segs):
        if not skin[i]:
            continue
        gauges = [thick.get(lab, 0.0) for lab in s.layers]  # inside first; the last is the skin
        below = 0.0  # the mid-surface is the skin's mid-line, whatever the shell graph's wall reference
        under = 0.5 * gauges[-1]
        for k in range(len(s.layers) - 1, -1, -1):
            lab, gauge = s.layers[k], float(gauges[k])
            if k < len(s.layers) - 1:
                below = under + 0.5 * gauge
                under += gauge
            if below == 0.0:
                p, q, fp, fq = a[i], b[i], none, none  # the skin: mitred where it turns
            else:
                (p, fp), (q, fq) = end(i, s.start, a[i], 1.0, lab, below), end(i, s.end, b[i], -1.0, lab, below)
            out.append((p, q, gauge * (1.0 if float((q - p) @ tng[i]) >= 0.0 else -1.0), nin[i], fp, fq))
            for v in (s.start, s.end):
                others = [j for j in at[v] if j != i]
                if k == len(s.layers) - 1 or (others and all(lab in segs[j].layers for j in others)):
                    depth[v] = max(depth.get(v, 0.0), under)
    for i, s in enumerate(segs):
        if skin[i]:
            continue
        p, q, fp, fq = a[i].copy(), b[i].copy(), none, none
        for v, toward in ((s.start, 1.0), (s.end, -1.0)):
            if v in at:
                slant = abs(float(tng[i] @ vn[v]))
                if slant > _MIN_SLANT:
                    cut = depth.get(v, 0.0) / slant
                    face = np.array([-vn[v][1], vn[v][0]])  # the wall's inner face, square to its normal
                    if toward > 0.0:
                        p, fp = p + cut * tng[i], face
                    else:
                        q, fq = q - cut * tng[i], face
        gauge = float(sum(thick.get(lab, 0.0) for lab in s.layers))
        out.append((p, q, gauge * (1.0 if float((q - p) @ tng[i]) >= 0.0 else -1.0), nrm[i], fp, fq))
    return tuple(np.array([o[k] for o in out]) for k in range(6))  # type: ignore[return-value]


def _outer_index(geom: Any) -> set[int]:
    """Positions of the outer rings in :meth:`SolidRegion.rings` order (each part: outer, then holes)."""
    idx, k = set(), 0
    for part in (getattr(geom, "geoms", None) or (geom,)):
        if part.is_empty:
            continue
        idx.add(k)
        k += 1 + len(part.interiors)
    return idx


def _match_vertices(points: np.ndarray, graph: Any, tol: float) -> list[tuple[str, float] | None]:
    """For each vertex, a run of the graph it lies on and its ``t`` there."""
    out: list[tuple[str, float] | None] = [None] * len(points)
    if not len(points):
        return out
    for run in field_runs(graph):
        pts = _dedupe(np.asarray(run.points, float)[:, :2])
        tt = run_t(pts)
        d = np.linalg.norm(points[:, None, :] - pts[None, :, :], axis=2)
        k = d.argmin(1)
        hit = d[np.arange(len(points)), k] <= tol
        for i in np.flatnonzero(hit):
            if out[i] is None:
                out[i] = (run.name, float(tt[k[i]]))
    return out


class _Plane:
    """Reads field points in the probe's plane."""

    def __init__(self, fld: BladeField, z: float, plane: str, origin: np.ndarray, basis: np.ndarray) -> None:
        self.fld, self.z, self.plane, self.origin, self.basis = fld, z, plane, origin, basis
        self.lo, self.hi = fld.stations[0], fld.stations[-1]
        self.tol = fld.tolerances.coincident_at(max(abs(self.lo), abs(self.hi), 1.0))

    def points(self, name: str, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Plane coordinates ``(n, 2)`` and span positions ``(n,)`` of run ``name`` at ``t``."""
        t = np.atleast_1d(np.asarray(t, float))
        if self.plane == "z":
            P = self.fld.point(name, t, self.z)
            return P[:, :2], np.full(t.size, self.z)
        xy = np.empty((t.size, 2))
        zz = np.empty(t.size)
        for i, ti in enumerate(t):
            zz[i], P = self._solve(name, float(ti))
            d = P - self.origin
            xy[i] = (float(d @ self.basis[0]), float(d @ self.basis[1]))
        return xy, zz

    def _height(self, name: str, t: float, z: float) -> tuple[float, np.ndarray]:
        P = self.fld.point(name, t, min(max(z, self.lo), self.hi))[0]
        return float((P - self.origin) @ self.basis[2]), P

    def _solve(self, name: str, t: float) -> tuple[float, np.ndarray]:
        """The span position where run ``name`` at ``t`` meets the plane (secant on z)."""
        za = self.z
        fa, Pa = self._height(name, t, za)
        if abs(fa) <= self.tol:
            return za, Pa
        zb = za - fa / max(abs(float(self.basis[2][2])), self.fld.tolerances.solve)
        fb, Pb = self._height(name, t, zb)
        for _ in range(60):
            if abs(fb) <= self.tol or fb == fa:
                break
            zn = zb - fb * (zb - za) / (fb - fa)
            za, fa = zb, fb
            zb = zn
            fb, Pb = self._height(name, t, zb)
        if abs(fb) > 1e3 * self.tol:
            raise ValueError(f"the normal plane at z = {self.z:g} does not meet run {name!r} at t = {t:g} "
                             "inside the field")
        return zb, Pb


def _jet_runs(cut: Any, plane: _Plane, names: tuple[str, ...]) -> dict[str, JetRun]:
    out: dict[str, JetRun] = {}
    graph = cut.shell_graph()
    for run in field_runs(graph):
        if run.name not in names:
            continue
        pts = _dedupe(np.asarray(run.points, float)[:, :2])
        t = run_t(pts)
        xy, zz = plane.points(run.name, t)
        a = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))])
        if t.size >= 2:
            _, d1, d2 = spline_derivatives(t, xy, t)
            speed = np.linalg.norm(d1, axis=1)
            safe = np.where(speed > 0.0, speed, 1.0)
            tangent = d1 / safe[:, None]
            curvature = (d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]) / safe**3
        else:
            tangent, curvature = np.zeros_like(xy), np.zeros(t.size)
        out[run.name] = JetRun(run.name, run.surface, run.kind, xy, t, a, tangent, curvature, zz)
    return out


def _move(points: np.ndarray, matches: list[tuple[str, float] | None], plane: _Plane,
          names: tuple[str, ...], fallback: Callable[[np.ndarray], np.ndarray]) -> tuple[np.ndarray, int]:
    moved = np.array(points, float, copy=True)
    unmatched = 0
    for i, m in enumerate(matches):
        if m is None or m[0] not in names:
            unmatched += 1
            moved[i] = fallback(moved[i])
            continue
        moved[i] = plane.points(m[0], np.array([m[1]]))[0][0]
    return moved, unmatched


def _shoelace(p: np.ndarray) -> float:
    return 0.5 * float(np.sum(p[:-1, 0] * p[1:, 1] - p[1:, 0] * p[:-1, 1]))


def probe(field_: BladeField | Any, s: float, plane: str = "z") -> SectionJet:
    """The section of the blade field at arc length ``s`` from the root (decision 0041).

    ``field_`` is a :class:`~implicit_geometry_kernel.blade.field.BladeField` or a blade,
    for which a field is built with the default tolerances. ``plane`` is ``"z"`` (the
    authored plane) or ``"normal"`` (normal to the reference axis at ``s``).

    ``jet.provenance.record`` is the jet's
    :class:`~implicit_geometry_kernel.provenance.Provenance` (decision 0047).
    """
    if plane not in ("z", "normal"):
        raise ValueError("plane must be 'z' or 'normal'")
    from implicit_geometry_kernel.provenance import _with_summary, blade_events, capture_events, collect_provenance

    fld = field_ if isinstance(field_, BladeField) else BladeField(field_)
    with capture_events() as events:
        jet = _probe(fld, s, plane)
    record = collect_provenance(
        "section_jet",
        inputs_digest=_blade_digest(fld),
        details={"s": jet.s, "z": jet.z, "plane": plane, "jet_version": list(jet.version),
                 "field_stations": len(fld.stations), "gap_bound_m": jet.provenance.gap_bound_m,
                 "unmatched": jet.provenance.unmatched},
        events=blade_events(fld.geo) + _with_summary(events),
        tolerances=fld.tolerances,
    )
    return replace(jet, provenance=replace(jet.provenance, record=record))


def _blade_digest(fld: BladeField) -> str | None:
    """The blade's geometry digest at its defining stations, once per field."""
    cached = getattr(fld, "_igk_inputs_digest", None)
    if cached is None:
        from implicit_geometry_kernel.blade.digest import geometry_digest

        try:
            cached = geometry_digest(fld.geo, tuple(float(st.z) for st in fld.geo.stations))
        except (AttributeError, TypeError):
            cached = ""
        fld._igk_inputs_digest = cached  # type: ignore[attr-defined]
    return cached or None


def _probe(fld: BladeField, s: float, plane: str) -> SectionJet:
    axis = reference_axis(fld.geo)
    z = float(axis.z_at(float(s))[0])
    frames = axis.frames(z)
    if plane == "z":
        origin, basis = np.zeros(3), np.eye(3)
    else:
        origin, basis = frames.point[0], axis.rmf(z)[0]
    placement = JetPlacement(float(s), z, frames.point[0], frames.frame[0], frames.kappa[0], float(frames.ds_dz[0]),
                             origin, basis)
    cut = fld.cut(z)
    names = fld.run_names(z)
    reader = _Plane(fld, z, plane, origin, basis)

    def fallback(xy: np.ndarray) -> np.ndarray:
        if plane == "z":
            return xy
        d = np.array([xy[0], xy[1], z]) - origin
        return np.array([d @ basis[0], d @ basis[1]])

    graph = cut.shell_graph()
    mid = cut.mid_surface()
    pts = np.asarray(mid.points, float)
    tol = fld.tolerances.coincident_at(max(1.0, float(np.abs(pts).max())))
    moved, unmatched = _move(pts, _match_vertices(pts, graph, tol), reader, names, fallback)
    cells = []
    for c in cut.cells:
        cp = np.asarray(c.points, float)[:, :2]
        cm, _ = _move(cp, _match_vertices(cp, graph, tol), reader, names, fallback)
        cells.append(JetCell(int(c.id), cm, abs(_shoelace(cm)), tuple(c.wall_labels)))
    z0, z1 = fld._bay(z)
    on_station = plane == "z" and z in (z0, z1)
    events = fld.report.events
    before = max((e for e in events if e.z1 <= z), key=lambda e: e.z1, default=None)
    after = min((e for e in events if e.z0 >= z), key=lambda e: e.z0, default=None)
    topology = JetTopology(names, before, after, any(e.z0 < z < e.z1 for e in events))
    provenance = JetProvenance(
        source="field",
        gap_bound_m=0.0 if on_station else float(fld.bay_gap(z)),
        stations=(z0, z1),
        fidelity=fld.tolerances.fidelity,
        unmatched=unmatched,
    )
    return SectionJet(float(s), z, plane, placement, provenance, cut, replace(mid, points=moved), fld,
                      runs=_jet_runs(cut, reader, names), cells=tuple(cells), topology=topology, geo=fld.geo,
                      _gauges={w.label: float(w.thickness) for w in cut.walls})
