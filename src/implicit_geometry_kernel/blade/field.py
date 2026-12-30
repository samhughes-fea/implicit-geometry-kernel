"""The blade field: one 3D description between stations (decision 0041, plan CR7s and CR7).

The 2D section builder is exact at a station. Between stations the truth is one field:
each run of the shell graph (a skin partition or a web) is a surface through the
builder's own run at every station, and stations are added until every run is within
``Tolerances.fidelity`` of the builder at the middle of every bay (option B of 0041).

At a station the field *is* the builder: across a run the field is the not-a-knot
cubic through the run's own points by normalised arc length ``t`` (decision 0017), so
every run vertex is reproduced exactly. Along the span each ``t`` follows the blade's
span interpolation (linear, or PCHIP where the blade is built with
``span_interp="pchip"``).

Between stations the gap to the builder is measured on every run as the larger of the
distance between the two runs' ends (web feet, cap edges, band edges) and the largest
distance from the field's curve to the builder's polyline. The field's curve is a cubic
through the vertices, so on a straight builder segment it also counts its sagitta; that
is a property of the discretised builder, not of the field, and is small against the
fidelity tolerance.

Where a bay's two stations carry different runs, the bay holds a topology event
(decision 0039). The field bisects it until the two stations are within
``Tolerances.gap`` of span apart and reports the event there (``FieldReport.events``).
Patches never cross an event: each run is interpolated only through the stations of
its own interval of constant topology, and a position inside an event's bracket is read
on the nearer side.
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Any, Callable, ClassVar, Sequence

import numpy as np

from implicit_geometry_kernel.blade.patch import _chord, _dedupe, _spline_second, bowed_eval, bowed_seconds
from implicit_geometry_kernel.blade.skeleton import field_runs, run_t
from implicit_geometry_kernel.structure import pchip_slopes
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES, Tolerances

__all__ = ["BladeField", "FieldDerivative", "FieldEvent", "FieldLocation", "FieldReport", "RunCurve"]


def _spline_eval_vec(t: np.ndarray, y: np.ndarray, m: np.ndarray, tq: np.ndarray) -> np.ndarray:
    """Values of the cubic spline with knots ``(t, y)`` and second derivatives ``m`` at many ``tq``."""
    n = len(t)
    tq = np.clip(np.asarray(tq, float), t[0], t[-1])
    k = np.clip(np.searchsorted(t, tq, side="right") - 1, 0, n - 2)
    h = (t[k + 1] - t[k])[:, None]
    a = ((t[k + 1] - tq)[:, None]) / h
    b = ((tq - t[k])[:, None]) / h
    return a * y[k] + b * y[k + 1] + ((a**3 - a) * m[k] + (b**3 - b) * m[k + 1]) * h * h / 6.0


def spline_derivatives(t: np.ndarray, y: np.ndarray, tq: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Value, first and second ``t`` derivative of the not-a-knot cubic through ``(t, y)`` at ``tq``."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    m = _spline_second(t, y)
    tq = np.clip(np.asarray(tq, float), t[0], t[-1])
    n = len(t)
    k = np.clip(np.searchsorted(t, tq, side="right") - 1, 0, n - 2)
    h = (t[k + 1] - t[k])[:, None]
    a = ((t[k + 1] - tq)[:, None]) / h
    b = ((tq - t[k])[:, None]) / h
    v = a * y[k] + b * y[k + 1] + ((a**3 - a) * m[k] + (b**3 - b) * m[k + 1]) * h * h / 6.0
    d1 = (y[k + 1] - y[k]) / h + (-(3 * a * a - 1) * m[k] + (3 * b * b - 1) * m[k + 1]) * h / 6.0
    d2 = a * m[k] + b * m[k + 1]
    return v, d1, d2


@dataclass(frozen=True)
class RunCurve:
    """One run of the shell graph at one station: its points and their arc parameter ``t``.

    ``points`` are in-plane components in ``xyz`` (``FIELD_FRAMES``, plan CR14).
    """

    FIELD_FRAMES: ClassVar[dict] = {"points": ("xyz", "point", "m"), "t": (None, "parametric", "1")}

    name: str
    z: float
    points: np.ndarray  # (n, 2) blade-frame x, y, duplicates removed
    t: np.ndarray  # (n,) normalised arc length
    #: no edge of the curve bows off the run's straight piece between two points by more (m, BG-308)
    bow: float = float("inf")

    def __post_init__(self) -> None:
        m = bowed_seconds(self.t, self.points, self.bow) if self.t.size > 1 else np.zeros((0, 2, 2))
        object.__setattr__(self, "_m", m)

    def at(self, tq: Any) -> np.ndarray:
        """``(n, 2)`` points of the run at parameters ``tq``; the run's own points at their own ``t``."""
        tq = np.atleast_1d(np.asarray(tq, float))
        if self.t.size < 2:
            return np.repeat(self.points[:1], tq.size, axis=0)
        # the spline passes through its knots exactly: a run point at its own t is itself
        return bowed_eval(self.t, self.points, self._m, tq)  # type: ignore[attr-defined]


@dataclass(frozen=True)
class FieldEvent:
    """A topology event found by the field: the runs change between ``z0`` and ``z1``.

    ``z0`` and ``z1`` are within ``Tolerances.gap`` of each other; ``z`` is their middle.
    """

    z0: float
    z1: float
    gained: tuple[str, ...]
    lost: tuple[str, ...]

    @property
    def z(self) -> float:
        return 0.5 * (self.z0 + self.z1)


@dataclass(frozen=True)
class FieldLocation:
    """Where points sit on the blade field (plan CR13): the inverse map of ``X(run, t, z) + n N``.

    Per point: ``run`` (the run of the shell graph), ``t`` (its arc parameter), ``z`` and
    ``s`` (span position and axis arc length), ``foot`` ``(n, 3)`` (the nearest point of
    the field) and ``n`` (signed distance along the unit normal ``x_t × x_z`` there).
    """

    run: tuple[str, ...]
    t: np.ndarray
    z: np.ndarray
    s: np.ndarray
    foot: np.ndarray
    n: np.ndarray
    normal: np.ndarray

    @property
    def distance(self) -> np.ndarray:
        return np.abs(self.n)


@dataclass(frozen=True)
class FieldReport:
    """How the field was built: its stations, the gap to the builder and the cost.

    ``bay_gaps`` holds, for each bay between neighbouring stations, the largest gap to
    the builder measured at its middle (metres) and the run where it was found.
    ``cap_hit`` is True when refinement stopped at ``max_stations`` with a bay still
    above the fidelity tolerance; a ``clamp`` event then names the worst bay, its run
    and its gap.
    """

    stations: tuple[float, ...]
    defining: tuple[float, ...]
    fidelity: float
    bay_gaps: tuple[tuple[float, float, float, str], ...]  # (z0, z1, gap_m, run)
    cap_hit: bool
    builder_cuts: int
    build_seconds: float
    events: tuple["FieldEvent", ...] = ()

    @property
    def max_gap(self) -> float:
        return max((g for _, _, g, _ in self.bay_gaps), default=0.0)

    @property
    def added(self) -> int:
        """Stations the refinement added to the defining ones."""
        return len(self.stations) - len(self.defining)


def _distance_to_polyline(q: np.ndarray, pts: np.ndarray) -> np.ndarray:
    if len(pts) < 2:
        return np.linalg.norm(q - pts[:1], axis=1)
    a, b = pts[:-1], pts[1:]
    ab = b - a
    length2 = (ab**2).sum(1)
    length2 = np.where(length2 > 0.0, length2, 1.0)
    u = np.clip(((q[:, None, :] - a[None]) * ab[None]).sum(2) / length2[None], 0.0, 1.0)
    return np.linalg.norm(a[None] + u[..., None] * ab[None] - q[:, None, :], axis=2).min(1)


class BladeField:
    """The blade as one field between stations (decision 0041).

    Parameters
    ----------
    geo:
        A blade (``BladeGeometry``).
    zs:
        The stations to start from; default: the blade's defining stations.
    tolerances:
        The tolerance model; ``fidelity`` is the gap allowed between the field and the
        builder on any run at the middle of any bay.
    refine:
        Add stations until every bay is within ``fidelity`` (default). With ``False``
        the field keeps ``zs`` and only measures the gaps.
    max_stations:
        The station cap: refinement stops there, ``report.cap_hit`` says so and a
        ``clamp`` event names the worst bay, its run and its gap.
    samples:
        Points per run used to measure a gap.
    """

    def __init__(
        self,
        geo: Any,
        zs: Sequence[float] | None = None,
        *,
        tolerances: Tolerances = DEFAULT_TOLERANCES,
        refine: bool = True,
        max_stations: int = 257,
        samples: int = 65,
    ) -> None:
        t0 = time.perf_counter()
        self.geo = geo
        self.tolerances = tolerances
        self._samples = int(samples)
        defining = tuple(float(s.z) for s in geo.stations)
        z = sorted(set(float(v) for v in (defining if zs is None else zs)))
        if len(z) < 2:
            raise ValueError("a field needs two or more stations")
        self.z_interp = "pchip" if getattr(geo, "span_interp", "linear") == "pchip" else "linear"
        self._cuts: dict[float, Any] = {}
        self._curves: dict[float, dict[str, RunCurve]] = {}
        for zj in z:
            self._station(zj)
        self._events: list[FieldEvent] = []
        self._locate_events()
        gaps: dict[tuple[float, float], tuple[float, str]] = {}
        cap_hit = False
        while True:
            worst: list[tuple[float, float, float, str]] = []
            for z0, z1 in self._smooth_bays():
                if (z0, z1) not in gaps:
                    gaps[(z0, z1)] = self._bay_gap(z0, z1)
                gap, name = gaps[(z0, z1)]
                if gap > tolerances.fidelity:
                    worst.append((gap, z0, z1, name))
            if not refine or not worst:
                break
            room = int(max_stations) - len(self._curves)
            if room <= 0:
                cap_hit = True
                from implicit_geometry_kernel.provenance import emit_event

                gap, z0, z1, name = max(worst)
                emit_event("clamp", "blade.field",
                           "the field stopped adding stations at max_stations with bays still further from "
                           "the blade than the fidelity tolerance",
                           max_stations=int(max_stations), run=name, z0=z0, z1=z1, gap=gap,
                           fidelity=tolerances.fidelity, bays=len(worst))
                break
            worst.sort(reverse=True)
            for _, z0, z1, _ in worst[:room]:
                self._station(0.5 * (z0 + z1))
                gaps.pop((z0, z1), None)
            # a station added inside a bay may show an event the two ends did not
            self._locate_events()
        self.stations = tuple(sorted(self._curves))
        self.report = FieldReport(
            stations=self.stations,
            defining=defining,
            fidelity=tolerances.fidelity,
            bay_gaps=tuple((a, b, *gaps.get((a, b), self._bay_gap(a, b))) for a, b in self._smooth_bays()),
            cap_hit=cap_hit,
            builder_cuts=len(self._cuts),
            build_seconds=time.perf_counter() - t0,
            events=tuple(sorted(self._events, key=lambda e: e.z0)),
        )

    # -- topology ------------------------------------------------------------

    def _same_runs(self, z0: float, z1: float) -> bool:
        return set(self._curves[z0]) == set(self._curves[z1])

    def _smooth_bays(self) -> list[tuple[float, float]]:
        """Bays whose two stations carry the same runs (the field interpolates across these)."""
        z = sorted(self._curves)
        return [(a, b) for a, b in zip(z[:-1], z[1:]) if self._same_runs(a, b)]

    def _locate_events(self) -> None:
        """Bisect every bay whose ends carry different runs down to ``Tolerances.gap`` of span."""
        width = self.tolerances.gap
        known = {(e.z0, e.z1) for e in self._events}
        while True:
            z = sorted(self._curves)
            open_ = [(a, b) for a, b in zip(z[:-1], z[1:])
                     if not self._same_runs(a, b) and b - a > width and (a, b) not in known]
            if not open_:
                break
            for a, b in open_:
                self._station(0.5 * (a + b))
        z = sorted(self._curves)
        for a, b in zip(z[:-1], z[1:]):
            if not self._same_runs(a, b) and (a, b) not in known:
                ra, rb = set(self._curves[a]), set(self._curves[b])
                self._events.append(FieldEvent(a, b, tuple(sorted(rb - ra)), tuple(sorted(ra - rb))))
                known.add((a, b))

    # -- stations ------------------------------------------------------------

    def cut(self, z: float) -> Any:
        """The builder's cut at ``z`` (cached)."""
        z = float(z)
        cut = self._cuts.get(z)
        if cut is None:
            cut = self.geo.section_at(z)
            self._cuts[z] = cut
        return cut

    def _runs_of(self, z: float) -> dict[str, RunCurve]:
        graph = self.cut(z).shell_graph()
        out: dict[str, RunCurve] = {}
        for run in field_runs(graph):
            pts = _dedupe(np.asarray(run.points, float)[:, :2])
            # no edge bows off the cut by more than the cut's own tolerance (BG-308)
            bow = self.tolerances.fidelity * _chord(self.geo, float(z), pts)
            out[run.name] = RunCurve(run.name, float(z), pts, run_t(pts), bow)
        return out

    def _station(self, z: float) -> None:
        self._curves[float(z)] = self._runs_of(float(z))

    # -- evaluation ----------------------------------------------------------

    def run_names(self, z: float) -> tuple[str, ...]:
        """The runs of the field at ``z`` (those of the bay holding it)."""
        z0, z1 = self._bay(z)
        return tuple(n for n in self._curves[z0] if n in self._curves[z1])

    def _bay(self, z: float) -> tuple[float, float]:
        """The smooth bay holding ``z``; inside an event's bracket, the bay on the nearer side."""
        zs = np.asarray(sorted(self._curves))
        z = float(z)
        tol = self.tolerances.coincident_at(max(abs(zs[0]), abs(zs[-1])))
        if z < zs[0] - tol or z > zs[-1] + tol:
            raise ValueError(f"z = {z:g} lies outside the field ({zs[0]:g} to {zs[-1]:g})")
        k = int(np.clip(np.searchsorted(zs, z, side="right") - 1, 0, zs.size - 2))
        z0, z1 = float(zs[k]), float(zs[k + 1])
        if self._same_runs(z0, z1):
            return z0, z1
        # an event bracket: read on the nearer side's bay (the bracket is within Tolerances.gap)
        if z - z0 <= z1 - z and k > 0:
            return float(zs[k - 1]), z0
        if k + 2 < zs.size:
            return z1, float(zs[k + 2])
        return (float(zs[k - 1]), z0) if k > 0 else (z1, float(zs[k + 2]))

    def _interval(self, z0: float, z1: float) -> np.ndarray:
        """The stations of the interval of constant topology holding the bay ``(z0, z1)``."""
        zs = sorted(self._curves)
        i, j = zs.index(z0), zs.index(z1)
        while i > 0 and self._same_runs(zs[i - 1], zs[i]):
            i -= 1
        while j < len(zs) - 1 and self._same_runs(zs[j], zs[j + 1]):
            j += 1
        return np.asarray(zs[i:j + 1])

    def run_stations(self, name: str, z: float) -> np.ndarray:
        """The unbroken run of the field's stations round ``z`` that carry run ``name``.

        Raises ``KeyError`` where the field has no such run at ``z``.
        """
        zs = sorted(self._curves)
        z0, z1 = self._bay(z)
        if name not in self._curves[z0] or name not in self._curves[z1]:
            raise KeyError(f"the field has no run {name!r} at z = {float(z):g}")
        i, j = zs.index(z0), zs.index(z1)
        while i > 0 and name in self._curves[zs[i - 1]]:
            i -= 1
        while j < len(zs) - 1 and name in self._curves[zs[j + 1]]:
            j += 1
        return np.asarray(zs[i:j + 1])

    def events(self) -> tuple["FieldEvent", ...]:
        """The topology events the field found (decision 0039), root to tip."""
        return tuple(sorted(self._events, key=lambda e: e.z0))

    def point(self, name: str, t: Any, z: float) -> np.ndarray:
        """``(n, 3)`` points of run ``name`` at parameters ``t`` and span position ``z``."""
        tq = np.atleast_1d(np.asarray(t, float))
        z = z_out = float(z)
        z0, z1 = self._bay(z)
        zc = min(max(z, z0), z1)  # inside an event bracket: the nearer side's end
        if self.z_interp == "linear":
            z = zc
            p0 = self._curves[z0][name].at(tq)
            if z == z0:
                xy = p0
            else:
                p1 = self._curves[z1][name].at(tq)
                w = (z - z0) / (z1 - z0)
                xy = p1 if z == z1 else (1.0 - w) * p0 + w * p1
        else:
            zs = self._interval(z0, z1)
            vals = np.stack([self._curves[float(zj)][name].at(tq) for zj in zs])  # (nz, n, 2)
            z = zc
            exact = np.flatnonzero(zs == z)
            if exact.size:
                xy = vals[exact[0]]
            else:
                flat = vals.reshape(zs.size, -1)
                slopes = np.column_stack([pchip_slopes(zs, flat[:, r]) for r in range(flat.shape[1])])
                k = int(np.clip(np.searchsorted(zs, z, side="right") - 1, 0, zs.size - 2))
                h = zs[k + 1] - zs[k]
                s = (z - zs[k]) / h
                s2, s3 = s * s, s * s * s
                row = ((2 * s3 - 3 * s2 + 1) * flat[k] + (s3 - 2 * s2 + s) * h * slopes[k]
                       + (-2 * s3 + 3 * s2) * flat[k + 1] + (s3 - s2) * h * slopes[k + 1])
                xy = row.reshape(tq.size, 2)
        return np.column_stack([xy, np.full(tq.size, z_out)])

    def point_rate(self, name: str, t: Any, z: float) -> np.ndarray:
        """``(n, 2)`` rate ``d(x, y)/dz`` of run ``name`` at fixed parameters ``t`` (decision 0041).

        Analytic: the slope of the linear or PCHIP span interpolation. At a station the
        rate is the one of the bay :meth:`point` reads there (the bay to the tip side,
        except at the tip), so it is one-sided where the field has a knot.
        """
        tq = np.atleast_1d(np.asarray(t, float))
        z0, z1 = self._bay(float(z))
        z = min(max(float(z), z0), z1)
        if self.z_interp == "linear":
            return (self._curves[z1][name].at(tq) - self._curves[z0][name].at(tq)) / (z1 - z0)
        zs = self._interval(z0, z1)
        flat = np.stack([self._curves[float(zj)][name].at(tq) for zj in zs]).reshape(zs.size, -1)
        slopes = np.column_stack([pchip_slopes(zs, flat[:, r]) for r in range(flat.shape[1])])
        k = int(np.clip(np.searchsorted(zs, z, side="right") - 1, 0, zs.size - 2))
        h = zs[k + 1] - zs[k]
        u = (z - zs[k]) / h
        row = ((6 * u * u - 6 * u) * flat[k] / h + (3 * u * u - 4 * u + 1) * slopes[k]
               + (-6 * u * u + 6 * u) * flat[k + 1] / h + (3 * u * u - 2 * u) * slopes[k + 1])
        return row.reshape(tq.size, 2)

    def point_rate2(self, name: str, t: Any, z: float) -> np.ndarray:
        """``(n, 2)`` second rate ``d2(x, y)/dz2`` of run ``name`` at fixed parameters ``t``.

        Analytic, as :meth:`point_rate`: the second derivative of the span interpolation.
        A linear field is straight inside each bay, so its second rate there is zero. A
        PCHIP field is C1 only, so its second rate jumps at its knots; at a station it is
        the one of the bay :meth:`point` reads there.
        """
        tq = np.atleast_1d(np.asarray(t, float))
        z0, z1 = self._bay(float(z))
        if self.z_interp == "linear":
            return np.zeros((tq.size, 2))
        z = min(max(float(z), z0), z1)
        zs = self._interval(z0, z1)
        flat = np.stack([self._curves[float(zj)][name].at(tq) for zj in zs]).reshape(zs.size, -1)
        slopes = np.column_stack([pchip_slopes(zs, flat[:, r]) for r in range(flat.shape[1])])
        k = int(np.clip(np.searchsorted(zs, z, side="right") - 1, 0, zs.size - 2))
        h = zs[k + 1] - zs[k]
        u = (z - zs[k]) / h
        row = ((12 * u - 6) * flat[k] / h + (6 * u - 4) * slopes[k]
               + (-12 * u + 6) * flat[k + 1] / h + (6 * u - 2) * slopes[k + 1]) / h
        return row.reshape(tq.size, 2)

    def _tangents(self, name: str, t: float, z: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Point, ``x_t`` and ``x_z`` of run ``name`` at ``(t, z)``, all ``(3,)``."""
        P = self.point(name, t, z)[0]
        z0, z1 = self._bay(z)
        if self.z_interp == "linear" and z0 < z < z1:
            w = (z - z0) / (z1 - z0)
            c0, c1 = self._curves[z0][name], self._curves[z1][name]
            d0 = spline_derivatives(c0.t, c0.points, np.array([t]))[1][0]
            d1 = spline_derivatives(c1.t, c1.points, np.array([t]))[1][0]
            xt = (1.0 - w) * d0 + w * d1
        else:
            h = self.tolerances.solve
            lo, hi = max(t - h, 0.0), min(t + h, 1.0)
            xt = (self.point(name, hi, z)[0, :2] - self.point(name, lo, z)[0, :2]) / (hi - lo)
        xz = self.point_rate(name, t, z)[0]
        return P, np.array([xt[0], xt[1], 0.0]), np.array([xz[0], xz[1], 1.0])

    def locate(self, points: Any, *, runs: Sequence[str] | None = None, iterations: int = 30) -> FieldLocation:
        """The inverse map of the field (plan CR13): each point's run, ``t``, ``z``, ``s`` and ``n``.

        Each point is projected onto every candidate run (the runs at its own ``z``, or
        ``runs``) by Gauss-Newton on ``(t, z)`` from the nearest of a few samples, and the
        nearest foot wins. ``n`` is the signed distance along ``x_t × x_z`` normalised. A
        point off the ends of a run projects onto its end.
        """
        from implicit_geometry_kernel.blade.reference_axis import reference_axis

        P = np.atleast_2d(np.asarray(points, float))
        lo, hi = self.stations[0], self.stations[-1]
        tq = np.linspace(0.0, 1.0, self._samples)
        out_run: list[str] = []
        out = np.zeros((len(P), 4))  # t, z, n, dist
        feet = np.zeros((len(P), 3))
        normals = np.zeros((len(P), 3))
        tol = self.tolerances.coincident_at(max(abs(lo), abs(hi), 1.0))
        for i, p in enumerate(P):
            z_start = float(np.clip(p[2], lo, hi))
            names = tuple(runs) if runs is not None else self.run_names(z_start)
            best: tuple[float, str, float, float, np.ndarray, np.ndarray] | None = None
            for name in names:
                samples = self.point(name, tq, z_start)
                k = int(np.argmin(np.linalg.norm(samples - p, axis=1)))
                t, z = float(tq[k]), z_start
                for _ in range(int(iterations)):
                    X, xt, xz = self._tangents(name, t, z)
                    J = np.column_stack([xt, xz])
                    r = X - p
                    step, *_ = np.linalg.lstsq(J, -r, rcond=None)
                    t_new = float(np.clip(t + step[0], 0.0, 1.0))
                    z_new = float(np.clip(z + step[1], lo, hi))
                    moved = abs(t_new - t) * float(np.linalg.norm(xt)) + abs(z_new - z) * float(np.linalg.norm(xz))
                    t, z = t_new, z_new
                    if moved <= tol:
                        break
                X, xt, xz = self._tangents(name, t, z)
                N = np.cross(xt, xz)
                N = N / max(float(np.linalg.norm(N)), tol)
                d = float(np.linalg.norm(X - p))
                if best is None or d < best[0]:
                    best = (d, name, t, z, X, N)
            assert best is not None
            d, name, t, z, X, N = best
            out_run.append(name)
            out[i] = (t, z, float((p - X) @ N), d)
            feet[i], normals[i] = X, N
        axis = reference_axis(self.geo)
        s = axis.arc_length(out[:, 1])
        return FieldLocation(tuple(out_run), out[:, 0], out[:, 1], np.asarray(s, float), feet, out[:, 2], normals)

    #: Quantities of :meth:`jet_covariance`, in order.
    JET_QUANTITIES = ("area", "centroid_x", "centroid_y", "ixx", "iyy", "ixy")

    def jet_covariance(self, s: float, parameters: Sequence[str], cov: Any, plane: str = "z") -> np.ndarray:
        """First-order covariance of the section jet's thin-wall integrals at ``s`` (decision 0045).

        ``parameters`` are named blade parameters and ``cov`` their covariance (``(n, n)``,
        or ``n`` variances for independent ones). The Jacobian is the field's own design
        derivative (:meth:`derivative`), the same one the mesh and the jet read, so a
        tolerance study and an optimiser see one ``dX/dp``. Returns the ``(6, 6)``
        covariance of :attr:`JET_QUANTITIES`.
        """
        from implicit_geometry_kernel.section.properties.tolerance import propagate_covariance

        cols = []
        for p in parameters:
            d = self.derivative(p).jet(s, plane)
            cols.append([d["area"], d["centroid"][0], d["centroid"][1], d["ixx"], d["iyy"], d["ixy"]])
        return propagate_covariance(np.array(cols, float).T, cov)

    def region_covariance(self, s: float, parameters: Sequence[str], cov: Any,
                          plane: str = "z") -> tuple[tuple[tuple[str, str], ...], np.ndarray]:
        """First-order covariance of every solid region's properties at ``s`` (plan CR9, decision 0045).

        The Jacobian is the same design derivative :meth:`jet_covariance` reads
        (:meth:`FieldDerivative.jet`), per region. Returns the row keys
        ``(region, quantity)`` over :attr:`JET_QUANTITIES` and their covariance, so the
        regions' cross-covariances (two regions of one cap moving together) are kept.
        """
        from implicit_geometry_kernel.section.properties.tolerance import propagate_covariance

        cols, keys = [], None
        for p in parameters:
            regions = self.derivative(p).jet(s, plane)["regions"]
            if keys is None:
                keys = tuple((name, q) for name in regions for q in self.JET_QUANTITIES)
            col = []
            for name in regions:
                d = regions[name]
                col += [d["area"], d["centroid"][0], d["centroid"][1], d["ixx"], d["iyy"], d["ixy"]]
            cols.append(col)
        return keys or (), propagate_covariance(np.array(cols, float).T, cov)

    def gauge(self, name: str, z: float) -> float:
        """The wall gauge of run ``name`` at ``z``: linear between the bay's station cuts."""
        z0, z1 = self._bay(z)
        g = []
        for zz in (z0, z1):
            graph = self.cut(zz).shell_graph()
            g.append(next(float(r.thickness) for r in field_runs(graph) if r.name == name))
        w = 0.0 if z1 == z0 else (float(z) - z0) / (z1 - z0)
        return (1.0 - w) * g[0] + w * g[1]

    def wall_distance(self, points: Any, *, runs: Sequence[str] | None = None) -> np.ndarray:
        """Signed distance of 3D points from the blade's walls (plan CR11, decision 0041).

        Each point is located on the field (:meth:`locate`); its distance is ``|n| - g/2``
        with ``g`` the wall gauge of its run there, so it is negative inside a wall, zero
        on its faces and the distance to the nearer face outside, to first order in the
        wall's curvature. Points off the ends of a run take its end. This is the field's
        3D signed distance of the shell walls, read from the same description as every
        other image of the field.
        """
        where = self.locate(points, runs=runs)
        half = np.array([0.5 * self.gauge(r, z) for r, z in zip(where.run, where.z)])
        return np.abs(where.n) - half

    def reference_frame(self, name: str, t: Any, z: float) -> np.ndarray:
        """The ply-angle reference frame of run ``name`` at ``(t, z)`` (decision 0046, plan CR16).

        Returns ``(n, 3, 3)`` with rows ``e1``, ``e2``, ``e3``: ``e3`` is the field's unit
        normal ``x_t × x_z`` (as :meth:`locate` measures ``n``), ``e1`` the reference
        axis tangent ``d3`` at ``z`` projected onto the tangent plane (decision 0044, the
        same ``e1`` as the mesh's laminate frame E), and ``e2 = e3 × e1``. Where ``d3``
        is within ``Tolerances.solve`` of the normal the frame is undefined and raises.
        """
        from implicit_geometry_kernel.blade.reference_axis import reference_axis

        tq = np.atleast_1d(np.asarray(t, float))
        d3 = np.asarray(reference_axis(self.geo).tangent(float(z)), float).reshape(3)
        out = np.zeros((tq.size, 3, 3))
        for i, ti in enumerate(tq):
            _, xt, xz = self._tangents(name, float(ti), float(z))
            e3 = np.cross(xt, xz)
            e3 = e3 / float(np.linalg.norm(e3))
            p = d3 - (d3 @ e3) * e3
            size = float(np.linalg.norm(p))
            if size <= self.tolerances.solve:
                raise ValueError(f"the axis tangent is normal to run {name!r} at t={ti:g}, z={z:g}: no ply-angle reference")
            e1 = p / size
            out[i] = (e1, np.cross(e3, e1), e3)
        return out

    def fibre_direction(self, name: str, t: Any, z: float, angle: Any) -> np.ndarray:
        """Unit fibre directions ``(n, 3)`` at ``angle`` radians from ``e1`` about ``e3`` (decision 0046).

        The angle is the plybook's rule (a rule type on ``LayerExtent``): the kernel has
        no default angle, so ``angle`` is required, one value or one per ``t``.
        """
        frame = self.reference_frame(name, t, z)
        a = np.broadcast_to(np.asarray(angle, float), (frame.shape[0],))
        return np.cos(a)[:, None] * frame[:, 0] + np.sin(a)[:, None] * frame[:, 1]

    def gap(self, z: float) -> tuple[float, str]:
        """The largest gap between the field and the builder at ``z`` over all runs, and its run."""
        z = float(z)
        builder = self._runs_of(z)
        tq = np.linspace(0.0, 1.0, self._samples)
        worst, where = 0.0, ""
        for name in self.run_names(z):
            ref = builder.get(name)
            if ref is None:
                return float("inf"), name
            q = self.point(name, tq, z)[:, :2]
            ends = max(float(np.linalg.norm(q[0] - ref.points[0])), float(np.linalg.norm(q[-1] - ref.points[-1])))
            inner = float(_distance_to_polyline(q, ref.points).max())
            g = max(ends, inner)
            if g > worst:
                worst, where = g, name
        return worst, where

    def _bay_gap(self, z0: float, z1: float) -> tuple[float, str]:
        return self.gap(0.5 * (z0 + z1))

    def bay_gap(self, z: float) -> float:
        """The gap measured for the bay holding ``z`` (the bound a probe at ``z`` reports)."""
        z0, z1 = self._bay(z)
        for a, b, g, _ in self.report.bay_gaps:
            if a == z0 and b == z1:
                return g
        return self._bay_gap(z0, z1)[0]

    # -- design derivatives (decision 0045) ----------------------------------

    def derivative(self, parameter: str, *, step: float | None = None,
                   richardson: bool = False) -> "FieldDerivative":
        """The field's derivative with respect to a named blade parameter (decision 0045, plan CR15).

        ``parameter`` is a name from ``blade.available_parameters``. The two neighbouring
        blades ``p ± step`` are cut at this field's own stations (no refinement), so the
        derivative is the field's own, with its topology frozen; a parameter that changes
        the topology is refused. ``step`` defaults to ``Tolerances.gap · max(|p|, 1)``.

        With ``richardson=True`` the blades at ``p ± 2 step`` are cut too, every
        derivative is the Richardson extrapolation of the two central differences and
        each carries an error estimate (R13.6, R13.7): ``FieldDerivative.point_error``
        and the ``"error"`` entry of :meth:`FieldDerivative.jet`. It costs twice the cuts.
        """
        return FieldDerivative(self, parameter, step, richardson=richardson)


def _combine(a: Any, b: Any, f: Callable[[Any, Any], Any]) -> Any:
    """Apply ``f`` leaf by leaf to two results of the same shape (dicts, tuples, arrays, floats)."""
    if isinstance(a, dict):
        return {k: _combine(a[k], b[k], f) for k in a}
    if isinstance(a, tuple):
        return tuple(_combine(x, y, f) for x, y in zip(a, b))
    if isinstance(a, np.ndarray):
        return f(a, b)
    return float(f(a, b))


class FieldDerivative:
    """``dX/dp`` of a blade field for one named parameter (decision 0045). See :meth:`BladeField.derivative`.

    Every image of the field takes its derivative from this one object: points of runs
    (:meth:`point`), mesh nodes through their run parameters, and a section jet
    (:meth:`jet`, the derivative of its points and thin-wall integrals).

    Parameters
    ----------
    base : BladeField
        The field to differentiate.
    parameter : str
        A name from ``blade.available_parameters``.
    step : float, optional
        The difference step ``h`` in the parameter's own units; default
        ``Tolerances.gap · max(|p|, 1)``.
    richardson : bool, optional
        Default False. Also cut the blades at ``p ± 2h`` and return the Richardson extrapolation of the
        two central differences, with an error estimate (R13.6, R13.7).

    Raises
    ------
    ValueError
        When a step changes the runs at a station (a topology change).
    """

    def __init__(self, base: BladeField, parameter: str, step: float | None = None, *,
                 richardson: bool = False) -> None:
        from implicit_geometry_kernel.blade.parameters import parameter_value, with_parameter

        self.base, self.parameter = base, str(parameter)
        p0 = float(parameter_value(base.geo, parameter))
        self.step = float(step) if step is not None else DEFAULT_TOLERANCES.gap * max(abs(p0), 1.0)
        self.value = p0
        self.richardson = bool(richardson)

        def neighbour(offset: float) -> BladeField:
            geo = with_parameter(base.geo, parameter, p0 + offset)
            f = BladeField(geo, base.stations, tolerances=base.tolerances, refine=False)
            for z in base.stations:
                if set(f._curves[z]) != set(base._curves[z]):
                    raise ValueError(f"changing {parameter!r} by {offset:g} changes the runs at z = {z:g}; "
                                     "a design derivative needs one topology")
            return f

        self.plus, self.minus = neighbour(self.step), neighbour(-self.step)
        self.plus2: BladeField | None = None
        self.minus2: BladeField | None = None
        if self.richardson:
            self.plus2, self.minus2 = neighbour(2.0 * self.step), neighbour(-2.0 * self.step)

    def _point_pair(self, name: str, t: Any, z: float) -> tuple[np.ndarray, np.ndarray | None]:
        d1 = (self.plus.point(name, t, z) - self.minus.point(name, t, z)) / (2.0 * self.step)
        if self.plus2 is None or self.minus2 is None:
            return d1, None
        d2 = (self.plus2.point(name, t, z) - self.minus2.point(name, t, z)) / (4.0 * self.step)
        return d1, d2

    def point(self, name: str, t: Any, z: float) -> np.ndarray:
        """``(n, 3)`` ``dX/dp`` of run ``name`` at ``(t, z)`` (the ``z`` part is zero).

        The central difference (R13.4), or its Richardson extrapolation (R13.6) when
        the derivative was made with ``richardson=True``.
        """
        d1, d2 = self._point_pair(name, t, z)
        return d1 if d2 is None else (4.0 * d1 - d2) / 3.0

    def point_error(self, name: str, t: Any, z: float) -> np.ndarray:
        """``(n, 3)`` estimated error of :meth:`point`: ``|D_h - D_2h| / 3`` per component (R13.7).

        Needs ``richardson=True``; it estimates the truncation error of the central
        difference, a conservative bound for the extrapolated value.
        """
        d1, d2 = self._point_pair(name, t, z)
        if d2 is None:
            raise ValueError("no error estimate: make the derivative with richardson=True")
        return np.abs(d1 - d2) / 3.0

    def normal_velocity(self, name: str, t: Any, z: float) -> tuple[np.ndarray, np.ndarray | None]:
        """``V_n``, the in-plane normal velocity of run ``name`` at ``(t, z)``, and its error (R13.3).

        The geometric part of :meth:`point`: its component along the run's left normal
        ``(-T_y, T_x)`` in the plane of constant ``z``, which no sliding of ``t`` changes.
        The tangential rest only says how ``t`` slides and is not smooth in ``p``.

        Returns
        -------
        tuple
            ``V_n`` ``(n,)`` in metres per unit of the parameter, and with
            ``richardson=True`` its error estimate ``|V_n(h) - V_n(2h)| / 3``
            ``(n,)`` (R13.7), else ``None``.
        """
        tq = np.atleast_1d(np.asarray(t, float))
        xt = np.array([self.base._tangents(name, float(ti), float(z))[1][:2] for ti in tq])
        tangent = xt / np.linalg.norm(xt, axis=1)[:, None]
        left = np.column_stack([-tangent[:, 1], tangent[:, 0]])
        c1, c2 = self._point_pair(name, tq, z)
        v1 = np.einsum("ij,ij->i", c1[:, :2], left)
        if c2 is None:
            return v1, None
        v2 = np.einsum("ij,ij->i", c2[:, :2], left)
        return (4.0 * v1 - v2) / 3.0, np.abs(v1 - v2) / 3.0

    def jet(self, s: float, plane: str = "z") -> dict[str, Any]:
        """Derivatives of the section jet at ``s`` on ``plane`` (``"z"`` or ``"normal"``, plan CR9).

        Returns ``runs`` (each run's ``(n, 2)`` point derivative at the base jet's fixed
        ``t``, in plane coordinates), ``points`` (the mid-surface vertices' derivatives,
        read on their runs at fixed ``t``; a vertex on no run is differenced directly,
        NaN where the builder places a different number of vertices either side), the
        thin-wall integrals' derivatives (``area``, ``centroid``, ``ixx``, ``iyy``,
        ``ixy``) and ``regions``, each solid region's (:meth:`SectionJet.regions`) by
        name. A step that changes the region names is refused.

        With ``richardson=True`` every value is extrapolated (R13.6) and the result has
        an ``"error"`` entry of the same shape holding each value's error estimate
        (R13.7).
        """
        d1 = self._jet(self.plus, self.minus, 2.0 * self.step, s, plane)
        if self.plus2 is None or self.minus2 is None:
            return d1
        d2 = self._jet(self.plus2, self.minus2, 4.0 * self.step, s, plane)
        if list(d1["regions"]) != list(d2["regions"]):
            raise ValueError(f"changing {self.parameter!r} by {2.0 * self.step:g} changes the section's regions at "
                             f"s = {s:g}; a Richardson estimate needs one set of regions")
        out = _combine(d1, d2, lambda a, b: (4.0 * a - b) / 3.0)
        out["error"] = _combine(d1, d2, lambda a, b: np.abs(a - b) / 3.0)
        return out

    def _jet(self, plus: BladeField, minus: BladeField, h2: float, s: float, plane: str) -> dict[str, Any]:
        from implicit_geometry_kernel.blade.probe import _match_vertices, _Plane, probe

        base, a, b = probe(self.base, s, plane), probe(plus, s, plane), probe(minus, s, plane)
        readers = [_Plane(f, j.z, plane, j.placement.origin, j.placement.basis) for f, j in ((plus, a), (minus, b))]

        def rate(name: str, t: Any) -> np.ndarray:
            return (readers[0].points(name, t)[0] - readers[1].points(name, t)[0]) / h2

        runs = {name: rate(name, run.t) for name, run in base.runs.items()}
        mid = base.cut.mid_surface()
        P = np.asarray(mid.points, float)
        tol = self.base.tolerances.coincident_at(max(1.0, float(np.abs(P).max())))
        pa, pb = np.asarray(a.mid_surface().points), np.asarray(b.mid_surface().points)
        points = np.full(P.shape, np.nan)
        for k, m in enumerate(_match_vertices(P, base.cut.shell_graph(), tol)):
            if m is not None and m[0] in base.runs:
                points[k] = rate(m[0], np.array([m[1]]))[0]
            elif pa.shape == pb.shape == P.shape:
                points[k] = (pa[k] - pb[k]) / h2
        ra, rb = a.regions(), b.regions()
        if [r.name for r in ra] != [r.name for r in rb]:
            raise ValueError(f"changing {self.parameter!r} by {self.step:g} changes the section's regions at "
                             f"s = {s:g}; a design derivative needs one set of regions")
        ia, ib = a.integrals(), b.integrals()
        return {
            "runs": runs,
            "points": points,
            "area": (ia.area - ib.area) / h2,
            "centroid": tuple((x - y) / h2 for x, y in zip(ia.centroid, ib.centroid)),
            "ixx": (ia.ixx - ib.ixx) / h2,
            "iyy": (ia.iyy - ib.iyy) / h2,
            "ixy": (ia.ixy - ib.ixy) / h2,
            "regions": {
                x.name: {
                    "area": (x.area - y.area) / h2,
                    "centroid": tuple((u - v) / h2 for u, v in zip(x.centroid, y.centroid)),
                    "ixx": (x.ixx - y.ixx) / h2,
                    "iyy": (x.iyy - y.iyy) / h2,
                    "ixy": (x.ixy - y.ixy) / h2,
                }
                for x, y in zip(ra, rb)
            },
        }

