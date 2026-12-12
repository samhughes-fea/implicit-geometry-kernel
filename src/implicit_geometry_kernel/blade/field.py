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

This first version covers one topology between neighbouring stations: a bay whose two
stations do not carry the same runs is refused (topology events land with plan row CR7).
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np

from implicit_geometry_kernel.blade.patch import _dedupe, _spline_second
from implicit_geometry_kernel.blade.skeleton import run_t
from implicit_geometry_kernel.structure.laws import pchip_slopes
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES, Tolerances

__all__ = ["BladeField", "FieldReport", "RunCurve"]


def _spline_eval_vec(t: np.ndarray, y: np.ndarray, m: np.ndarray, tq: np.ndarray) -> np.ndarray:
    """Values of the cubic spline with knots ``(t, y)`` and second derivatives ``m`` at many ``tq``."""
    n = len(t)
    tq = np.clip(np.asarray(tq, float), t[0], t[-1])
    k = np.clip(np.searchsorted(t, tq, side="right") - 1, 0, n - 2)
    h = (t[k + 1] - t[k])[:, None]
    a = ((t[k + 1] - tq)[:, None]) / h
    b = ((tq - t[k])[:, None]) / h
    return a * y[k] + b * y[k + 1] + ((a**3 - a) * m[k] + (b**3 - b) * m[k + 1]) * h * h / 6.0


@dataclass(frozen=True)
class RunCurve:
    """One run of the shell graph at one station: its points and their arc parameter ``t``."""

    name: str
    z: float
    points: np.ndarray  # (n, 2) blade-frame x, y, duplicates removed
    t: np.ndarray  # (n,) normalised arc length

    def __post_init__(self) -> None:
        object.__setattr__(self, "_m", _spline_second(self.t, self.points) if self.t.size > 1 else self.points * 0)

    def at(self, tq: Any) -> np.ndarray:
        """``(n, 2)`` points of the run at parameters ``tq``; the run's own points at their own ``t``."""
        tq = np.atleast_1d(np.asarray(tq, float))
        if self.t.size < 2:
            return np.repeat(self.points[:1], tq.size, axis=0)
        # the spline passes through its knots exactly: a run point at its own t is itself
        return _spline_eval_vec(self.t, self.points, self._m, tq)  # type: ignore[attr-defined]


@dataclass(frozen=True)
class FieldReport:
    """How the field was built: its stations, the gap to the builder and the cost.

    ``bay_gaps`` holds, for each bay between neighbouring stations, the largest gap to
    the builder measured at its middle (metres) and the run where it was found.
    ``cap_hit`` is True when refinement stopped at ``max_stations`` with a bay still
    above the fidelity tolerance.
    """

    stations: tuple[float, ...]
    defining: tuple[float, ...]
    fidelity: float
    bay_gaps: tuple[tuple[float, float, float, str], ...]  # (z0, z1, gap_m, run)
    cap_hit: bool
    builder_cuts: int
    build_seconds: float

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
        The station cap: refinement stops there and ``report.cap_hit`` says so.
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
        gaps: dict[tuple[float, float], tuple[float, str]] = {}
        cap_hit = False
        while True:
            z = sorted(self._curves)
            worst: list[tuple[float, float, float, str]] = []
            for z0, z1 in zip(z[:-1], z[1:]):
                if (z0, z1) not in gaps:
                    gaps[(z0, z1)] = self._bay_gap(z0, z1)
                gap, name = gaps[(z0, z1)]
                if gap > tolerances.fidelity:
                    worst.append((gap, z0, z1, name))
            if not refine or not worst:
                break
            room = int(max_stations) - len(z)
            if room <= 0:
                cap_hit = True
                break
            worst.sort(reverse=True)
            for _, z0, z1, _ in worst[:room]:
                self._station(0.5 * (z0 + z1))
                gaps.pop((z0, z1), None)
        z = sorted(self._curves)
        self.stations = tuple(z)
        self.report = FieldReport(
            stations=self.stations,
            defining=defining,
            fidelity=tolerances.fidelity,
            bay_gaps=tuple((a, b, *gaps.get((a, b), self._bay_gap(a, b))) for a, b in zip(z[:-1], z[1:])),
            cap_hit=cap_hit,
            builder_cuts=len(self._cuts),
            build_seconds=time.perf_counter() - t0,
        )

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
        for run in (*graph.loop, *graph.webs):
            pts = _dedupe(np.asarray(run.points, float)[:, :2])
            out[run.name] = RunCurve(run.name, float(z), pts, run_t(pts))
        return out

    def _station(self, z: float) -> None:
        self._curves[float(z)] = self._runs_of(float(z))

    # -- evaluation ----------------------------------------------------------

    def run_names(self, z: float) -> tuple[str, ...]:
        """The runs of the field at ``z`` (those of the bay holding it)."""
        z0, z1 = self._bay(z)
        return tuple(n for n in self._curves[z0] if n in self._curves[z1])

    def _bay(self, z: float) -> tuple[float, float]:
        zs = np.asarray(sorted(self._curves))
        z = float(z)
        tol = self.tolerances.coincident_at(max(abs(zs[0]), abs(zs[-1])))
        if z < zs[0] - tol or z > zs[-1] + tol:
            raise ValueError(f"z = {z:g} lies outside the field ({zs[0]:g} to {zs[-1]:g})")
        k = int(np.clip(np.searchsorted(zs, z, side="right") - 1, 0, zs.size - 2))
        z0, z1 = float(zs[k]), float(zs[k + 1])
        a, b = set(self._curves[z0]), set(self._curves[z1])
        if a != b:
            raise NotImplementedError(
                f"the runs change between z = {z0:g} and {z1:g} ({sorted(a ^ b)}); fields across topology "
                "events come with plan row CR7")
        return z0, z1

    def point(self, name: str, t: Any, z: float) -> np.ndarray:
        """``(n, 3)`` points of run ``name`` at parameters ``t`` and span position ``z``."""
        tq = np.atleast_1d(np.asarray(t, float))
        z = float(z)
        z0, z1 = self._bay(z)
        if self.z_interp == "linear":
            p0 = self._curves[z0][name].at(tq)
            if z == z0:
                xy = p0
            else:
                p1 = self._curves[z1][name].at(tq)
                w = (z - z0) / (z1 - z0)
                xy = p1 if z == z1 else (1.0 - w) * p0 + w * p1
        else:
            zs = np.asarray([zj for zj in sorted(self._curves) if name in self._curves[zj]])
            vals = np.stack([self._curves[float(zj)][name].at(tq) for zj in zs])  # (nz, n, 2)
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
        return np.column_stack([xy, np.full(tq.size, z)])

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
