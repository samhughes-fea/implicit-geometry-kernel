"""A section is a probe of the blade field; it returns a section jet (decision 0041).

``probe(field, s)`` reads the blade field at arc length ``s`` along the reference
axis (decision 0044) and returns a :class:`SectionJet`. This is the thin slice of plan
row CR7s: the plane is the authored constant-``z`` plane, and the jet carries

1. its placement (axis point, frame with the measured twist, Darboux vector, ``ds/dz``);
2. its walls, as the mid-surface graph a section model reads (``mid_surface()``,
   ``wall(label)``, ``walls``), with every vertex moved onto the field;
3. its provenance: the source, the gap to the builder in its bay, the stations used.

Layer intervals, regions, rates, topology context and the normal plane follow with
plan rows CR8 to CR10. A section model that reads ``SectionCut.mid_surface()`` reads
a jet the same way; ``SECTION_JET_VERSION`` names the protocol.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np

from implicit_geometry_kernel.blade.field import BladeField
from implicit_geometry_kernel.blade.patch import _dedupe
from implicit_geometry_kernel.blade.reference_axis import reference_axis
from implicit_geometry_kernel.blade.skeleton import run_t

__all__ = ["SECTION_JET_VERSION", "JetPlacement", "JetProvenance", "SectionJet", "probe"]

SECTION_JET_VERSION = (0, 1)
"""Version of the section-jet protocol: (major, minor). Minors add members."""


@dataclass(frozen=True)
class JetPlacement:
    """Where the section sits: on the axis at ``s`` with its frame (decisions 0035, 0044).

    ``frame`` rows are ``d1`` (chord direction, measured twist), ``d2`` and ``d3`` (the
    axis tangent), in B. ``kappa`` is the Darboux vector in that frame per metre of arc.
    """

    s: float
    z: float
    point: np.ndarray
    frame: np.ndarray
    kappa: np.ndarray
    ds_dz: float


@dataclass(frozen=True)
class JetProvenance:
    """Where the jet's numbers come from.

    ``source`` is ``"field"`` (or ``"builder"`` for a jet read off the builder).
    ``gap_bound_m`` is the largest gap between the field and the builder measured in
    the bay holding ``z``; it is zero at a station. ``stations`` are the bay's two
    stations. ``unmatched`` counts wall vertices that lie on no run of the shell graph
    and keep the builder's position.
    """

    source: str
    gap_bound_m: float
    stations: tuple[float, float]
    fidelity: float
    unmatched: int = 0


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
    version: tuple[int, int] = SECTION_JET_VERSION

    def mid_surface(self) -> Any:
        """The walls as one graph of mid-surface segments, every vertex on the field."""
        return self._mid

    def wall(self, label: str) -> Any:
        """The wall ``label`` (kind, thickness, side) as the builder gives it at ``z``."""
        return self.cut.wall(label)

    @property
    def walls(self) -> tuple[Any, ...]:
        return tuple(self.cut.walls)


def _match_vertices(points: np.ndarray, graph: Any, tol: float) -> list[tuple[str, float] | None]:
    """For each mid-surface vertex, a run of the graph it lies on and its ``t`` there."""
    out: list[tuple[str, float] | None] = [None] * len(points)
    for run in (*graph.loop, *graph.webs):
        pts = _dedupe(np.asarray(run.points, float)[:, :2])
        tt = run_t(pts)
        d = np.linalg.norm(points[:, None, :] - pts[None, :, :], axis=2)
        k = d.argmin(1)
        hit = d[np.arange(len(points)), k] <= tol
        for i in np.flatnonzero(hit):
            if out[i] is None:
                out[i] = (run.name, float(tt[k[i]]))
    return out


def probe(field_: BladeField | Any, s: float, plane: str = "z") -> SectionJet:
    """The section of the blade field at arc length ``s`` from the root (decision 0041).

    ``field_`` is a :class:`~implicit_geometry_kernel.blade.field.BladeField` or a blade,
    for which a field is built with the default tolerances. ``plane`` is ``"z"``, the
    authored plane; the normal plane comes with plan row CR9.
    """
    if plane != "z":
        raise NotImplementedError("probe(plane='normal') comes with plan row CR9; use plane='z'")
    fld = field_ if isinstance(field_, BladeField) else BladeField(field_)
    axis = reference_axis(fld.geo)
    z = float(axis.z_at(float(s))[0])
    frames = axis.frames(z)
    placement = JetPlacement(float(s), z, frames.point[0], frames.frame[0], frames.kappa[0], float(frames.ds_dz[0]))
    cut = fld.cut(z)
    mid = cut.mid_surface()
    pts = np.asarray(mid.points, float)
    tol = fld.tolerances.coincident_at(max(1.0, float(np.abs(pts).max())))
    matches = _match_vertices(pts, cut.shell_graph(), tol)
    moved = pts.copy()
    names = fld.run_names(z)
    unmatched = 0
    for i, m in enumerate(matches):
        if m is None or m[0] not in names:
            unmatched += 1
            continue
        moved[i] = fld.point(m[0], m[1], z)[0, :2]
    z0, z1 = fld._bay(z)
    at_station = z in (z0, z1)
    provenance = JetProvenance(
        source="field",
        gap_bound_m=0.0 if at_station else float(fld.bay_gap(z)),
        stations=(z0, z1),
        fidelity=fld.tolerances.fidelity,
        unmatched=unmatched,
    )
    return SectionJet(float(s), z, plane, placement, provenance, cut, replace(mid, points=moved))
