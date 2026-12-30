"""Loftable shell graph, mid-surface partitions and topology events.

Built from a ``SectionCut``: caps are partitions on the skin loop, webs are
branches.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Tuple

import numpy as np

from implicit_geometry_kernel._numeric import feet_where_it_stops
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

if TYPE_CHECKING:
    from implicit_geometry_kernel.blade.cut import SectionCut


def _polyline_length(points) -> float:
    p = np.asarray(points, float)[:, :2]
    return float(np.sum(np.linalg.norm(np.diff(p, axis=0), axis=1))) if len(p) > 1 else 0.0


@dataclass(frozen=True)
class MidSegment:
    """One straight piece of a wall mid-surface: point indices, name and wall layers (inside first)."""

    start: int
    end: int
    name: str
    kind: str  # "skin" or "web" ("skin" also for a cap merged into its skin)
    layers: Tuple[str, ...]  # SectionWall labels, inside first: (cap, skin) along a bond


@dataclass(frozen=True)
class MidSurface:
    """The walls of a ``SectionCut`` as a graph of oriented mid-surface segments."""

    points: np.ndarray  # (n, 2) blade-frame x, y
    segments: Tuple[MidSegment, ...]
    z: float = 0.0

    @property
    def length(self) -> np.ndarray:
        P = self.points
        return np.array([float(np.linalg.norm(P[s.end] - P[s.start])) for s in self.segments])


@dataclass(frozen=True)
class ShellRun:
    """One loftable run of the shell graph (a partition on the wall, or a web).

    ``surface`` is ``skin``, ``web``, ``rib``, or ``core`` / ``insert`` (solids).
    ``kind`` is the colour / feature class: ``cap`` on a stacked skin partition,
    the member name on a rib face, otherwise ``surface``.
    """

    name: str
    surface: str
    kind: str
    layers: Tuple[str, ...]
    points: np.ndarray
    thickness: float
    requires_eccentricity: bool = False
    eccentricity_m: float = 0.0
    layer_thicknesses_m: Tuple[float, ...] = ()
    skin_side: str | None = None
    reference_surface: str = "skin_mid"
    #: thickness at each point, where it varies along the run (the trailing-edge
    #: bond, decision 0030); empty where ``thickness`` holds everywhere
    node_thickness_m: Tuple[float, ...] = ()
    #: depth from the outer mould line to the section's mid-line at each point, the
    #: most a stack laid from the mould line can take without meeting the other
    #: side's (decision 0030); empty where not computed, ``inf`` ahead of the thickest point
    available_depth_m: Tuple[float, ...] = ()


@dataclass(frozen=True)
class PartitionEdge:
    """Feature line between two adjacent loop partitions at one station.

    ``point`` is the meeting vertex in the blade frame ``(x, y, z)``. Cap edges
    are the pairs whose names include a stacked cap run.
    """

    z: float
    name_a: str
    name_b: str
    point: np.ndarray


@dataclass(frozen=True)
class ShellGraph:
    """Loftable shell: one skin loop of partitions, web branches, and rib faces.

    Rib faces sit in ``faces`` at the member's ``z`` only, and the tip closure
    (``kind="tip_closure"``, skin partition) on the tip station only. They are not
    lofted with the skin loop.
    """

    z: float
    loop: Tuple[ShellRun, ...]
    webs: Tuple[ShellRun, ...]
    faces: Tuple[ShellRun, ...] = ()
    branches: Tuple[ShellRun, ...] = ()
    solids: Tuple[ShellRun, ...] = ()
    # TE vertex on a physical aft face, including where a cap interrupts
    # the named closure partition. Stored in the blade frame before splitting.
    _aft_face_vertex: tuple[float, float] | None = None
    # A neighbouring material run limits the extent of the exposed aft skin.
    _aft_face_clipped: bool = False

    def runs(self) -> Tuple[ShellRun, ...]:
        """Every run of the graph: loop, webs and solids.

        Returns
        -------
        tuple of ShellRun
            Loop runs, then webs, then solids.
        """
        return self.loop + self.webs + self.solids

    def skeleton(self):
        """Tagged skeleton nodes of this station (junctions, partition boundaries, free edges).

        See :mod:`implicit_geometry_kernel.blade.skeleton` (decision 0015).
        """
        from implicit_geometry_kernel.blade.skeleton import section_skeleton

        return section_skeleton(self)

    def cap_sub_partitions(self):
        """The stacked cap runs of this station as :class:`~implicit_geometry_kernel.structure.SubPartition` bands.

        Each cap is a whole-run band (``t_range=(0, 1)``) on its own partition,
        kind ``spar_cap``, with the run's thickness, layers and eccentricity
        ``(eccentricity_m, 0)`` (decision 0016). A view only: the geometry and
        the cap runs are unchanged.
        """
        from implicit_geometry_kernel.structure import SubPartition

        return tuple(
            SubPartition(
                name=run.name, host=run.name, t_range=(0.0, 1.0), thickness=float(run.thickness),
                z_range=None, eccentricity=(float(run.eccentricity_m), 0.0), kind="spar_cap",
                layers=tuple(run.layers),
            )
            for run in self.loop
            if run.kind == "cap"
        )

    def arc_intervals(self) -> dict[str, Tuple[float, float]]:
        """Each run's interval ``(a0, a1)`` of arc length in metres (decision 0037).

        Loop partitions share one coordinate ``a`` along the skin loop's mid-line,
        from 0 at the start of the first loop run, following the runs' own point
        order; the intervals tile ``[0, loop length]`` with no gap or overlap. A web
        or branch has its own, ``(0, length)``. A run's normalised ``t`` is
        ``(a - a0) / (a1 - a0)``, and a metric inset is a distance in ``a``.

        Returns
        -------
        dict
            Run name to ``(a0, a1)`` in metres.
        """
        cached = self.__dict__.get("_arc_intervals")
        if cached is not None:
            return dict(cached)
        out: dict[str, Tuple[float, float]] = {}
        loop = list(self.loop)
        if loop:
            order = self._loop_order(loop)
            a = 0.0
            for run in order:
                length = _polyline_length(run.points)
                out[run.name] = (a, a + length)
                a += length
        for run in (*self.webs, *self.branches):
            out[run.name] = (0.0, _polyline_length(run.points))
        # The graph is frozen, so its intervals are computed once (hot in the mesher).
        self.__dict__["_arc_intervals"] = dict(out)
        return out

    def _loop_order(self, loop: list) -> list:
        """The loop runs in chain order from ``loop[0]``, each followed in its own point order.

        Taken from :meth:`closed_loop_chain`, which joins the runs at their shared ends;
        the list order of ``self.loop`` is not a chain on every layout (BG-107). Where the
        runs do not close into one consistently oriented ring, the list order is kept.
        """
        fallback = [loop[0], *reversed(loop[1:])]
        chain = self.closed_loop_chain(rel_tol=DEFAULT_TOLERANCES.coincident)
        if chain is None or len(chain) != len(loop) or len({rev for _, _, rev in chain}) != 1:
            return fallback
        names = [name for name, _, _ in chain]
        by_name = {run.name: run for run in loop}
        if loop[0].name not in names or len(by_name) != len(loop):
            return fallback
        i = names.index(loop[0].name)
        seq = names[i:] + names[:i]
        if chain[0][2]:
            seq = [seq[0], *reversed(seq[1:])]
        return [by_name[n] for n in seq]

    def partition_edges(self) -> Tuple[PartitionEdge, ...]:
        """``(z, name_a, name_b) → xy`` where two loop runs share an endpoint.

        Returns
        -------
        tuple of PartitionEdge
            One edge per shared endpoint.
        """
        loop = self.loop
        if len(loop) < 2:
            return ()
        z = float(self.z)
        scale = max(1.0, max(float(np.max(np.abs(r.points[:, :2]))) for r in loop))
        tol = 1e-9 * scale
        out = []
        seen: set = set()
        for i, a in enumerate(loop):
            a_ends = (np.asarray(a.points[0], float), np.asarray(a.points[-1], float))
            for b in loop[i + 1:]:
                if a.name == b.name:
                    continue
                for pa in a_ends:
                    for pb in (np.asarray(b.points[0], float), np.asarray(b.points[-1], float)):
                        if float(np.linalg.norm(pa[:2] - pb[:2])) > tol:
                            continue
                        key = frozenset((a.name, b.name))
                        if key in seen:
                            continue
                        seen.add(key)
                        out.append(PartitionEdge(z, a.name, b.name, 0.5 * (pa + pb)))
        return tuple(out)

    def edge(self, name_a: str, name_b: str) -> PartitionEdge | None:
        """The partition edge between two loop runs.

        Parameters
        ----------
        name_a, name_b : str
            The two run names, in either order.

        Returns
        -------
        PartitionEdge or None
            The edge, or None if the runs do not meet.
        """
        want = {name_a, name_b}
        for e in self.partition_edges():
            if {e.name_a, e.name_b} == want:
                return e
        return None

    def closed_loop_chain(self, *, rel_tol: float = 1e-6):
        """Ordered ``(name, xy, reversed)`` ring, or ``None`` if partitions do not meet.

        Parameters
        ----------
        rel_tol : float, optional
            Gap at which run ends meet, as a fraction of the section scale (default
            1e-6).
        """
        strips = [(r.name, np.asarray(r.points[:, :2], float)) for r in self.loop if len(r.points) >= 2]
        if not strips:
            return None
        scale = max(1.0, max(float(np.max(np.abs(xy))) for _, xy in strips))
        return _chain(strips, rel_tol * scale)

    def loop_polygon(self) -> np.ndarray:
        """Closed ``(N, 2)`` mid-loop from ordered partitions (the snap/query contour).

        Returns
        -------
        numpy.ndarray
            The loop, shape ``(N, 2)``.

        Raises
        ------
        ValueError
            If the graph has no loop runs.
        """
        strips = [(r.name, np.asarray(r.points[:, :2], float)) for r in self.loop if len(r.points) >= 2]
        if not strips:
            raise ValueError("shell graph has no loop runs")
        chain = self.closed_loop_chain(rel_tol=1e-9)
        if chain is None:
            ring = np.vstack([xy for _, xy in strips])
        else:
            ring = np.vstack([xy[::-1] if rev else xy for _, xy, rev in chain])
        if len(ring) and not np.allclose(ring[0], ring[-1]):
            ring = np.vstack([ring, ring[0]])
        return ring

    def with_web_feet_on_loop(self) -> "ShellGraph":
        """Check the shared-node contract: every web end is a vertex of the loop.

        Web ends are built on the skin loop (mid-surface, or the outer mould line
        with ``wall_reference="oml"``), so this only confirms coincidence. A web
        end farther than ``1e-9`` x the section scale from every loop vertex
        raises ``ValueError``: topology indexes, it never relocates (SG-035).
        The coincident web ends take the loop vertex's exact coordinates.

        Returns
        -------
        ShellGraph
            A graph whose web ends are exactly loop vertices.

        Raises
        ------
        ValueError
            If a web end is not on the loop.
        """

        if not self.loop or not self.webs:
            return self
        loop_xy = np.vstack([np.asarray(r.points, float) for r in self.loop])
        scale = max(1.0, float(np.max(np.abs(loop_xy[:, :2]))))
        tol = 1e-9 * scale
        webs = []
        for web in self.webs:
            pts = np.array(web.points, float, copy=True)
            for i in (0, -1):
                dist = np.linalg.norm(loop_xy[:, :2] - pts[i, :2], axis=1)
                j = int(np.argmin(dist))
                if float(dist[j]) > tol:
                    raise ValueError(
                        f"web {web.name!r} end at {tuple(np.round(pts[i, :2], 9))} is "
                        f"{float(dist[j]):.3e} m from the nearest skin-loop vertex; web "
                        "feet must be loop vertices (SG-035)"
                    )
                pts[i] = loop_xy[j]
            webs.append(replace(web, points=pts))
        return replace(self, webs=tuple(webs))

    def offset_regions(self) -> Tuple:
        """Loop partitions that need constitutive eccentricity (cap footprints).

        Returns
        -------
        tuple
            The loop runs with a non-zero offset.
        """
        from implicit_geometry_kernel.contract import LaminateOffsetRegion

        return tuple(
            LaminateOffsetRegion(
                name=run.name,
                requires_eccentricity=True,
                eccentricity_m=float(run.eccentricity_m),
                layers=run.layers,
                layer_thicknesses_m=run.layer_thicknesses_m,
                skin_side=run.skin_side,
                reference_surface=run.reference_surface,
            )
            for run in self.loop
            if run.requires_eccentricity
        )


@dataclass(frozen=True)
class TopologyEvent:
    """A run present on only one of two stations: no label lerp across the gap.

    ``z`` is the span position of the change where it has been located
    (:func:`~implicit_geometry_kernel.blade.topology_events`, decision 0039); ``None`` from :func:`~implicit_geometry_kernel.blade.topology_diff`,
    which only compares two stations.
    """

    kind: str
    name: str
    side: str  # "lost" (in the first graph only) or "gained"
    z: float | None = None


@dataclass(frozen=True)
class TopologyDiff:
    """Shared loft names plus events when two station signatures differ."""

    shared: Tuple[str, ...]
    events: Tuple[TopologyEvent, ...]


def shared_loft_names(names_a, names_b) -> Tuple[str, ...]:
    """Names to loft between stations: intersection, order of ``names_a``. No lerp."""
    present = set(names_b)
    return tuple(n for n in names_a if n in present)


def _event_kind(run: ShellRun, side: str) -> str:
    if run.surface == "rib":
        return "lost_rib" if side == "lost" else "gained_rib"
    if run.kind == "tip_closure":
        return "lost_tip_closure" if side == "lost" else "gained_tip_closure"
    if run.surface == "stringer":
        return "lost_stringer" if side == "lost" else "gained_stringer"
    if run.surface == "web" or run.kind == "web":
        return "dropped_web" if side == "lost" else "added_web"
    if run.kind == "cap":
        return "cap_runout" if side == "lost" else "cap_onset"
    return "bay_merge" if side == "lost" else "bay_split"


def _events_for(a_runs, b_runs) -> list:
    by_a = {r.name: r for r in a_runs}
    by_b = {r.name: r for r in b_runs}
    events = []
    for name, run in by_a.items():
        if name not in by_b:
            events.append(TopologyEvent(_event_kind(run, "lost"), name, "lost"))
    for name, run in by_b.items():
        if name not in by_a:
            events.append(TopologyEvent(_event_kind(run, "gained"), name, "gained"))
    return events


def topology_diff(a: ShellGraph, b: ShellGraph) -> TopologyDiff:
    """Compare two shell graphs. Loft ``shared``; do not invent missing strips.

    Rib faces, the tip closure and partial-span stringers are topology events when
    present on only one station; they are not lofted (``shared`` is skin and web names).
    """
    shared = shared_loft_names([r.name for r in a.runs()], [r.name for r in b.runs()])
    events = _events_for(a.runs(), b.runs())
    events.extend(_events_for(a.faces, b.faces))
    events.extend(_events_for(a.branches, b.branches))
    return TopologyDiff(shared, tuple(events))


def topology_signature(graph: ShellGraph) -> frozenset:
    """The names of a station's runs, faces and branches: its topology (decision 0039)."""
    return frozenset(r.name for r in (*graph.runs(), *graph.faces, *graph.branches))


def topology_events(geo, zs, *, tol: float | None = None) -> Tuple[TopologyEvent, ...]:
    """Topology events along the span, each at the position where it happens (decision 0039).

    The signature (:func:`~implicit_geometry_kernel.blade.topology_signature`) is a step function of ``z``. Between
    consecutive ``zs`` whose signatures differ, each run that appears or goes is
    located by bisection to within ``tol`` metres (default the solve tolerance times the span of
    ``zs``) and reported with ``z``, the first position past the change. Applying
    the events in order from ``zs[0]`` rebuilds the signature at every one of ``zs``.
    A run that appears and goes again between two of ``zs`` is not seen: sample
    finely enough for the features of interest.
    """
    z = [float(v) for v in zs]
    if len(z) < 2 or any(b <= a for a, b in zip(z, z[1:])):
        raise ValueError("zs must be two or more increasing span positions")
    step = (z[-1] - z[0]) * DEFAULT_TOLERANCES.solve if tol is None else float(tol)
    cache: dict[float, frozenset] = {}

    def sig(v: float) -> frozenset:
        if v not in cache:
            cache[v] = topology_signature(geo.section_at(v).shell_graph())
        return cache[v]

    out: list[TopologyEvent] = []
    for a, b in zip(z, z[1:]):
        if sig(a) == sig(b):
            continue
        diff = topology_diff(geo.section_at(a).shell_graph(), geo.section_at(b).shell_graph())
        for e in diff.events:
            lo, hi = a, b
            present_lo = e.side == "lost"  # a lost run is present at a, gone at b
            while hi - lo > step:
                mid = 0.5 * (lo + hi)
                if (e.name in sig(mid)) == present_lo:
                    lo = mid
                else:
                    hi = mid
            out.append(TopologyEvent(e.kind, e.name, e.side, hi))
    return tuple(sorted(out, key=lambda e: (e.z, e.side, e.name)))


def _side_from_name(name: str) -> str | None:
    key = name.lower()
    if "suction" in key:
        return "suction_surface"
    if "pressure" in key:
        return "pressure_surface"
    return None


def shell_strips_from_graph(cut: SectionCut):
    """Shell hand-off: one ``ShellMidlineStrip`` per loftable run (caps as partitions).

    Loop and web runs only. Sandwich cores and inserts stay on ``ShellGraph.solids``.
    ``cut.walls`` still lists solid caps. The strip type is unchanged (Wave 3);
    ``build_shell_midline_strips`` is the station skin+web emit, not a second
    cap surface.
    """
    from implicit_geometry_kernel.contract import ShellMidlineStrip

    strips = []
    graph = shell_graph(cut)
    for run in graph.loop + graph.webs:
        side = _side_from_name(run.name)
        strips.append(
            ShellMidlineStrip(
                label=run.name,
                kind=run.kind,
                midline_twisted_pitch_axis_blade_frame=np.asarray(run.points[:, :2], float),
                thickness_m=float(run.thickness),
                closed=False,
                surface=side if run.kind == "cap" else None,
                skin_side=run.skin_side or (side if run.kind == "skin" else None),
                reference_face=run.reference_surface,
                layers=run.layers,
                layer_thicknesses_m=run.layer_thicknesses_m,
                requires_eccentricity=bool(run.requires_eccentricity),
                eccentricity_m=float(run.eccentricity_m),
            )
        )
    return tuple(strips)


def _chain(strips, tol):
    """Order open polylines into one closed loop: [(label, xy, reversed)], or None."""
    if not strips:
        return None
    left = list(strips)
    label, xy = left.pop(0)
    out = [(label, xy, False)]
    end = xy[-1]
    while left:
        for k, (lb, p) in enumerate(left):
            if np.linalg.norm(p[0] - end) <= tol:
                out.append((lb, p, False))
                end = p[-1]
                break
            if np.linalg.norm(p[-1] - end) <= tol:
                out.append((lb, p, True))
                end = p[0]
                break
        else:
            return None
        left.pop(k)
    if np.linalg.norm(end - xy[0]) > tol:
        return None
    return out


from implicit_geometry_kernel.blade.shell_graph_build import (  # noqa: E402
    _mid_surface as _mid_surface,
    _rib_faces,
    _runs_of,
    _solid_runs,
    _stringer_branches,
)


def _clockwise_loop(loop: Tuple[ShellRun, ...]) -> Tuple[ShellRun, ...]:
    """Every loop partition with its points running clockwise round the section.

    A run's own ``t`` (0 at its first point) is what sub-partitions and layer
    extents measure their windows in, so it must keep its sense along the span:
    the cut builds a cap partition from whichever end its segments start at,
    which can change between two stations (BG-093). Per-point data are reversed
    with the points.
    """
    strips = [(r.name, np.asarray(r.points[:, :2], float)) for r in loop if len(r.points) >= 2]
    if len(strips) != len(loop) or len({n for n, _ in strips}) != len(strips):
        return loop
    scale = max(1.0, max(float(np.max(np.abs(xy))) for _, xy in strips))
    chain = _chain(strips, 1e-6 * scale)
    if chain is None:
        return loop
    ring = np.vstack([xy[::-1] if rev else xy for _, xy, rev in chain])
    x, y = ring[:, 0], ring[:, 1]
    ccw = float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)) > 0.0
    turn = {name for name, _, rev in chain if rev != ccw}
    if not turn:
        return loop

    def flipped(r: ShellRun) -> ShellRun:
        return replace(
            r,
            points=np.ascontiguousarray(r.points[::-1]),
            node_thickness_m=tuple(reversed(r.node_thickness_m)),
            available_depth_m=tuple(reversed(r.available_depth_m)),
        )

    return tuple(flipped(r) if r.name in turn else r for r in loop)



def _footprint_length(cap, cap_idx: np.ndarray, host: np.ndarray, host_idx: np.ndarray, webs) -> float:
    """The length of skin under one bond of a cap; an end that stops in a web is at that web's foot (BG-317)."""
    line = np.asarray(cap.points, float)
    order = np.argsort(host_idx, kind="stable")
    pairs = host[host_idx[order]]
    length = _polyline_length(pairs)
    for e, foot in zip((0, -1), feet_where_it_stops(line, line[cap_idx[order]], pairs, webs)):
        if foot is None:
            continue
        inward = pairs[1 if e == 0 else -2] - pairs[e]
        gap = pairs[e] - foot
        length += float(np.copysign(np.linalg.norm(gap), gap @ inward))
    return max(length, 0.0)


def _check_cap_runs(cut: SectionCut, loop) -> None:
    """Raise if a cap's runs on the skin loop are not as long as its footprint (BG-207).

    A cap's footprint is the length of skin it is bonded to, read from the section's
    cap wall. The loop's cap runs (one name, or one per bay) should cover it, less at
    most a piece shorter than the skin is thick, or than half a web, at each end, which
    the footprint split leaves to the skin in the corner of a junction. The shell mesh and the thin-walled
    section both start from these runs, so a shorter run is cap counted as skin. A run
    may be longer by up to the split's sliver window at each end (1 % of the side): a
    cap end that close to a panel's end is taken to the panel's end, by design.

    Parameters
    ----------
    cut : SectionCut
        The section, with its walls and their bonds.
    loop : tuple of ShellRun
        The skin loop's runs, on the mid-surface.

    Raises
    ------
    ValueError
        If a cap's runs are shorter than its footprint by more than twice the
        larger of the skin's thickness and half the thickest web, and the gap tolerance, or longer by more than twice the
        sliver window.
    """

    walls = {w.label: w for w in cut.walls}
    webs = [(np.asarray(w.points, float), float(w.thickness)) for w in cut.walls_of("web")]
    runs: dict = {}
    sides: dict = {}
    for run in loop:
        side = getattr(run, "skin_side", None)
        sides[side] = sides.get(side, 0.0) + _polyline_length(run.points)
        if run.kind == "cap":
            base = run.name.split(":")[0]
            runs[base] = runs.get(base, 0.0) + _polyline_length(run.points)
    for cap in cut.walls_of("cap"):
        footprint, skin = 0.0, 0.0
        for host_label, (cap_idx, host_idx) in cap.bonds.items():
            host = walls.get(host_label)
            if host is None:
                continue
            idx = np.unique(np.asarray(host_idx, int))
            if idx.size > 1:
                footprint += _footprint_length(cap, np.asarray(cap_idx, int), np.asarray(host.points, float)[:, :2],
                                               np.asarray(host_idx, int), webs)
            skin = max(skin, float(host.thickness))
        # the split leaves to the skin a piece that ends inside a web (half its thickness)
        corner = max([skin, *(0.5 * float(w.thickness) for w in cut.walls_of("web"))])
        if footprint == 0.0:
            continue
        covered = runs.get(cap.label, 0.0)
        gap = DEFAULT_TOLERANCES.gap
        side_length = sides.get(f"{cap.side}_surface", 0.0)
        short = footprint - covered > 2.0 * corner + gap
        long = covered - footprint > 2.0 * max(0.01 * side_length, skin) + gap
        if short or long:
            raise ValueError(
                f"shell graph: cap {cap.label!r} at z = {float(cut.z):.6g} m has runs "
                f"{covered:.6g} m long on the skin where its footprint is "
                f"{footprint:.6g} m; the graph would count the difference as skin (BG-207)"
            )


def shell_graph(cut: SectionCut, include_solids: bool = True) -> ShellGraph:
    """Loftable shell graph: skin partitions, web branches, rib faces and stringers.

    Sandwich cores and inserts sit on ``solids`` by default (polygon
    boundaries). Pass ``include_solids=False`` to omit them. They are never
    on the loftable loop.

    Parameters
    ----------
    cut : SectionCut
        The section.
    include_solids : bool, optional
        Keep sandwich cores and inserts on ``solids`` (default True).

    Returns
    -------
    ShellGraph
        The graph.
    """

    cached = getattr(cut, "_partition_graph", None)
    if cached is not None:
        if include_solids:
            if not cached.solids:
                return replace(cached, solids=_solid_runs(cut))
            return cached
        if cached.solids:
            return replace(cached, solids=())
        return cached
    ms = _mid_surface(cut)
    skins = tuple(s for s in ms.segments if s.kind == "skin")
    webs = tuple(s for s in ms.segments if s.kind == "web")
    loop = _clockwise_loop(_runs_of(ms, skins, cut, "skin"))
    _check_cap_runs(cut, loop)
    web_runs = _runs_of(ms, webs, cut, "web")
    if getattr(cut, "_wall_reference", "mid") == "oml":
        # Imported here: shell_graph_build imports this module (cycle).
        from implicit_geometry_kernel.blade.shell_graph_build import outer_surface_loop

        loop, web_runs = outer_surface_loop(loop, web_runs, float(cut.z))
    graph = ShellGraph(float(cut.z), loop, web_runs).with_web_feet_on_loop()
    solids = _solid_runs(cut) if include_solids else ()
    branches = _stringer_branches(cut)
    if getattr(cut, "_trailing_edge", "pinch") == "medial":
        from implicit_geometry_kernel.blade.trailing_edge import apply_trailing_edge

        graph, bond = apply_trailing_edge(graph, cut)
        branches = tuple(branches) + bond
    return replace(graph, faces=_rib_faces(cut, graph), branches=branches, solids=solids)


def partition_edge_curve(geo, name_a: str, name_b: str, zs) -> np.ndarray:
    """Spanwise polyline of a named partition edge (graph vertices, not Newton).

    Stations where the pair is missing or the cut is infeasible are omitted
    (no label lerp).
    """
    from implicit_geometry_kernel.contract import InfeasibleSectionGeometry

    out = []
    for z in np.asarray(zs, float).ravel():
        try:
            edge = geo.section_at(float(z)).shell_graph().edge(name_a, name_b)
        except InfeasibleSectionGeometry:
            continue
        if edge is not None:
            out.append(edge.point)
    return np.vstack(out) if out else np.zeros((0, 3), dtype=float)


__all__ = [
    "MidSegment",
    "MidSurface",
    "PartitionEdge",
    "ShellGraph",
    "ShellRun",
    "TopologyDiff",
    "TopologyEvent",
    "partition_edge_curve",
    "shared_loft_names",
    "shell_graph",
    "shell_strips_from_graph",
    "topology_diff",
]

