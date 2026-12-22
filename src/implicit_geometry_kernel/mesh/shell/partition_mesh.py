"""The (t, z) partition mesher: a structured quad grid on every partition (decision 0015).

:func:`partition_mesh` meshes each skin and web partition of the shell graph as
its own (t, z) patch: ``t`` across the partition by normalised arc length
(:func:`~implicit_geometry_kernel.blade.skeleton.run_t`), ``z`` along the span
at the mesh stations. Each patch is a structured grid of quads, so element
edges follow the partition's own coordinates.

Nodes are shared by skeleton identity, not welded by coordinate: a partition
boundary is one node per station, used by both partitions, and a web foot is
the skin node at that boundary or vertex. Mesh lines run through every
skeleton point on a partition (web feet) and through every sub-partition band
edge (decision 0016), so a thickness or eccentricity step lies on an element
edge.

Nodes lie on the section mid-line at each station (the cut's run polylines).
The closed skin loop is split at the web feet into patches. Each patch uses
its own normalised arc coordinate and sizes its strips across the span.
Adjacent patches and the web use the same foot node. A terminating web holds
its foot lines as skin patch boundaries beyond its end (decision 0018).
Partition edges are tracked by kind and position within their own web bay.
Stringers are strips from a foot to a free edge. Each skin quad takes the
partition its middle lies in at the lower station of its bay. Ribs and the tip
closure are triangle fills on the station's skin and web nodes. Every node row
is a station cut, so a web foot is where the web's mid-line meets the skin's
there and lies on both (``check_junctions``, decision 0017); no node is
interpolated between stations.

A ``trailing_edge="medial"`` blade (decision 0030, R9 Section 3.18): the ring
starts at the ``trailing_edge_closure``, or at the TE vertex inside it if
a cap interrupts the face along the span (BG-127). The closure's
segments take their own count at each station and shut onto the trailing-edge
vertex where it is absent, and a bay whose counts differ is zipped into quads
and triangles (the only skin triangles). The ``trailing_edge_bond`` branch is a
strip like a stringer, surface ``"trailing_edge_bond"``, each element with the
mean section thickness at its nodes.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, replace
from typing import Any, Sequence

import numpy as np

from implicit_geometry_kernel.blade.loft.parallel_cuts import ParallelCuts, prefetch_shell_graphs, shell_graph_at
from implicit_geometry_kernel.blade.digest import geometry_digest
from implicit_geometry_kernel.blade.hosts import resolve_insets
from implicit_geometry_kernel.blade.skeleton import run_point_at, run_t
from implicit_geometry_kernel.blade.trailing_edge import BOND_NAME, CLOSURE_NAME
from implicit_geometry_kernel.blade.topology.sizing import GRADING, graded_edge
from implicit_geometry_kernel.mesh.fill import triangulate_ring
from implicit_geometry_kernel.mesh.shell.aft_patch import (
    _aft_bay_strips,
    _inboard_foot_guides,
    _mesh_clipped_aft_bays,
    _narrow_strip_rows,
    _relax_aft_quads,
    _restore_closure_edge_spacing,
    _stitch_aft_patch,
    _true_intervals,
)
from implicit_geometry_kernel.mesh.shell.orient import _oriented
from implicit_geometry_kernel.mesh.shell.invariants import check_junctions, check_shell_mesh
from implicit_geometry_kernel.mesh.shell.local_transition import _narrow_strip_skew_rows, _splice_refined_bays
from implicit_geometry_kernel.mesh.shell.spanwise import _freeze_sagitta, _le_te_points
from implicit_geometry_kernel.mesh.quality.jacobian import ACCEPTABLE, linear_jacobian_quality
from implicit_geometry_kernel.mesh.quality.metrics import _measure, element_quality
from implicit_geometry_kernel.mesh.quality import quality_rollup, volume_ratio_from_edges
from implicit_geometry_kernel.mesh.tables import assemble
from implicit_geometry_kernel.mesh.shell.types import MeshRecipe, ShellMesh, SkeletonLine
from implicit_geometry_kernel.mesh.shell.stations import (
    _anchor_stations, _band_events, _bracket_change, _event_cut, _shell_events, _web_events, mesh_stations,
)
from implicit_geometry_kernel.mesh.shell.smooth_section import (
    SECTION_CURVES,
    check_curve,
    foot_on_both,
    member_curve,
    ring_curve,
)
from implicit_geometry_kernel.provenance import emit_event
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

_T_TOL = DEFAULT_TOLERANCES.parameter


class PartitionMeshError(ValueError):
    """The blade is outside what the partition mesher handles yet."""


@dataclass(frozen=True)
class _ClosureTrial:
    """Closure repair with the column counts and nodes of its perimeter rows."""

    changeovers: tuple[float, ...]
    columns: dict
    points: dict
    loop_parameters: dict
    graded: bool = False


def _graph_signature(graph) -> tuple:
    chain = graph.closed_loop_chain()
    if chain is None:
        raise PartitionMeshError(
            f"station z={float(graph.z):g}: the skin loop is not closed; the partition mesher needs a closed loop"
        )
    return tuple(name for name, _, _ in chain), tuple(sorted(w.name for w in graph.webs))


def station_ring_points(graph) -> np.ndarray:
    """The skin loop's vertices of a section's shell graph, in loop order, as one closed ring."""
    chain = _graph_signature(graph)[0]
    return _station_loop(graph, _flipped(graph), chain, 1.0, 1.0).points


def _flipped(graph) -> frozenset:
    """Loop partitions whose points run against the loop direction at this station."""
    chain = graph.closed_loop_chain() or ()
    return frozenset(name for name, _, rev in chain if rev)


def _along(t: float, flip: bool) -> float:
    """A run's own ``t`` as ``t`` along the loop direction."""
    return 1.0 - float(t) if flip else float(t)


def _closest_t(points: np.ndarray, xy: np.ndarray) -> tuple[float, float]:
    """``(t, distance)`` of the point on a run polyline closest to ``xy``."""
    pts = np.asarray(points, float)[:, :2]
    tt = run_t(pts)
    a, b = pts[:-1], pts[1:]
    d = b - a
    dd = np.einsum("ij,ij->i", d, d)
    u = np.where(dd > 0.0, np.einsum("ij,ij->i", np.asarray(xy, float)[:2] - a, d) / np.where(dd > 0.0, dd, 1.0), 0.0)
    u = np.clip(u, 0.0, 1.0)
    q = a + u[:, None] * d
    dist = np.linalg.norm(q - np.asarray(xy, float)[:2], axis=1)
    k = int(np.argmin(dist))
    return float(tt[k] + u[k] * (tt[k + 1] - tt[k])), float(dist[k])


def _web_feet(skeleton, web: str, loop_names: Sequence[str], flip: frozenset) -> dict:
    """``{end: (host, t)}`` of a web's feet on the loop, ``t`` along the loop direction."""
    out: dict = {}
    by_key = skeleton.by_key()
    for end in (0, 1):
        node = by_key.get(("junction", web, end))
        if node is None:
            continue
        for host in loop_names:
            t = node.runs.get(host)
            if t is not None:
                out[end] = (host, _along(t, host in flip))
                break
    return out


def _band_t(band, z: float) -> tuple[float, float]:
    """A band's ``(t0, t1)`` at ``z``, its span window's end value outside the window."""
    if band.z_range is not None:
        z = min(max(float(z), band.z_range[0]), band.z_range[1])
    t0, t1 = band.t_window(float(z))
    return float(t0), float(t1)


def _breakpoints(skeleton, run, bands: Sequence[Any], flip: bool = False, z: float = 0.0) -> dict:
    """``{key: t}`` of interior points on ``run`` that a mesh line must pass through.

    ``t`` runs along the loop direction: a run stored against it (``flip``) has
    its own ``t`` reversed, so the mesh walks every loop partition the same way.
    Web junctions are left out: :func:`partition_mesh` places those itself, so
    a web that starts or stops inside the span keeps its mesh line.
    """
    out: dict = {}
    for node in skeleton.nodes:
        if node.key[0] == "junction":
            continue
        t = node.runs.get(run.name)
        if t is not None and _T_TOL < t < 1.0 - _T_TOL:
            out[node.key] = _along(t, flip)
    for s in bands:
        if s.host != run.name:
            continue
        for k, t in enumerate(_band_t(s, z)):
            if _T_TOL < t < 1.0 - _T_TOL:
                out[("band", s.name, k)] = _along(t, flip)
    return out


def _segment_breaks(t_by_key: dict) -> list:
    """Sorted ``[(key, t)]`` with the run ends; coincident breakpoints merged."""
    items = sorted(t_by_key.items(), key=lambda kv: kv[1])
    merged: list = [(("end", 0), 0.0)]
    for key, t in items:
        if abs(t - merged[-1][1]) <= _T_TOL:
            continue
        merged.append((key, t))
    if abs(1.0 - merged[-1][1]) <= _T_TOL:
        merged.pop()
    merged.append((("end", 1), 1.0))
    return merged


def _cells(ids: dict, j: int, web_names: Sequence[str]) -> list[list[int]]:
    """Node-id rings of the cells the webs cut the skin loop into at station ``j``."""
    cells = [list(ids[(j, "loop")][:-1])]
    for w in web_names:
        row = ids[(j, w)]
        a, b = row[0], row[-1]
        inner = row[1:-1]
        for c, cell in enumerate(cells):
            if a in cell and b in cell:
                ia, ib = cell.index(a), cell.index(b)
                n = len(cell)
                path_ab = [cell[(ia + k) % n] for k in range((ib - ia) % n + 1)]
                path_ba = [cell[(ib + k) % n] for k in range((ia - ib) % n + 1)]
                cells[c:c + 1] = [path_ab + inner[::-1], path_ba + inner]
                break
        else:
            raise PartitionMeshError(f"web {w!r} does not join two nodes of one cell at station {j}")
    return cells


def _closure_segments(loops, graphs, ring_breaks, held):
    """Locate the actual closure independently on each cut; close only its terminal strips.

    An absent face between two round, partitioned skin runs is ordinary skin.
    Only a pinched section adjacent to a resolved face terminates that face.
    A foot or a band that is still real away from the seam cannot be collapsed.
    """
    face = []
    for lp, row in zip(loops, ring_breaks):
        face.append({k for k, ((_, a), (_, b)) in enumerate(zip(row, row[1:]))
                     if b > a and lp.run_at(0.5 * (a + b)).name == CLOSURE_NAME})
    closed: list[set[int]] = [set() for _ in loops]
    if not any(face):
        return face, closed
    pinched = [not actual and getattr(g, "_aft_face_vertex", None) is None for actual, g in zip(face, graphs)]
    for start, stop in _true_intervals(pinched):
        neighbours = [j for j in (start - 1, stop) if 0 <= j < len(loops) and face[j]]
        if not neighbours:
            continue
        # A contiguous terminal strip on either side of the TE seam. At a
        # split face there may be one on each side, separated in ring order.
        common = set.intersection(*(face[j] for j in neighbours))
        for first, end in _true_intervals([k in common for k in range(len(ring_breaks[0]) - 1)]):
            seam = 0.0 if ring_breaks[neighbours[0]][first][1] <= _U_TOL else 1.0
            if seam == 1.0 and ring_breaks[neighbours[0]][end][1] < 1.0 - _U_TOL:
                continue
            # Every displaced interior line must be held on every pinched cut.
            if any((key[0] == "junction" or key not in held[j]) and abs(u - seam) > _U_TOL
                   for j in range(start, stop) for key, u in ring_breaks[j][first:end + 1]):
                continue
            if any((seam == 0.0 and first and ring_breaks[j][first - 1][1] > 0.0)
                   or (seam == 1.0 and end + 1 < len(ring_breaks[j]) and ring_breaks[j][end + 1][1] < 1.0)
                   for j in range(start, stop)):
                continue
            for j in range(start, stop):
                row = ring_breaks[j]
                for k in range(first, end + 1):
                    row[k] = (row[k][0], seam)
                closed[j].update(range(first, end))
    return face, closed


def _skin_counts(loops, breaks, held, face, closed):
    """Size each patch strip independently, sharing a count across its regular quad rows."""
    u = np.array([[v for _, v in row] for row in breaks])
    width = np.diff(u)
    measure = np.array([np.diff(np.interp(row, lp.u, lp.w)) for row, lp in zip(u, loops)])
    counts = np.maximum(1, np.ceil(measure - 1e-9).astype(int))
    fixed = []
    for k in range(width.shape[1]):
        keys = {breaks[0][k][0], breaks[0][k + 1][0]}
        real = [j for j, absent in enumerate(held) if keys.isdisjoint(absent) and k not in closed[j]]
        meets = width[real, k] <= _U_TOL if real else width[:1, k] <= _U_TOL
        if np.all(meets):
            counts[:, k] = 0
            continue
        if np.any(meets):
            counts[width[:, k] <= _U_TOL, k] = 0
            continue
        # Where a face borders ordinary skin, match the skin's count on both
        # rows. Counts may vary inside the face and vanish on a true pinch.
        on_face = np.array([k in f for f in face])
        shut = np.array([k in c for c in closed])
        regular = ~(on_face | shut)
        share = regular.copy()
        share[1:] |= regular[:-1]
        share[:-1] |= regular[1:]
        if share.any():
            counts[share, k] = counts[share, k].max()
        counts[shut, k] = 0
        if regular.all():
            fixed.append(k)
    # Even a very coarse h must leave a ring a transverse face can fill.
    while counts.sum(axis=1).min() < _MIN_LOOP_EDGES:
        j = int(np.argmin(counts.sum(axis=1)))
        candidates = fixed or list(np.flatnonzero(counts[j] > 0))
        k = max(candidates, key=lambda k: width[j, k] / counts[j, k])
        counts[counts[:, k] > 0, k] += 1
    return counts


def _space_held_lines(loops, breaks, held, hints, counts, zs):
    """Redistribute free columns across a physical bay after a feature ends.

    For each interval bounded by real features, equal steps in the graded
    edge measure give the target for its existing column counts. Approach
    that spacing gradually from either end of the span window where the
    interval is free. All lines in a group take the same blend, preserving
    order. Coincident endpoints of a zipped strip stay on their shared node.
    """
    groups: dict[tuple[int, int], list[int]] = {}
    for j, row in enumerate(breaks):
        free = [key in held[j] and key not in hints[j] for key, _ in row]
        for column in np.flatnonzero(counts[j] == 0):
            k = int(column)
            free[k] = free[k + 1] = False
        for first, stop in _true_intervals(free):
            groups.setdefault((first, stop), []).append(j)
    for (first, stop), stations in groups.items():
        for window in np.split(stations, np.flatnonzero(np.diff(stations) != 1) + 1):
            start, end = window[0], window[-1]
            for j in window:
                row, lp = breaks[j], loops[j]
                lo, hi = row[first - 1][1], row[stop][1]
                offsets = np.cumsum(counts[j, first - 1:stop])
                w0, w1 = np.interp([lo, hi], lp.u, lp.w)
                target = np.interp(w0 + (w1 - w0) * offsets[:-1] / offsets[-1], lp.w, lp.u)
                original = np.array([u for _, u in row[first:stop]])
                shift = target - original
                distance = max(abs(shift)) * lp.length
                if distance == 0:
                    continue
                # Limit extra tangential travel to a quarter of the spanwise
                # distance to the nearest cut that constrains this group.
                reach = min(zs[j] - zs[start - 1] if start else math.inf,
                            zs[end + 1] - zs[j] if end + 1 < len(zs) else math.inf)
                blend = min(1.0, 0.25 * reach / distance)
                for index, u in enumerate(original + blend * shift, first):
                    row[index] = (row[index][0], float(u))


def _skin_patches(keys, live_webs):
    """Segment ranges of the physical skin bays in one span interval.

    A held foot remains an interior grid line. Only a web with a strip in
    this span interval separates two selectable skin patches. The fore and
    aft bays wrap between the two feet of the same outermost web.
    """
    feet = [(k, key[1]) for k, key in enumerate(keys) if key[0] == "junction" and key[1] in live_webs]
    if not feet:
        yield slice(0, len(keys)), ""
        return
    cuts = [(0, feet[-1][1]), *feet, (len(keys) - 1, feet[0][1])]
    for (lo, left), (hi, right) in zip(cuts, cuts[1:]):
        if lo < hi:
            suffix = "" if left == right else ":between:" + ":".join(sorted((left, right)))
            yield slice(lo, hi + 1), suffix


def _skin_bay(a: Sequence[int], b: Sequence[int], sa: Sequence[int], sb: Sequence[int],
              ua: np.ndarray, ub: np.ndarray):
    """Skin elements of one bay, segment by segment round the ring.

    ``a`` and ``b`` are the two stations' ring rows, ``sa`` and ``sb`` the row
    index of each segment's first node (and of the closing node), ``ua`` and
    ``ub`` the ring ``u`` of each row node. A segment with the same count at
    both stations is a strip of quads. One whose count differs (only the
    trailing-edge closure, decision 0030) is zipped: walking both rows by
    their fraction along the segment, a quad where both advance together and a
    triangle where one row has an edge more to spend; a segment shut at one
    station becomes a row of triangles to its single node. Yields
    ``(element, owner, (i0, i1))``: owner 0 or 1 is the station whose run the
    element takes, ``i0, i1`` the element's edge on that station's row.
    """
    for k in range(len(sa) - 1):
        na, nb = sa[k + 1] - sa[k], sb[k + 1] - sb[k]
        if na == nb:
            for m in range(na):
                i, q = sa[k] + m, sb[k] + m
                yield (a[i], a[i + 1], b[q + 1], b[q]), 0, (i, i + 1)
            continue
        fa = _segment_fractions(ua, sa[k], na)
        fb = _segment_fractions(ub, sb[k], nb)
        i = q = 0
        while i < na or q < nb:
            left_a, left_b = na - i, nb - q
            if left_a and left_b and left_a == left_b:
                ia, qb = sa[k] + i, sb[k] + q
                yield (a[ia], a[ia + 1], b[qb + 1], b[qb]), 0, (ia, ia + 1)
                i, q = i + 1, q + 1
            elif left_b == 0 or (left_a and fa[i + 1] <= fb[q + 1]):
                ia, qb = sa[k] + i, sb[k] + q
                yield (a[ia], a[ia + 1], b[qb]), 0, (ia, ia + 1)
                i += 1
            else:
                ia, qb = sa[k] + i, sb[k] + q
                yield (a[ia], b[qb + 1], b[qb]), 1, (qb, qb + 1)
                q += 1


def _segment_fractions(u: np.ndarray, start: int, n: int) -> np.ndarray:
    """Fraction along a ring segment of its ``n + 1`` row nodes (all zero for a shut one)."""
    seg = np.asarray(u[start:start + n + 1], float)
    if n == 0:
        return np.zeros(1)
    return (seg - seg[0]) / max(float(seg[-1] - seg[0]), 1e-300)


#: Two mesh lines round the loop closer than this (in normalised loop arc
#: length) are one point: they share a node.
_U_TOL = DEFAULT_TOLERANCES.solve


#: A band edge closer than this fraction of the local chord to a web foot, a
#: partition boundary or another band edge, at every station where both are
#: there, is that line: an edge a file places by its own arc
#: measure lands a hair either side of the feature it was drawn on, and as two
#: lines it would cross that feature along the span.
_MERGE_CHORD = 1e-2

#: Where a band edge on its host's end waits, held, in the host's own ``t``.
_HOLD_T = 1e-3


def _merge_close_lines(real: list[dict], tols: Sequence[float]) -> tuple[list[dict], dict]:
    """Merge band-edge lines into the lines they stay within ``tols[j]`` of.

    Two lines merge when at least one is a band edge, both are real at some
    station, and they are within ``tols[j]`` (normalised ring ``u``) at every
    station where both are real; merging is transitive, but a group never holds
    two web feet or partition boundaries. A merged group is one line: real where
    any member is, at its foot or boundary where that is real, else at its first
    real member by key. Returns the stations' lines and ``{member: group key}``
    for every member that is not its group's key.
    """
    keys = sorted({k for at in real for k in at}, key=repr)
    parent = {k: k for k in keys}

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    fixed = {k for k in keys if k[0] != "band"}
    n_fixed = {k: int(k in fixed) for k in keys}
    candidates: set = set()
    for j, at in enumerate(real):
        order = sorted(at.items(), key=lambda kv: float(kv[1]))
        for i, (ka, ua) in enumerate(order):
            for kb, ub in order[i + 1:]:
                if float(ub) - float(ua) > tols[j]:
                    break
                if ka[0] == "band" or kb[0] == "band":
                    candidates.add(tuple(sorted((ka, kb), key=repr)))
    for ka, kb in sorted(candidates, key=repr):
        both = [j for j, at in enumerate(real) if ka in at and kb in at]
        if not all(abs(float(real[j][ka]) - float(real[j][kb])) <= tols[j] for j in both):
            continue
        ra, rb = find(ka), find(kb)
        if ra == rb or n_fixed[ra] + n_fixed[rb] > 1:
            continue
        # The group's key is its fixed line, else its first band edge by key.
        keep, drop = (ra, rb) if (ra in fixed or (rb not in fixed and repr(ra) < repr(rb))) else (rb, ra)
        parent[drop] = keep
        n_fixed[keep] += n_fixed[drop]
    alias = {k: find(k) for k in keys if find(k) != k}
    if not alias:
        return real, alias
    members: dict = {}
    for k in keys:
        members.setdefault(find(k), []).append(k)
    out = []
    for at in real:
        merged = {k: u for k, u in at.items() if k not in alias}
        for root, group in members.items():
            if len(group) < 2 or root in at:
                continue
            here = [k for k in group if k in at]
            if here:
                merged[root] = at[here[0]]
        out.append(merged)
    return out, alias


class _StationLoop:
    """The skin loop at one station as one closed ring along the loop direction.

    ``points`` run from the start of the first partition round to it again;
    ``u`` is their normalised arc length and ``w`` the graded edge measure,
    each partition's own measure laid end to end. ``boundaries`` holds the
    ``u`` of each partition boundary but the ring start.
    """

    def __init__(self, graph, flip: frozenset, loop_names: Sequence[str], h: float, chord: float):
        by_name = {r.name: r for r in graph.loop}
        self.runs = [by_name[n] for n in loop_names]
        self._h, self._chord = float(h), float(chord)
        self._oriented: list[np.ndarray] = []
        lengths = []
        for r in self.runs:
            p = np.asarray(r.points, float)
            p = p[::-1].copy() if r.name in flip else p
            self._oriented.append(p)
            lengths.append(float(np.sum(np.linalg.norm(np.diff(p[:, :2], axis=0), axis=1))) if len(p) > 1 else 0.0)
        self._lengths = lengths
        self.length = float(sum(lengths)) or 1.0
        self.s0 = np.concatenate([[0.0], np.cumsum(lengths)[:-1]]) / self.length
        self.s1 = np.cumsum(lengths) / self.length
        self.origin = 0.0
        self._build(())
        self.index = {r.name: i for i, r in enumerate(self.runs)}
        names = list(loop_names)
        #: ``[(kind pair, u)]``: each boundary but the ring start, with the kinds
        #: of the partitions before and after it (see :func:`_kind`).
        self.boundaries = [((_kind(names[i - 1]), _kind(names[i])), float(self.s0[i])) for i in range(1, len(names))]

    def start_inside_closure(self, te: np.ndarray) -> None:
        """Anchor a web-interrupted aft arc at its TE vertex, common to both skin sides."""
        i = self.index[CLOSURE_NAME]
        pts = self._oriented[i]
        k = int(np.argmin(np.linalg.norm(pts[:, :2] - te[:2], axis=1)))
        self.origin = float(self.s0[i] + run_t(pts)[k] * (self.s1[i] - self.s0[i]))
        self.boundaries = [
            (_boundary_kinds(self.runs[i - 1], run), _wrap(float(self.s0[i]) - self.origin))
            for i, run in enumerate(self.runs)
            if _wrap(float(self.s0[i]) - self.origin) > _U_TOL
        ]
        self._build(())

    def _build(self, cones: Sequence[tuple[float, float]]) -> None:
        """``points``, ``u`` and ``w`` round the ring, with junction ``cones`` ``(u, edge)`` (may be empty)."""
        pts_all: list[np.ndarray] = []
        u_all: list[np.ndarray] = []
        w_all: list[np.ndarray] = []
        w_off = 0.0
        for i, (p, n) in enumerate(zip(self._oriented, self._lengths)):
            cap = None
            if cones:
                def cap(s_local: np.ndarray, _s0: float = float(self.s0[i]) * self.length) -> np.ndarray:
                    return _cone_cap((_s0 + s_local - self.origin * self.length) % self.length, cones, self.length)
            tt, w = _edge_measure(p, self._h, self._chord, cap)
            if len(tt) != len(p):  # a run of zero length
                continue
            keep = slice(1, None) if pts_all else slice(None)
            pts_all.append(p[keep])
            u_all.append(self.s0[i] + tt[keep] * n / self.length)
            w_all.append(w[keep] + w_off)
            w_off += float(w[-1])
        self.points = np.vstack(pts_all)
        self.u = np.concatenate(u_all)
        self.w = np.concatenate(w_all)
        if self.origin:
            k = int(np.argmin(np.abs(self.u - self.origin)))
            self.points = np.concatenate([self.points[k:], self.points[1:k + 1]])
            self.u = np.r_[self.u[k:] - self.origin, self.u[1:k + 1] + (1.0 - self.origin)]
            self.w = np.r_[self.w[k:] - self.w[k], self.w[1:k + 1] + (self.w[-1] - self.w[k])]
            self.u[0], self.u[-1] = 0.0, 1.0

    def refine_at(self, cones: Sequence[tuple[float, float]]) -> None:
        """Rebuild the edge measure with the edge capped at ``edge`` at each ring ``u`` (junction refinement)."""
        if cones:
            self._build(tuple((float(u), float(e)) for u, e in cones))

    def u_of(self, host: str, t: float) -> float:
        """Ring ``u`` of the point at ``t`` (along the loop direction) on partition ``host``."""
        i = self.index[host]
        u = float(self.s0[i] + float(t) * (self.s1[i] - self.s0[i]))
        return _wrap(u - self.origin) if self.origin else u

    def run_at(self, u: float):
        """The loop partition holding ring parameter ``u``."""
        if self.origin:
            u = (u + self.origin) % 1.0
        i = int(np.searchsorted(self.s1, float(u), side="right"))
        return self.runs[min(i, len(self.runs) - 1)]


def _kind(name: str) -> str:
    """A partition's kind without its place: ``skin_suction_surface:bay_3`` and
    ``skin_suction_surface:trailing_edge`` are both ``skin_suction_surface``, and
    ``spar_cap_suction_surface_2`` is ``spar_cap_suction_surface``. Partition
    names renumber as webs and caps come and go; kinds do not."""
    return re.sub(r"_\d+$", "", name.split(":")[0])


def _boundary_kinds(left, right) -> tuple[str, str]:
    """Track a cap end through changes in the adjoining trailing-edge run."""
    pair = (_kind(left.name), _kind(right.name))
    if left.kind == "cap" and right.name == CLOSURE_NAME and left.skin_side:
        return pair[0], f"skin_{left.skin_side}"
    if right.kind == "cap" and left.name == CLOSURE_NAME and right.skin_side:
        return f"skin_{right.skin_side}", pair[1]
    return pair


def _hold_absent(real: list[dict], hints: list[dict] | None = None) -> list[dict]:
    """Every key at every station: where a key is absent it is held by :func:`_held_u`.

    ``hints[j]`` gives the held ``u`` of a key at station ``j`` where the caller
    knows better than its neighbours (a band edge on its host's end, BG-094).

    Held lines are carried one station at a time, outwards from where they are
    real: each takes its fraction of the gap between its neighbours at the
    station next to it, where every line (real or already held) is known. So a
    held line keeps its place among lines that are born after it ends, not
    only among lines that existed with it.
    """
    n = len(real)
    lines = [dict(at) for at in real]
    for order in (range(1, n), range(n - 2, -1, -1)):
        for j in order:
            ref = lines[j - 1] if order.step == 1 else lines[j + 1]
            missing = sorted((u, repr(k), k) for k, u in ref.items() if k not in lines[j])
            for _u, _r, key in missing:
                hint = hints[j].get(key) if hints is not None else None
                lines[j][key] = float(hint) if hint is not None else _held_u(ref, lines[j], key)
    return lines


def _foot_rows(foot_lines, foot_real):
    """Ordered boundaries shared by adjacent skin patches, including held web feet."""
    held = [frozenset(at.keys() - real.keys()) for at, real in zip(foot_lines, foot_real)]
    edges = _stable_ring_breaks(foot_lines, held)
    keys = [key for key, _ in edges[0]]
    if any([key for key, _ in row] != keys for row in edges[1:]):
        raise PartitionMeshError("web feet change their cyclic order on the skin")
    return edges


def _web_bay_lines(loops, foot_lines, foot_real):
    """Partition boundaries identified by their two bounding web feet and local arc fraction."""
    edges = _foot_rows(foot_lines, foot_real)
    bays = [key for key, _ in edges[0]]
    bounds = []
    last: dict = {}
    for lp, row, feet in zip(loops, edges, foot_real):
        positions = [u for _, u in row]
        found: dict = {}
        for pair, u in lp.boundaries:
            if any(min(abs(u - f), 1.0 - abs(u - f)) <= _U_TOL for f in feet.values()):
                continue
            k = int(np.clip(np.searchsorted(positions, u, side="right") - 1, 0, len(bays) - 2))
            t = (u - positions[k]) / (positions[k + 1] - positions[k])
            left = bays[k] if k else None
            found.setdefault((pair, left), []).append((t, u))
        at = {}
        for family, values in found.items():
            tracks = last.setdefault(family, {})
            matches = sorted((abs(t - prev), i, key) for i, (t, _) in enumerate(values)
                             for key, prev in tracks.items())
            assigned, used = {}, set()
            for _, i, key in matches:
                if i not in assigned and key not in used:
                    assigned[i] = key
                    used.add(key)
            for i, (t, u) in enumerate(values):
                key = assigned.get(i, ("partition_boundary", family, len(tracks)))
                at[key], tracks[key] = u, t
        bounds.append(at)
    return edges, bounds


def _skin_patch_breaks(edges, real, hints):
    """Lay out each web bay in its own [0, 1] coordinate. Return joined station rows.

    A held interior constraint follows the width of this patch. Its neighbours
    can neither come from another bay nor displace the shared web-foot endpoint.
    """
    rows = [dict(row[1:-1]) for row in edges]
    locations = {}
    patches: list[list] = [[] for _ in range(len(edges[0]) - 1)]
    for row, at in zip(edges, real):
        positions = [u for _, u in row]
        for key, u in at.items():
            if key[0] == "junction":
                continue
            k = int(np.clip(np.searchsorted(positions, u, side="right") - 1, 0, len(patches) - 1))
            if key not in locations:
                locations[key] = k
                patches[k].append(key)
            elif locations[key] != k:
                raise PartitionMeshError(f"skin line {key!r} crosses a web foot")
    for k, keys in enumerate(patches):
        if not keys:
            continue
        local, local_hints = [], []
        for j, row in enumerate(edges):
            lo, hi = row[k][1], row[k + 1][1]
            width = hi - lo
            local.append({key: (real[j][key] - lo) / width for key in keys if key in real[j]})
            local_hints.append({key: float(np.clip((hints[j][key] - lo) / width, 0, 1))
                                for key in keys if key in hints[j] and width > 0})
        for j, at in enumerate(_hold_absent(local, local_hints)):
            lo, hi = edges[j][k][1], edges[j][k + 1][1]
            rows[j].update({key: real[j].get(key, lo + t * (hi - lo)) for key, t in at.items()})
    return rows


def _station_loop(graph, flip: frozenset, loop_names: Sequence[str], h: float, chord: float) -> _StationLoop:
    return _StationLoop(graph, flip, loop_names, h, chord)


def _start_at_te(graph, flip: frozenset, loop_names: Sequence[str], te: np.ndarray) -> tuple:
    """``loop_names`` turned to start at the partition whose start is nearest ``te``.

    A trailing-edge closure (decision 0030) is always first: the trailing-edge
    point is near the middle of its arc, as far from one end as the other, so
    nearest-start would pick either end from one station to the next.
    """
    if CLOSURE_NAME in loop_names:
        i0 = list(loop_names).index(CLOSURE_NAME)
        return tuple(list(loop_names)[i0:] + list(loop_names)[:i0])
    if getattr(graph, "_aft_face_vertex", None) is not None:
        te = np.asarray(graph._aft_face_vertex)
    by_name = {r.name: r for r in graph.loop}
    starts = []
    for n in loop_names:
        p = np.asarray(by_name[n].points, float)
        starts.append(p[-1] if n in flip else p[0])
    i0 = int(np.argmin([np.linalg.norm(q[:2] - te[:2]) for q in starts]))
    names = list(loop_names)
    return tuple(names[i0:] + names[:i0])


def _wrap(u: float) -> float:
    """``u`` in ``[0, 1)``, with the ring end taken as the ring start."""
    u = float(u) % 1.0
    return 0.0 if u >= 1.0 - _U_TOL else u


def _held_u(ref: dict, here: dict, key) -> float:
    """``u`` here of a line known only at ``ref``: same fraction between its neighbours there."""
    u = ref[key]
    shared = {k: v for k, v in ref.items() if k != key and k in here}
    below = [(v, k) for k, v in shared.items() if v <= u]
    above = [(v, k) for k, v in shared.items() if v > u]
    lo_u, lo_k = max(below) if below else (0.0, None)
    hi_u, hi_k = min(above) if above else (1.0, None)
    frac = (u - lo_u) / (hi_u - lo_u) if hi_u > lo_u else 0.0
    lo_here = here[lo_k] if lo_k is not None else 0.0
    hi_here = here[hi_k] if hi_k is not None else 1.0
    if hi_here < lo_here:  # the upper neighbour is the ring start, reached going round
        hi_here += 1.0
    v = lo_here + frac * (hi_here - lo_here)
    # Not :func:`_wrap`: a held line just short of the ring end would snap onto
    # the ring start, at the other end of the ring from its neighbours.
    return v if v < 1.0 else v - 1.0


def _ring_breaks(at: dict, held: frozenset = frozenset(), order: dict | None = None) -> list:
    """``[(key, u)]`` round the ring from ``("end", 0)`` to ``("end", 1)``.

    A real line within :data:`_U_TOL` of the ring start sits on it (a held
    line keeps its place between its neighbours). Lines at the same ``u`` keep
    their places in ``order`` (a neighbouring station's ring, so two lines
    that run onto each other keep the order they had apart, BG-097), else
    sort by key.
    """
    items = []
    for key, u in at.items():
        u = float(u)
        if key not in held and (u <= _U_TOL or u >= 1.0 - _U_TOL):
            u = 0.0
        items.append((key, u))
    rank = order or {}
    items.sort(key=lambda kv: (kv[1], rank.get(kv[0], len(rank)), repr(kv[0])))
    return [(("end", 0), 0.0)] + items + [(("end", 1), 1.0)]


def _stable_ring_breaks(lines: list[dict], held: list[frozenset]) -> list:
    """:func:`_ring_breaks` at every station, ties ordered as at the nearest station where they part.

    A forward pass carries each station's order to the next; a backward pass
    then carries it inwards, so lines that meet at the root and part further
    out take the order they part in.
    """
    n = len(lines)
    rings = [_ring_breaks(lines[0], held[0])]
    for j in range(1, n):
        rings.append(_ring_breaks(lines[j], held[j], {k: i for i, (k, _) in enumerate(rings[j - 1])}))
    for j in range(n - 2, -1, -1):
        rings[j] = _ring_breaks(lines[j], held[j], {k: i for i, (k, _) in enumerate(rings[j + 1])})
    return rings


def _continue_held_breaks(previous, row, movable):
    """Carry absent lines through a feature change between the same remaining boundaries.

    A real boundary or seed guide still fixes its arc position. A change in
    the order of those constraints needs a different patch layout.
    """
    keys = [key for key, _ in previous]
    at = dict(row)
    if at.keys() != set(keys):
        return None
    fixed = [k for k, key in enumerate(keys) if key not in movable]
    if any(at[keys[a]] > at[keys[b]] for a, b in zip(fixed, fixed[1:])):
        return None
    updated = [at[key] for key in keys]
    for a, b in zip(fixed, fixed[1:]):
        if b == a + 1:
            continue
        old_lo, old_hi = previous[a][1], previous[b][1]
        lo, hi = updated[a], updated[b]
        if old_hi - old_lo > _U_TOL:
            fraction = (np.asarray([u for _, u in previous[a + 1:b]]) - old_lo) / (old_hi - old_lo)
        else:
            fraction = np.linspace(0.0, 1.0, b - a + 1)[1:-1]
        updated[a + 1:b] = (lo + (hi - lo) * fraction).tolist()
    return list(zip(keys, updated))


#: How fast the local edge may grow along a run, per metre of arc (graded sizing).
_GRADING = GRADING


def _cone_cap(s: np.ndarray, cones: Sequence[tuple[float, float]], length: float) -> np.ndarray:
    """Edge cap at ring arc length ``s`` (metres): each cone ``(u, edge)`` grows at :data:`_GRADING` from its ``u``."""
    s = np.asarray(s, float)
    out = np.full(s.shape, np.inf)
    for u, edge in cones:
        d = np.abs(s - float(u) * length)
        d = np.minimum(d, length - d)  # round the closed ring either way
        out = np.minimum(out, float(edge) + _GRADING * d)
    return out


def _end_cap(s: np.ndarray, ends: Sequence[tuple[float, float]]) -> np.ndarray:
    """Edge cap at arc length ``s`` along an open run: each ``(s_end, edge)`` grows at :data:`_GRADING`."""
    s = np.asarray(s, float)
    out = np.full(s.shape, np.inf)
    for s_end, edge in ends:
        out = np.minimum(out, float(edge) + _GRADING * np.abs(s - float(s_end)))
    return out


def _edge_measure(pts: np.ndarray, h: float, chord: float | None, cap=None) -> tuple[np.ndarray, np.ndarray]:
    """``(t, W)`` at the run's points: ``W(t)`` is how many edges fit from the start to ``t``.

    The local edge is ``h``, or on the skin (``chord`` given) the sagitta edge
    ``sqrt(8 EPS_OVER_C c / kappa)`` where that is shorter, the same rule as the
    ruled-strip mesher's region counts. It is graded so it grows by at most
    :data:`_GRADING` per metre of arc, which spreads the leading-edge refinement
    smoothly into the flatter skin. ``cap``, if given, maps arc length from
    the run start (metres) to a further edge cap (junction refinement), already
    graded. Equal steps in ``W`` give the node spacing.
    """
    pts = np.asarray(pts, float)
    tt = run_t(pts)
    seg = np.linalg.norm(np.diff(pts[:, :2], axis=0), axis=1)
    length = float(seg.sum())
    if length <= 0.0 or len(pts) < 2:
        return np.array([0.0, 1.0]), np.array([0.0, 0.0])
    edge = graded_edge(pts, h, chord)
    if cap is not None:
        s_at = np.concatenate([[0.0], np.cumsum(seg)])
        edge = np.minimum(edge, np.asarray(cap(s_at), float))
    density = 1.0 / edge  # edges per metre
    w = np.concatenate([[0.0], np.cumsum(0.5 * (density[1:] + density[:-1]) * seg)])
    return tt, w


def _ts_between(tt: np.ndarray, w: np.ndarray, t0: float, t1: float, n: int) -> np.ndarray:
    """``n + 1`` run parameters from ``t0`` to ``t1`` at equal steps of the edge measure."""
    w0, w1 = float(np.interp(t0, tt, w)), float(np.interp(t1, tt, w))
    if not w1 > w0:
        return np.linspace(t0, t1, n + 1)
    ts = np.interp(np.linspace(w0, w1, n + 1), w, tt)
    ts[0], ts[-1] = t0, t1
    return ts


#: A span bay may be this many times the station's mean skin edge (as the ruled mesher).
_SPAN_OVER_EDGE = 1.25


def _mean_loop_edge(graph, h: float, chord: float) -> float:
    """Mean graded edge round the skin loop at one station: loop length over its edge measure."""
    length = 0.0
    edges = 0.0
    for run in graph.loop:
        pts = np.asarray(run.points, float)
        if len(pts) < 2:
            continue
        _, w = _edge_measure(pts, h, chord)
        length += float(np.sum(np.linalg.norm(np.diff(pts[:, :2], axis=0), axis=1)))
        edges += float(w[-1])
    return length / edges if edges > 0.0 else float(h)


def _grade_span(geo, z_list: list[float], graphs: list, h: float) -> tuple[list[float], list]:
    """Split span bays longer than :data:`_SPAN_OVER_EDGE` times the skin edge at either end.

    Curvature sizing shortens the skin edges near the nose; without this the
    quads there would be long in span and short across it. One pass, evenly,
    and never into steps under ``h / 2``.
    """
    mean = [_mean_loop_edge(g, h, float(geo.interpolate(z)[0])) for z, g in zip(z_list, graphs)]
    splits: list[list[float]] = []
    for i in range(len(z_list) - 1):
        za, zb = z_list[i], z_list[i + 1]
        limit = _SPAN_OVER_EDGE * min(mean[i], mean[i + 1])
        n = int(math.ceil((zb - za) / limit - 1e-9)) if limit > 0.0 else 1
        # As the ruled mesher: a step stays at least h / 2. A skin edge already
        # shorter than that is the geometry (a tight nose), and the span step
        # does not chase it.
        while n > 1 and (zb - za) / n < 0.5 * h * (1.0 - 1e-9):
            n -= 1
        splits.append([za + (zb - za) * k / n for k in range(1, max(n, 1))])
    # The new stations are known before any is cut, so a pool can build them together.
    prefetch_shell_graphs(geo, [z for zs_in in splits for z in zs_in])
    out_z, out_g = [z_list[0]], [graphs[0]]
    for i, zs_in in enumerate(splits):
        for z in zs_in:
            out_z.append(z)
            out_g.append(shell_graph_at(geo, z))
        out_z.append(z_list[i + 1])
        out_g.append(graphs[i + 1])
    return out_z, out_g


#: Smallest sine of the joint angle that junction sizing uses (about 14.5 degrees),
#: so a nearly tangent web does not drive the edge towards zero.
_JUNCTION_SIN_FLOOR = 0.25


def junction_edge(h: float, ratio: float, phi_deg: float | None) -> float:
    """Target edge at a web foot for junction refinement.

    ``ratio * h * max(|sin phi|, 0.25)``: ``ratio * h`` at a right-angle joint,
    shorter as the web leans onto the skin. In the acute corner between web
    and skin, a point ``s`` from the foot along one surface is ``s sin(phi)``
    from the other, so an edge of ``ratio * h * sin(phi)`` keeps the first
    element no longer than the gap across the corner at ``ratio * h``. ``phi``
    and ``180 - phi`` give the same edge. With ``phi_deg`` unknown, the
    right-angle edge.
    """
    sin = 1.0 if phi_deg is None or not np.isfinite(phi_deg) else abs(math.sin(math.radians(float(phi_deg))))
    return float(ratio) * float(h) * max(sin, _JUNCTION_SIN_FLOOR)


def _foot_phi(skeletons: Sequence[Any], key, n_st: int) -> list:
    """In-plane joint angle of foot ``key`` at each station, the nearest station's where it is not given."""
    phi: list = [None] * n_st
    for j, sk in enumerate(skeletons):
        node = sk.by_key().get(key)
        if node is not None and node.phi_deg is not None:
            phi[j] = float(node.phi_deg)
    known = [j for j in range(n_st) if phi[j] is not None]
    if not known:
        return phi
    return [phi[j] if phi[j] is not None else phi[min(known, key=lambda k: abs(k - j))] for j in range(n_st)]


#: Fewest edges round the skin loop, whatever ``h`` is, so the rib and tip faces
#: have a ring to fill.
_MIN_LOOP_EDGES = 8


def partition_mesh(geo, *, h: float, zs: Sequence[float] | None = None,
                   sub_partitions: Sequence[Any] = (), polygon_size: float | None = None,
                   junction_refine: float | None = None, section_curve: str = "polyline",
                   section_rtol: float = 1e-3, section_sampling: str = "raise",
                   workers: int | None = None) -> ShellMesh:
    """A structured (t, z) quad mesh of the blade's skin and webs, with rib and tip triangles.

    Parameters
    ----------
    geo:
        The blade (anything with ``section_at(z).shell_graph()`` and stations).
    h:
        Target element edge in metres, across each partition. Each segment
        between mesh lines gets the largest count it needs at any station, so
        the edge is at most ``h`` everywhere.
    zs:
        Span stations; default :func:`mesh_stations` with ``h``, with a station
        added mid-bay wherever the leading or trailing edge bows past the
        chord-height budget (R9.15), as the ruled-strip mesher does.
    sub_partitions:
        :class:`~implicit_geometry_kernel.structure.SubPartition` bands whose
        edges get mesh lines (decision 0016): each ``t`` edge (a number, or a
        span law of ``z``) is a line round the loop or across the web, and
        each end of a span window inside the blade is a mesh station, so a
        band's thickness and eccentricity step on element edges only. On the
        loop a band edge outside its span window is held between its
        neighbours like any absent line (decision 0018); on a web it keeps
        its value at the window end. Layer extents
        (:class:`~implicit_geometry_kernel.structure.LayerExtent`, decision
        0028) are accepted too and may overlap; apply their stacks with
        :func:`~implicit_geometry_kernel.mesh.shell.fields.apply_layer_extents`.
        A ``t`` end given as an :class:`~implicit_geometry_kernel.structure.Inset`
        in metres is resolved through the host's width at these stations
        (decision 0031), and an extent with ``mesh_lines="span"`` adds its
        stations but no ``t`` lines.
    polygon_size:
        Triangle spacing on ribs and the tip closure (default ``h``).
    junction_refine:
        Junction refinement: the edge at each web foot, as a fraction of
        ``h`` at a right-angle joint (``0 < junction_refine <= 1``). The edge
        there is :func:`junction_edge` of the foot's in-plane joint angle
        ``phi`` at that station (shorter as the web leans onto the skin), on
        the skin either side of the foot and on the web from its foot, graded
        back to ``h`` at :data:`_GRADING` per metre. ``None`` (the default)
        leaves the mesh as before. Every node row is still a station cut, so
        the feet stay on both mid-lines.
    section_curve:
        ``"polyline"`` (the default) puts station nodes on the section's
        polyline mid-lines, as before. ``"spline"`` puts them on smooth
        curves (decision 0017, R9.18): the skin loop at each station is one
        closed C2 spline through its own vertices, split only at corners
        (:class:`~implicit_geometry_kernel.sdf.shapes.smooth_curve.SmoothCurve`),
        each web and stringer a spline through its own, and each web foot is
        moved to where the two curves meet by Newton's method on their two
        signed-distance fields. Nodes stay in the same order and count; they
        move by at most the polyline's sagitta.
    section_rtol, section_sampling:
        Leave-one-out check of each station's loop spline with
        ``section_curve="spline"``: a knot the spline through its neighbours
        misses by more than ``section_rtol`` of the section's extent raises
        :class:`~implicit_geometry_kernel.mesh.shell.smooth_section.UnderSampledSection`,
        or warns with ``section_sampling="flag"``.
    workers:
        Processes that build the station cuts (plan P1e): ``None`` or ``1``
        (the default) builds them here, ``-1`` uses every core. The cuts are
        independent, so the mesh is identical for any count; workers start
        with ``spawn``, so a script needs an ``if __name__ == "__main__":``
        guard. A blade that does not pickle is cut here, with a warning.

    Rib stations are added to ``zs``. Each rib face and the tip closure is
    split into cells by the webs; each cell is a triangle fill whose boundary
    nodes are the skin and web nodes of that station, so only interior nodes
    are new.

    Raises
    ------
    PartitionMeshError
        If the loop is open or branched, or its mesh lines cannot be joined
        across a topology change.
    """
    with ParallelCuts(geo, workers):
        return _partition_mesh(geo, h=h, zs=zs, sub_partitions=sub_partitions, polygon_size=polygon_size,
                               junction_refine=junction_refine, section_curve=section_curve,
                               section_rtol=section_rtol, section_sampling=section_sampling)


def _member_intervals(geo, zs, names, exact):
    """Connect the live section rows of each member with its one-sided ends."""
    from implicit_geometry_kernel.provenance import emit_event

    sources = dict(exact)
    live_bays: dict[str, set[int]] = {}
    exit_probes = {(round(event.z, 9), event.feature): event.bracket[0]
                   for event in _web_events(geo) if event.change == "termination" and event.bracket is not None}
    for name in names:
        js = np.array([j for j in range(len(zs)) if (j, name) in exact])
        live = live_bays.setdefault(name, set())
        for group in np.split(js, np.flatnonzero(np.diff(js) != 1) + 1):
            first, last = int(group[0]), int(group[-1])
            live.update(range(first, last))
            for j, direction in ((first - 1, 1), (last + 1, -1)):
                if not 0 <= j < len(zs):
                    continue
                bay = abs(zs[j + direction] - zs[j])
                exit_probe = exit_probes.get((round(zs[j], 9), name)) if direction < 0 else None
                probes = [] if exit_probe is None else [exit_probe]
                probes += [zs[j] + direction * bay * 10.0 ** -k for k in range(7, 2, -1)]
                for z in probes:
                    try:
                        graph = shell_graph_at(geo, z)
                    except Exception as exc:  # noqa: BLE001 - a cut near the end may fail (BG-062)
                        emit_event("fallback", "mesh.shell.partition_mesh",
                                   "a cut near the junction failed; trying farther inside", error=str(exc))
                        continue
                    run = next((r for r in (*graph.webs, *graph.branches) if r.name == name), None)
                    if run is not None:
                        sources[j, name] = (run, None)
                        live.add(min(j, j + direction))
                        break
        # An isolated member, such as a bond present on the tip cut alone,
        # has no strip and must not supply skin or transverse constraints.
        for j in range(len(zs)):
            if j not in live and j - 1 not in live:
                sources.pop((j, name), None)
    return live_bays, sources


def _closure_handoffs(geo, mesh, graphs):
    """Bracket a finite closure ending in a bond within a poor transition bay."""
    triangles = [i for i, element in enumerate(mesh.elements)
                 if len(element) == 3 and mesh.partition[i] == CLOSURE_NAME]
    quality = linear_jacobian_quality(mesh.nodes, [mesh.elements[i] for i in triangles])
    bays = sorted({mesh.bay[i] for i, q in zip(triangles, quality["scaled_jacobian"])
                   if q < ACCEPTABLE["tri"]["scaled_jacobian"]})
    tol = max(1e-9, 1e-8 * (mesh.stations[-1] - mesh.stations[0]))
    events = {}

    def has_face(z):
        cut = _event_cut(geo, z)
        return None if cut is None else cut.shell_graph(include_solids=False)._aft_face_vertex is not None

    for j in bays:
        before, after = graphs[j:j + 2]
        if (before._aft_face_vertex is None or after._aft_face_vertex is not None
                or not any(run.name == BOND_NAME for run in after.branches)):
            continue
        a, b = mesh.stations[j:j + 2]
        bracket = _bracket_change(a, b, True, has_face, tol, "physical closure to bond")
        if bracket is not None and a + tol < bracket[1] < b - tol:
            events[a, b] = bracket[1]
    return events


def _closure_grading_rows(mesh, physical_face, h):
    """Group nearby finite-face bays for independent fixed-perimeter trials."""
    triangles = []
    for i, cell in enumerate(mesh.elements):
        j = mesh.bay[i]
        if mesh.partition[i] != CLOSURE_NAME or len(cell) != 3:
            continue
        if physical_face[j] and physical_face[j + 1] and mesh.z1[i] - mesh.z0[i] >= h / 4:
            triangles.append(i)
    if not triangles:
        return ()
    transition_bays = {mesh.bay[i] for i in triangles}
    quads = [i for i, cell in enumerate(mesh.elements)
             if mesh.bay[i] in transition_bays and mesh.surface[i] == "skin" and len(cell) == 4]
    indices = triangles + quads
    quality = element_quality(mesh.nodes, [mesh.elements[i] for i in indices], mesh.thickness[indices])
    tri_quality, quad_quality = quality[:len(triangles)], quality[len(triangles):]
    acute = {mesh.bay[i] for i, q in zip(triangles, tri_quality) if q["scaled_jacobian"] < 0.25}
    squeezed = {mesh.bay[i] for i, q in zip(quads, quad_quality) if q["aspect"] > 25}
    # Give the neighboring closure transitions a grading cut along with the
    # squeezed skin strip so both can share the available column counts.
    shared = squeezed | {
        j for j in acute
        if any(mesh.stations[j] - mesh.stations[k + 1] <= h
               and mesh.stations[k] - mesh.stations[j + 1] <= h for k in squeezed)
    }
    plans = []
    # A count conflict on an isolated closure strip should leave the
    # neighbouring cap and web transitions eligible for repair.
    for bays, max_gap in ((shared, h), (acute - shared, 0.)):
        rows = {}
        previous = None
        for j in sorted(bays):
            a, b = mesh.stations[j:j + 2]
            if previous is not None and a - previous > max_gap:
                plans.append(rows)
                rows = {}
            rows[a, b] = (a + b) / 2
            previous = b
        if rows:
            plans.append(rows)
    return tuple(plans)


def _partition_mesh(geo, *, h: float, zs: Sequence[float] | None, sub_partitions: Sequence[Any],
                    polygon_size: float | None, junction_refine: float | None, section_curve: str,
                    section_rtol: float, section_sampling: str, refine_prescribed: bool = True,
                    capture_rows: dict | None = None, closure_trial: _ClosureTrial | None = None,
                    grade_closure: bool = False) -> ShellMesh:
    """:func:`partition_mesh` itself, with any worker pool already running."""
    if not float(h) > 0.0:
        raise ValueError("element size h must be positive")
    if junction_refine is not None and not 0.0 < float(junction_refine) <= 1.0:
        raise ValueError(f"junction_refine must be in (0, 1], got {junction_refine!r}")
    if section_curve not in SECTION_CURVES:
        raise ValueError(f"section_curve must be one of {SECTION_CURVES}, got {section_curve!r}")
    if section_sampling not in ("raise", "flag"):
        raise ValueError(f'section_sampling must be "raise" or "flag", got {section_sampling!r}')
    smooth = section_curve == "spline"
    # Use station alignment tolerance to snap requested rows to topology events
    # This prevents narrow slivers between requested stations and topology anchors
    station_align_tol = 0.0005 if zs is None else 0.0  # 0.5mm tolerance for automatic stations
    z_list = [float(z) for z in (zs if zs is not None else mesh_stations(geo, h=float(h), station_align_tol=station_align_tol))]
    if len(z_list) < 2:
        raise ValueError("the partition mesher needs at least two stations")
    if zs is None:
        # Span sagitta (R9.15), as the ruled mesher: split a bay whose leading or
        # trailing edge bows past the chord-height budget, so a smooth (PCHIP)
        # planform or aerofoil is sampled finely enough along the span.
        z_list = [float(z) for z in _freeze_sagitta(geo, z_list, float(h), None)[0]]
    else:
        lo, hi = min(z_list), max(z_list)
        z_list.extend(z for z in _anchor_stations(geo, defining=False) if lo < z < hi)
    for m in getattr(geo, "transverse", ()) or ():
        if min(z_list) - 1e-9 <= float(m.z) <= max(z_list) + 1e-9:
            z_list.append(float(m.z))
    # A band's span window ends are mesh stations, so its step is a row of edges.
    lo, hi = min(z_list), max(z_list)
    z_list.extend(event.z for event in _band_events(sub_partitions) if lo + 1e-9 < event.z < hi - 1e-9)
    z_list = sorted({round(z, 9): z for z in z_list}.values())
    if len(z_list) < 2:
        raise ValueError("the partition mesher needs at least two stations")
    prefetch_shell_graphs(geo, z_list)
    graphs = [shell_graph_at(geo, z) for z in z_list]
    if zs is None:
        z_list, graphs = _grade_span(geo, z_list, graphs, float(h))
    # Metric band edges (decision 0031) become t laws through these stations.
    input_bands = sub_partitions
    sub_partitions = resolve_insets(sub_partitions, geo, z_list, graphs=graphs)
    # Bands whose t edges are mesh lines; a layer extent with mesh_lines="span"
    # keeps its stations but no lines (its elements carry a covered share).
    line_bands = [s for s in sub_partitions if getattr(s, "mesh_lines", "all") == "all"]
    chains = [_graph_signature(g)[0] for g in graphs]
    n_st = len(z_list)
    flips = [_flipped(g) for g in graphs]
    skeletons = [g.skeleton() for g in graphs]
    chords = [float(geo.interpolate(z)[0]) for z in z_list]

    # The skin loop at each station as one closed ring, walked along the loop
    # direction from the start of the first partition. ``u`` is the ring's
    # normalised arc length; each partition holds a ``u`` interval. The edge
    # measure is each partition's own graded measure, laid end to end.
    # The ring starts at the partition boundary nearest the trailing edge, so
    # its start does not move with a cap edge.
    _le, te_pts, _chord = _le_te_points(geo, z_list)
    # Skin partitions may appear or vanish along the span (decision 0018): each
    # station has its own chain, and their boundaries are held lines where absent.
    names_at = [_start_at_te(g, flips[j], chains[j], np.asarray(te_pts[j], float)) for j, g in enumerate(graphs)]
    loop_names = sorted({n for c in chains for n in c})
    loops = [_station_loop(g, flips[j], names_at[j], float(h), chords[j]) for j, g in enumerate(graphs)]

    # An aft web/cap can interrupt the named closure while the geometric
    # aft face is still wide. Its side-to-side seam then lies inside the
    # physical aft arc. Use that seam throughout such a loft (BG-127).
    interrupted = any(g._aft_face_clipped or (g._aft_face_vertex is not None and CLOSURE_NAME not in lp.index)
                      for g, lp in zip(graphs, loops))
    if interrupted:
        for lp, graph in zip(loops, graphs):
            if CLOSURE_NAME in lp.index:
                lp.start_inside_closure(np.asarray(graph._aft_face_vertex))

    # Each live interval is connected independently. At an event row where
    # the member is absent, take its section from the live side and project
    # the feet onto the event cut.
    # Stringers (graph branches) are meshed as webs with one foot: a strip from
    # their foot line to a free edge, surface ``"stringer"``.
    web_names = sorted({w.name for g in graphs for w in (*g.webs, *g.branches)})
    kind_of = {b.name: BOND_NAME if b.name == BOND_NAME else "stringer" for g in graphs for b in g.branches}
    web_src: dict = {}  # (station, web) -> (run, skeleton, or None for a run from just inside the span)
    for j, g in enumerate(graphs):
        for w in (*g.webs, *g.branches):
            web_src[(j, w.name)] = (w, skeletons[j])
    live_bays, web_src = _member_intervals(geo, z_list, web_names, web_src)
    web_names = [name for name in web_names if live_bays[name]]
    webs_at = [[w for w in web_names if (j, w) in web_src] for j in range(n_st)]
    hosts = {s.host for s in sub_partitions}
    unknown = hosts - set(loop_names) - set(web_names)
    if unknown:
        raise ValueError(f"sub-partition hosts not in the shell graph: {sorted(unknown)}")

    # Mesh lines round the loop, as ``{key: u}`` per station. Every web foot is
    # a line at every station: where the web is, at its foot (an end station's
    # foot is the web end projected on the ring); where it is not, held at the
    # ``u`` of the nearest station that has it. So the loop's lines never change
    # in number, and a web that starts or stops is an all-quad patch on them.
    # A partition boundary is a line of its own unless a web foot is on it: a
    # cap edge that moves from one web foot to another at a web end moves
    # between two lines, never adds one.
    feet: dict = {}  # (station, web, end) -> u
    for (j, name), (run, sk) in web_src.items():
        lp = loops[j]
        for end in (0, 1):
            if sk is not None:
                ft = _web_feet(sk, name, names_at[j], flips[j]).get(end)
                if ft is not None:
                    feet[(j, name, end)] = lp.u_of(ft[0], ft[1])
            else:
                xy = np.asarray(run.points, float)[0 if end == 0 else -1]
                feet[(j, name, end)] = _closest_t(lp.points, xy)[0]
    # Lines that are really there at each station: web feet, partition
    # boundaries no foot sits on, and sub-partition band edges.
    # On a foot a step rides the foot's line; a boundary's own line is held
    # apart there like any absent feature.
    feet = {k: _wrap(u) for k, u in feet.items()}
    # Web feet first, held among themselves where a web is absent; every other
    # line is then placed relative to them.
    foot_real: list[dict] = [{} for _ in loops]
    for (j, w, end), u in feet.items():
        foot_real[j][("junction", w, end)] = u
    foot_lines = _hold_absent(foot_real)
    guides = _inboard_foot_guides(geo, z_list, loops, web_names, foot_real, foot_lines, web_src, smooth) if interrupted else [
        {} for _ in loops
    ]
    for lines_at, guides_at in zip(foot_lines, guides):
        lines_at.update(guides_at)
    # Junction refinement: cap the edge at every real foot, sized by its joint
    # angle, on the skin either side of it. Held feet are not refined.
    foot_edge: dict = {}  # (station, web, end) -> edge at the foot
    if junction_refine is not None:
        phis = {key: _foot_phi(skeletons, key, n_st) for at in foot_real for key in at}
        for j, lp in enumerate(loops):
            cones = []
            for key, u in foot_real[j].items():
                edge = junction_edge(float(h), float(junction_refine), phis[key][j])
                foot_edge[(j, key[1], key[2])] = edge
                cones.append((u, edge))
            lp.refine_at(cones)
    bay_edges, bounds = _web_bay_lines(loops, foot_lines, foot_real)
    real: list[dict] = []
    hints: list[dict] = []
    for j, lp in enumerate(loops):
        at: dict = dict(foot_real[j])
        hint: dict = dict(guides[j])
        at.update(bounds[j])
        zj = z_list[j]
        for s in line_bands:
            in_window = s.z_range is None or s.z_range[0] - 1e-9 <= zj <= s.z_range[1] + 1e-9
            if s.host in names_at[j] and in_window:
                for k, t in enumerate(_band_t(s, zj)):
                    if _T_TOL < t < 1.0 - _T_TOL:
                        at[("band", s.name, k)] = lp.u_of(s.host, _along(t, s.host in flips[j]))
                    else:
                        # On its host's end the edge is no line of its own; held,
                        # it waits just inside that end, where it will appear.
                        t_in = min(max(float(t), _HOLD_T), 1.0 - _HOLD_T)
                        hint[("band", s.name, k)] = lp.u_of(s.host, _along(t_in, s.host in flips[j]))
        real.append(at)
        hints.append(hint)
    real_before = [frozenset(at) for at in real]
    # Band edges a hair from a foot, a boundary or each other are one line.
    real, line_alias = _merge_close_lines(
        real, [_MERGE_CHORD * chords[j] / max(lp.length, 1e-300) for j, lp in enumerate(loops)]
    )
    # A line whose feature is absent at a station (a web that has ended, a
    # partition that has vanished) is held between the same two neighbouring
    # lines, at the same fraction of the gap, as at the nearest station with
    # the feature; so it moves with the loop and never crosses its neighbours.
    if any(root[0] == "junction" for root in line_alias.values()):
        merged_feet = [{key: u for key, u in at.items() if key[0] == "junction"} for at in real]
        merged_lines = _hold_absent(merged_feet)
        for foot_row, feet_at, guides_at in zip(merged_lines, merged_feet, guides):
            for key in guides_at.keys() & feet_at.keys():
                del guides_at[key]
            foot_row.update(guides_at)
        bay_edges = _foot_rows(merged_lines, merged_feet)
    lines = _skin_patch_breaks(bay_edges, real, hints)
    held = [frozenset(lines[j]) - frozenset(foot_real[j]) - frozenset(real[j]) for j in range(n_st)]
    ring_breaks = _stable_ring_breaks(lines, held)
    keys0 = [k for k, _ in ring_breaks[0]]
    for j in range(1, n_st):
        keys = [k for k, _ in ring_breaks[j]]
        if keys != keys0:
            if interrupted:
                movable = held[j] - hints[j].keys()
                continued = _continue_held_breaks(ring_breaks[j - 1], ring_breaks[j], movable)
                if continued is not None:
                    ring_breaks[j] = continued
                    continue
            prev = [k for k, _ in ring_breaks[j - 1]]
            moved = [(a, b) for a, b in zip(prev, keys) if a != b][:2]
            raise PartitionMeshError(
                f"the skin loop's mesh lines change order or number at z={z_list[j]:g}"
                + (f" (from z={z_list[j - 1]:g}: {moved[0][0]} and {moved[0][1]} swap)" if moved else "")
            )
    # Only strips on a physical closure can zip into its terminal vertex.
    # A cap interrupting a broad aft face leaves the neighbouring bays open.
    for ring_break, guides_at in zip(ring_breaks, guides):
        for k, (key, _) in enumerate(ring_break):
            if key in guides_at:
                ring_break[k] = (key, guides_at[key])
    face, closed = _closure_segments(loops, graphs, ring_breaks, held)
    seg_counts = _skin_counts(loops, ring_breaks, held, face, closed)
    _space_held_lines(loops, ring_breaks, held, hints, seg_counts, z_list)
    n_ring = len(keys0) - 1
    affected = _aft_bay_strips(keys0, foot_real, graphs, face) if interrupted else np.zeros(n_ring, dtype=bool)
    physical_face = [g._aft_face_vertex is not None for g in graphs]
    topology_events = _shell_events(geo) if zs is None else ()
    retired = _mesh_clipped_aft_bays(
        z_list, loops, ring_breaks, held, hints, face, seg_counts, affected, float(h),
        topology_events=topology_events,
        frozen_rows=closure_trial.columns if closure_trial else None,
        changeover_rows=closure_trial.changeovers if closure_trial else (),
        graded=closure_trial.graded if closure_trial else False,
    )
    extra = (_narrow_strip_rows(z_list, loops, ring_breaks, seg_counts, affected, face, retired, guides,
                                physical_face, float(h), topology_events=topology_events,
                                grade_guides=zs is None)
             if interrupted and (zs is None or refine_prescribed) else [])
    if zs is None and extra:
        return _partition_mesh(geo, h=h, zs=sorted(z_list + extra), sub_partitions=input_bands,
                               polygon_size=polygon_size, junction_refine=junction_refine,
                               section_curve=section_curve, section_rtol=section_rtol,
                               section_sampling=section_sampling, refine_prescribed=False, capture_rows=capture_rows,
                               grade_closure=True)

    # Mesh lines on each web: the same keys, in the same order, at every
    # station that has the web.
    breaks: dict = {}
    counts: dict = {}
    measure: dict = {}  # (station, web) -> (t, W), the graded edge measure
    for name in web_names:
        stations = [j for j in range(n_st) if (j, name) in web_src]
        per_station: dict = {}
        for j in stations:
            run, sk = web_src[(j, name)]
            if sk is not None:
                bp = _breakpoints(sk, run, line_bands, z=z_list[j])
            else:
                bp = {("band", s.name, k): t for s in line_bands if s.host == name
                      for k, t in enumerate(_band_t(s, z_list[j])) if _T_TOL < t < 1.0 - _T_TOL}
            per_station[j] = _segment_breaks(bp)
        wkeys = [k for k, _ in per_station[stations[0]]]
        for j in stations[1:]:
            if [k for k, _ in per_station[j]] != wkeys:
                raise PartitionMeshError(f"web {name!r}: its mesh lines change order or number at z={z_list[j]:g}")
        need = [1] * (len(wkeys) - 1)
        for j in stations:
            b = per_station[j]
            wpts = np.asarray(web_src[(j, name)][0].points, float)
            foot_ends = [(e, foot_edge[(j, name, e)]) for e in (0, 1) if (j, name, e) in foot_edge]
            cap = None
            if foot_ends:
                wlen = float(np.sum(np.linalg.norm(np.diff(wpts[:, :2], axis=0), axis=1)))

                def cap(s_local: np.ndarray, _ends=tuple((wlen * e, edge) for e, edge in foot_ends)) -> np.ndarray:
                    return _end_cap(s_local, _ends)
            tt, w = measure[(j, name)] = _edge_measure(wpts, float(h), None, cap)
            for k in range(len(need)):
                span = float(np.interp(b[k + 1][1], tt, w) - np.interp(b[k][1], tt, w))
                need[k] = max(need[k], int(math.ceil(span - 1e-9)))
        breaks[name] = per_station
        counts[name] = need

    nodes: list[np.ndarray] = []

    def new_node(p: np.ndarray) -> int:
        nodes.append(np.asarray(p, float))
        return len(nodes) - 1

    ids: dict = {}  # (station, "loop" or web) -> node ids; the loop ring is closed (last id is the first)
    ring_u: dict = {}  # station -> u of each ring node
    web_t: dict = {}  # (station, web) -> run fraction of each node of its row
    seg_start: dict = {}  # station -> index in the ring row of each segment's first node, and of the closing node
    skel: dict = {}  # key -> (kind, member, node per station, held per station)

    def mark(key, kind: str, member: str, j: int, nid: int, is_held: bool = False) -> None:
        line = skel.setdefault(key, (kind, member, [-1] * n_st, [False] * n_st))
        line[2][j] = int(nid)
        line[3][j] = bool(is_held)
    for j, lp in enumerate(loops):
        z = z_list[j]
        b = ring_breaks[j]
        loop_curve = None
        if smooth:
            loop_curve = ring_curve(lp.points)
            check_curve(loop_curve, rtol=float(section_rtol), sampling=section_sampling, where=f"z = {z:g}")
        line_ids: dict = {}
        row: list[int] = []
        us: list[float] = []
        seg_start[j] = []
        for k in range(n_ring):
            n = seg_counts[j][k]
            seg_start[j].append(len(row))
            if n == 0:
                line_ids[b[k][0]] = None  # filled below by the next line's node
                continue
            ts = _ts_between(lp.u, lp.w, b[k][1], b[k + 1][1], n)
            for m, u in enumerate(ts[:-1]):
                p = loop_curve.at_fraction(float(u)) if loop_curve is not None else run_point_at(lp.points, float(u))
                nid = new_node(np.array([p[0], p[1], z]))
                row.append(nid)
                us.append(float(u))
                if m == 0:
                    line_ids[b[k][0]] = nid
        # A line on a shut segment shares the next line's node.
        for k in range(n_ring - 1, -1, -1):
            if line_ids.get(b[k][0], 0) is None:
                nxt = b[k + 1][0]
                line_ids[b[k][0]] = line_ids[nxt] if nxt in line_ids else row[0]
        row.append(row[0])
        us.append(1.0)
        seg_start[j].append(len(row) - 1)
        ids[(j, "loop")] = row
        mark(("ring_start",), "ring_start", "", j, row[0])
        retired_keys = {keys0[k] for k in retired[j]}
        for key, nid in line_ids.items():
            if key[0] in ("end", "ring_start") or nid is None or key in retired_keys:
                continue
            member = str(key[1]) if key[0] in ("junction", "band") else ""
            mark(key, str(key[0]), member, j, nid, key in held[j])
        # A band edge merged into another line keeps its own record, on that line's node.
        for key, root in line_alias.items():
            root_nid = line_ids.get(root)
            if root_nid is not None:
                mark(key, str(key[0]), str(key[1]), j, root_nid, key not in real_before[j])
        ring_u[j] = np.asarray(us)
        for name in webs_at[j]:
            run = web_src[(j, name)][0]
            pts = np.asarray(run.points, float)
            wb = breaks[name][j]
            ends = {end: line_ids[("junction", name, end)] for end in (0, 1)
                    if line_ids.get(("junction", name, end)) is not None}
            web_curve = None
            if loop_curve is not None:
                # The foot is where the web's curve meets the loop's: Newton on
                # the two signed-distance fields, from the node on the loop.
                web_curve = member_curve(pts)
                for nid in ends.values():
                    foot = foot_on_both(loop_curve, web_curve, nodes[nid][:2])
                    nodes[nid] = np.array([foot[0], foot[1], z])
            wrow: list[int] = []
            wt: list[float] = []
            for k in range(len(wb) - 1):
                tt_w = measure[(j, name)]
                ts = _ts_between(tt_w[0], tt_w[1], wb[k][1], wb[k + 1][1], counts[name][k])
                for m, t in enumerate(ts[:-1] if k < len(wb) - 2 else ts):
                    wt.append(float(t))
                    first = k == 0 and m == 0
                    last_pt = k == len(wb) - 2 and m == len(ts) - 1
                    if first and 0 in ends:
                        wrow.append(ends[0])
                    elif last_pt and 1 in ends:
                        wrow.append(ends[1])
                    else:
                        p = web_curve.at_fraction(float(t)) if web_curve is not None else run_point_at(pts, float(t))
                        wrow.append(new_node(np.array([p[0], p[1], z])))
            ids[(j, name)] = wrow
            web_t[(j, name)] = np.asarray(wt)
            for end in (0, 1):
                if end not in ends:
                    mark(("free_edge", name, end), "free_edge", name, j, wrow[0] if end == 0 else wrow[-1])
            for k in range(1, len(wb) - 1):
                mark(("web_line", name, wb[k][0]), "web_line", name, j, wrow[sum(counts[name][:k])])

    perimeter = set()
    if closure_trial:
        for j, z in enumerate(z_list):
            if z not in closure_trial.points:
                continue
            old_rows = closure_trial.points[z]
            new_rows = {name: row for (k, name), row in ids.items() if k == j}
            if old_rows.keys() != new_rows.keys() or any(len(old_rows[n]) != len(new_rows[n]) for n in old_rows):
                raise PartitionMeshError("closure trial changes a perimeter row")
            for name, row in new_rows.items():
                for nid, point in zip(row, old_rows[name]):
                    nodes[nid] = point
                    perimeter.add(nid)
            ring_u[j] = closure_trial.loop_parameters[z].copy()

    elements: list[tuple[int, ...]] = []
    rows: list[tuple] = []
    xyz = np.asarray(nodes)
    closure_edges = [
        np.repeat([k in face[j] for k in range(n_ring)], seg_counts[j]) for j in range(n_st)
    ]
    for j in range(n_st - 1):
        # Skin: each quad takes the partition its middle lies in at the lower
        # station of the bay, so a cap that ends at a station ends on that row.
        live_webs = {name for name in web_names if j in live_bays[name] and name not in kind_of}
        for patch, suffix in _skin_patches(keys0, live_webs):
            a, b = ids[(j, "loop")], ids[(j + 1, "loop")]
            sa, sb = seg_start[j][patch], seg_start[j + 1][patch]
            if affected[patch.start:patch.stop - 1].any():
                free_a = [k in retired[j] for k in range(patch.start, patch.stop)]
                free_b = [k in retired[j + 1] for k in range(patch.start, patch.stop)]
                strip = _stitch_aft_patch(xyz, a, b, sa, sb, free_a, free_b, closure_edges[j], closure_edges[j + 1])
            else:
                strip = _skin_bay(a, b, sa, sb, ring_u[j], ring_u[j + 1])
            for elem, own, (i0, i1) in strip:
                # One owning station per element (BG-067): thickness, eccentricity,
                # layers and layer thicknesses all come from the root run, or, for a
                # triangle of a changeover bay, from the station that has the closure.
                jo = j + own
                r0 = loops[jo].run_at(0.5 * (ring_u[jo][i0] + ring_u[jo][i1]))
                elements.append(elem)
                region = r0.name + suffix if r0.skin_side else r0.name
                rows.append((region, "skin", float(r0.thickness), float(r0.eccentricity_m), tuple(r0.layers),
                             tuple(r0.layer_thicknesses_m), j, z_list[j], z_list[j + 1], r0.name, "partition",
                             z_list[jo], r0.skin_side or ""))
        for name in web_names:
            if j not in live_bays[name]:
                continue
            a, b = ids[(j, name)], ids[(j + 1, name)]
            r0 = web_src[(j, name)][0]
            th, ecc = float(r0.thickness), float(r0.eccentricity_m)
            th_at = None
            if len(r0.node_thickness_m) == len(r0.points) >= 2:
                # A run with a thickness per node (the trailing-edge bond,
                # decision 0030): each element takes the mean at its two nodes
                # on the owning station.
                th_at = np.interp(web_t[(j, name)], run_t(np.asarray(r0.points, float)[:, :2]),
                                  np.asarray(r0.node_thickness_m, float))
            for i in range(len(a) - 1):
                th_i = th if th_at is None else float(0.5 * (th_at[i] + th_at[i + 1]))
                elements.append((a[i], a[i + 1], b[i + 1], b[i]))
                rows.append((name, kind_of.get(name, "web"), th_i, ecc, tuple(r0.layers), tuple(r0.layer_thicknesses_m),
                             j, z_list[j], z_list[j + 1], name, "partition", z_list[j], ""))

    if affected.any():
        before_relaxation = np.asarray(nodes)
        locked = {
            nid for key, (_, _, line, absent) in skel.items()
            for j, nid in enumerate(line)
            if nid >= 0 and (not absent[j] or key in hints[j])
        }
        locked.update(perimeter)
        handoff_rows = ({j for j, z in enumerate(z_list) if z in closure_trial.changeovers}
                        if closure_trial else ())
        for on_face in (True, False):
            _relax_aft_quads(nodes, elements, loops, affected, ids, seg_start, ring_u, locked, physical_face, smooth,
                             on_face=on_face, handoff_rows=handoff_rows)
        closure_quads = [i for i, (row, element) in enumerate(zip(rows, elements))
                         if row[9] == CLOSURE_NAME and len(element) == 4]
        _restore_closure_edge_spacing(nodes, elements, closure_quads, before_relaxation, loops, ids, ring_u, locked, smooth)
    n_source = len(nodes)
    origins = ["station"] * n_source
    if polygon_size is None:
        polygon_size = float(h)
    tip = getattr(geo, "tip_closure", None)
    tip_z = float(getattr(geo, "tip_closure_z", z_list[-1]))
    for j, z in enumerate(z_list):
        members = [m for m in getattr(geo, "transverse", ()) or () if abs(float(m.z) - z) <= 1e-8]
        caps: list = []
        for m in members:
            caps.append(("rib", str(m.name), str(m.name), float(m.thickness), (str(m.name),)))
        if tip is not None and abs(z - tip_z) <= 1e-8 and j == len(z_list) - 1:
            t_tip = float(geo.tip_closure_thickness())
            caps.append(("tip_closure", str(tip.name), str(tip.partition), t_tip, (str(tip.partition),)))
        if not caps:
            continue
        cells = _cells(ids, j, [w for w in webs_at[j] if w not in kind_of])
        for surface, label, part, th, layers in caps:
            for k, cell in enumerate(cells):
                ring = np.asarray([nodes[i] for i in cell], float)
                faces = triangulate_ring(ring, size=polygon_size, pattern="unstructured", split_boundary=False)
                key_of = {tuple(np.round(nodes[i], 12)): i for i in cell}
                for tri in np.asarray(faces, float):
                    tri_ids = []
                    for p in tri:
                        key = tuple(np.round(p, 12))
                        hit = key_of.get(key)
                        if hit is None:
                            hit = new_node(np.array([p[0], p[1], z]))
                            origins.append("interior")
                            key_of[key] = hit
                        tri_ids.append(hit)
                    if len(set(tri_ids)) < 3:
                        continue
                    a3, b3, c3 = (nodes[i] for i in tri_ids)
                    longest = max(np.linalg.norm(b3 - a3), np.linalg.norm(c3 - b3), np.linalg.norm(a3 - c3))
                    if np.linalg.norm(np.cross(b3 - a3, c3 - a3)) <= 1e-9 * longest * longest:
                        continue  # a sliver on three collinear ring nodes (a straight web's row)
                    elements.append(tuple(tri_ids))
                    rows.append((f"{label}:cell_{k}", surface, th, 0.0, layers, (th,), j, z, z, part, "interior"
                                 if any(i >= n_source for i in tri_ids) else "inherited", z, ""))

    pts = np.asarray(nodes, float)
    # The placed trailing edge from the loft (as the ruled mesher), not the loop
    # point farthest from the loop's mean: on a thick section dense near the
    # nose that point can be the leading edge, which flipped web normals.
    te_at = {z: np.asarray(te, float) for z, te in zip(z_list, te_pts)}
    elements, flipped = _oriented(pts, elements, [r[1] for r in rows], z_list, te_at)
    mesh = ShellMesh(
        nodes=pts,
        elements=tuple(tuple(int(i) for i in e) for e in elements),
        name=tuple(r[0] for r in rows),
        surface=tuple(r[1] for r in rows),
        partition=tuple(r[9] for r in rows),
        thickness=np.array([r[2] for r in rows], float),
        eccentricity=np.array([r[3] for r in rows], float),
        layers=tuple(r[4] for r in rows),
        layer_thicknesses=tuple(r[5] for r in rows),
        stations=tuple(z_list),
        n_source=n_source,
        bay=tuple(r[6] for r in rows),
        z0=tuple(r[7] for r in rows),
        z1=tuple(r[8] for r in rows),
        owner_z=tuple(float(r[11]) for r in rows),
        side=tuple(str(r[12]) for r in rows),
        constructor=tuple(r[10] for r in rows),
        flipped=tuple(int(f) for f in flipped),
        node_origin=tuple(origins),
        section_distance=np.zeros(len(pts)),
        recipe=MeshRecipe(tip_h_over_c=None, h=float(h), h_over_c=None, n_span=None, region_h=(),
                          refine=(), edge=tuple(float(h) for _ in z_list),
                          junction_refine=None if junction_refine is None else float(junction_refine),
                          section_curve=section_curve),
        skeleton=tuple(SkeletonLine(key, kind, member, tuple(node), tuple(hl))
                       for key, (kind, member, node, hl) in skel.items()),
        geometry_digest=geometry_digest(geo, z_list),
    )
    handoffs = _closure_handoffs(geo, mesh, graphs) if interrupted and capture_rows is None else {}
    grading = (_closure_grading_rows(mesh, physical_face, float(h))
               if interrupted and capture_rows is None and (zs is None or grade_closure) else ())
    if capture_rows is not None or extra or handoffs or grading:
        station_rows: dict[float, dict[str, list[int]]] = {z: {} for z in z_list}
        for (j, member), node_ids in ids.items():
            station_rows[z_list[j]][member] = node_ids
        if capture_rows is not None:
            capture_rows.update(station_rows)
            return mesh
    if extra:
        baseline = mesh
        narrow_windows = [(a, b) for a, b in zip(z_list, z_list[1:]) if any(a < z < b for z in extra)]
        windows = narrow_windows
        cuts = list(extra)
        for retry in (False, True):
            trial_rows: dict[float, dict[str, list[int]]] = {}
            try:
                trial = _partition_mesh(geo, h=h, zs=sorted(z_list + cuts), sub_partitions=input_bands,
                                        polygon_size=polygon_size, junction_refine=junction_refine,
                                        section_curve=section_curve, section_rtol=section_rtol,
                                        section_sampling=section_sampling, refine_prescribed=False,
                                        capture_rows=trial_rows)
            except ValueError as error:
                emit_event("fallback", "mesh.shell.partition_mesh",
                           "local aft trial could not mesh the added rows", windows=windows, error=str(error))
                break
            repaired = _splice_refined_bays(geo, mesh, trial, station_rows, trial_rows, windows)
            if repaired is not None and not check_shell_mesh(repaired) and not check_junctions(repaired, geo):
                mesh = repaired
            if retry:
                break
            pending = [(a, b) for a, b in windows if not any(a < z < b for z in mesh.stations)]
            shifted = _narrow_strip_skew_rows(baseline, trial, station_rows, trial_rows, pending)
            if not shifted:
                break
            corrections = dict(shifted.values())
            cuts = [corrections.get(z, z) for z in cuts]
            windows = list(shifted)
        unresolved = [(a, b) for a, b in narrow_windows if not any(a < z < b for z in mesh.stations)]
        if unresolved:
            emit_event("fallback", "mesh.shell.partition_mesh",
                       "local aft trial failed the perimeter or shape checks", windows=unresolved)
    def repair_closure(windows, *, graded):
        limits = {z for window in windows for z in window}
        positions = {z: j for j, z in enumerate(z_list) if z in limits}
        trial_data = _ClosureTrial(
            () if graded else tuple(windows.values()),
            {z: (ring_breaks[j], seg_counts[j], retired[j]) for z, j in positions.items()},
            {z: {name: mesh.nodes[row] for name, row in station_rows[z].items()} for z in limits},
            {z: ring_u[j] for z, j in positions.items()},
            graded=graded,
        )
        trial_rows: dict[float, dict[str, list[int]]] = {}
        trial_stations = z_list if graded else mesh.stations
        try:
            trial = _partition_mesh(
                geo, h=h, zs=sorted([*trial_stations, *windows.values()]), sub_partitions=input_bands,
                polygon_size=polygon_size, junction_refine=junction_refine, section_curve=section_curve,
                section_rtol=section_rtol, section_sampling=section_sampling, refine_prescribed=False,
                capture_rows=trial_rows, closure_trial=trial_data,
            )
        except ValueError as error:
            emit_event("fallback", "mesh.shell.partition_mesh", "closure trial with fixed perimeter failed",
                       windows=list(windows), graded=graded, error=str(error))
        else:
            repaired = _splice_refined_bays(geo, mesh, trial, station_rows, trial_rows, windows,
                                            changeovers=() if graded else windows, graded=windows if graded else ())
            if repaired is not None and not check_shell_mesh(repaired) and not check_junctions(repaired, geo):
                return repaired
            emit_event("fallback", "mesh.shell.partition_mesh", "closure trial failed the perimeter or shape checks",
                       windows=list(windows), graded=graded)
        return mesh

    # Keep a previously refined bay intact if the handoff shares its interval.
    handoffs = {(a, b): z for (a, b), z in handoffs.items() if not any(a < cut < b for cut in mesh.stations)}
    if handoffs:
        mesh = repair_closure(handoffs, graded=False)
    for windows in grading:
        mesh = repair_closure(windows, graded=True)
    # The same quality table, rollup and assembled tables as the ruled-strip mesh.
    thickness = np.asarray(mesh.thickness, float)
    table, jmax = _measure(mesh.nodes, mesh.elements, thickness, with_ratio=False)
    facts = assemble(mesh, float(z_list[0]))
    table["volume_ratio"] = volume_ratio_from_edges(facts["edges"], table["shell_volume"])
    return replace(mesh, element_quality=table, quality=quality_rollup(mesh.partition, table, jmax), **facts)


__all__ = ["PartitionMeshError", "junction_edge", "partition_mesh"]
