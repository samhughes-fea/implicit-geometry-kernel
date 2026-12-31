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
The skin loop is meshed as one closed ring from the partition boundary nearest
the trailing edge; it must be closed. Stringers (branches) are strips from a
foot line to a free edge, surface ``"stringer"``; rib and tip faces ignore them.
Terminations ride persistent mesh lines (decision 0018): every web foot, every
partition boundary and every band edge seen anywhere along the span is a line
round the loop at every station, held between its neighbouring lines where its
feature is absent. So the loop's lines never change in number: a web that ends
is a plain all-quad strip that stops on its end station, and caps or skin bays
that appear, vanish or renumber move between existing lines. Boundaries are
followed by partition kind and position, not by name. Each skin quad takes the
partition its middle lies in at the lower station of its bay. Ribs and the tip
closure are triangle fills on the station's skin and web nodes. Every node row
is a station cut, so a web foot is where the web's mid-line meets the skin's
there and lies on both (``check_junctions``, decision 0017); no node is
interpolated between stations.

A ``trailing_edge="medial"`` blade (decision 0030, R9 Section 3.18): the ring
starts at the ``trailing_edge_closure`` where a station has one; the closure's
segments take their own count at each station and shut onto the trailing-edge
vertex where it is absent, and a bay whose counts differ is zipped into quads
and triangles (the only skin triangles). The ``trailing_edge_bond`` branch is a
strip like a stringer, surface ``"trailing_edge_bond"``, each element with the
mean section thickness at its nodes.
"""

from __future__ import annotations

import math
from functools import partial
import re
from dataclasses import replace
from types import MappingProxyType
from typing import Any, Mapping, Sequence

import numpy as np

from implicit_geometry_kernel.blade.loft.parallel_cuts import ParallelCuts, prefetch_shell_graphs, shell_graph_at
from implicit_geometry_kernel.blade.digest import geometry_digest
from implicit_geometry_kernel.blade.hosts import resolve_insets
from implicit_geometry_kernel.blade.skeleton import run_point_at, run_t
from implicit_geometry_kernel.blade.trailing_edge import BOND_NAME, CLOSURE_NAME, structural_min_thickness
from implicit_geometry_kernel.blade.topology.sizing import EPS_OVER_C, GRADING, graded_edge
from implicit_geometry_kernel.mesh.fill import triangulate_ring
from implicit_geometry_kernel.mesh.shell.orient import _oriented
from implicit_geometry_kernel.mesh.shell.spanwise import _freeze_sagitta, _le_te_points
from implicit_geometry_kernel.mesh.quality.metrics import _measure
from implicit_geometry_kernel.mesh.quality import linear_jacobian_quality, quality_rollup, volume_ratio_from_edges
from implicit_geometry_kernel.mesh.tables import assemble
from implicit_geometry_kernel.mesh.shell.line_order import _apart, _foot_between, _ring_order
from implicit_geometry_kernel.mesh.shell.close_lines import (
    _CROSS_CHORD,
    _merge_close_lines,
    _split_crossing_edges,
)
from implicit_geometry_kernel.mesh.shell.counts import solve_counts
from implicit_geometry_kernel.mesh.shell.held_feet import settle_held_feet
from implicit_geometry_kernel.mesh.shell.span_fairing import LEAN, Join, fair_strip, same_columns
from implicit_geometry_kernel.mesh.shell.blocks import LOOP, BlockGraph, BlockMember, PartitionMeshError
from implicit_geometry_kernel.mesh.shell.types import MeshRecipe, ShellMesh, SkeletonLine
from implicit_geometry_kernel.mesh.shell.stations import _rows_with_windows, _web_events, _window_rows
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


def _graph_signature(graph) -> tuple:
    chain = graph.closed_loop_chain()
    if chain is None:
        raise PartitionMeshError(
            f"station z={float(graph.z):g}: the skin loop is not closed; the partition mesher needs a closed loop"
        )
    return tuple(name for name, _, _ in chain), tuple(sorted(w.name for w in graph.webs))


def station_ring_points(graph) -> np.ndarray:
    """The skin loop's vertices of a section's shell graph, in loop order, as one closed ring."""
    flip = _flipped(graph)
    names, seam = _seam_at_te(graph, flip, _graph_signature(graph)[0])
    return _station_loop(graph, flip, names, 1.0, 1.0, seam=seam).points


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


def _ring_run(ks: frozenset, n: int, pad: frozenset = frozenset()) -> tuple[int, int] | None:
    """How many of the ring's ``n`` segments from its start, and up to its end, hold ``ks``.

    Segments of ``pad`` (those of no width) may lie among them. ``None`` when
    ``ks`` is not the ring's first segments, its last, or both.
    """
    low = next((k for k in range(n) if k not in ks and k not in pad), n)
    high = 0 if low == n else next((k for k in range(n) if n - 1 - k not in ks and n - 1 - k not in pad), n)
    if any(low <= k < n - high for k in ks):
        return None
    return (max((k + 1 for k in ks if k < low), default=0),
            max((n - k for k in ks if k >= n - high), default=0))


def _collapse_closure(graphs, loops, names_at, ring_breaks,
                      z_list, held: Sequence[frozenset] | None = None) -> tuple[frozenset, list[frozenset], list[frozenset]]:
    """Shut the trailing-edge closure's segments at stations without a closure (decision 0030).

    Returns the ring segments that hold the closure at any station (empty
    when no station has one) and, per station, those of them that are shut
    there and those the closure covers there. The closure's extent may differ from station to station (a root
    arc that reaches one web further than the face outboard of it): a
    segment the closure covers at some stations only is skin at the others,
    with its own count there. A station without a closure shuts the segments
    of the nearest station that has one: their lines are moved, in place in
    ``ring_breaks``, onto the ``u`` of the ring's trailing-edge vertex, where
    the suction and pressure runs meet, so they share one node. A web foot
    that is there at such a station (``held`` says which lines are not) stays
    where it is, and only the segments between it and the vertex are shut: a
    web that starts beside the trailing edge takes the closure's place for a
    few millimetres of span, and its strip stands on its own feet (BG-149).
    """
    n_st = len(loops)
    none: list[frozenset] = [frozenset()] * n_st
    with_closure = [j for j in range(n_st) if CLOSURE_NAME in names_at[j]]
    if not with_closure:
        return frozenset(), none, none
    at: dict[int, frozenset] = {}
    pads: dict[int, frozenset] = {}
    for j in with_closure:
        lp, b = loops[j], ring_breaks[j]
        here = frozenset(k for k in range(len(b) - 1) if b[k + 1][1] > b[k][1] and any(
            lo - _U_TOL <= 0.5 * (b[k][1] + b[k + 1][1]) <= hi + _U_TOL for lo, hi in lp.spans(CLOSURE_NAME)))
        pads[j] = frozenset(k for k in range(len(b) - 1) if b[k + 1][1] <= b[k][1])
        if not here or _ring_run(here, len(b) - 1, pads[j]) is None:
            raise PartitionMeshError(f"z={z_list[j]:g}: the trailing-edge closure is not one run of ring segments "
                                     "about the trailing-edge vertex")
        at[j] = here
    shut = list(none)
    for j in range(n_st):
        if j in at:
            continue
        near = min(with_closure, key=lambda i: (abs(i - j), i))
        # Between two stretches with a closure only what both have is shut: a segment of
        # one of them alone would open to its full width in one bay half-way (BG-169).
        sides = [i for i in (max((i for i in with_closure if i < j), default=None),
                             min((i for i in with_closure if i > j), default=None)) if i is not None]
        ks = frozenset.intersection(*(at[i] for i in sides)) or at[near]
        b = ring_breaks[j]
        # The ring starts at the trailing-edge vertex, so the closure's segments
        # are the ring's first, its last, or both: each part shuts on its own end.
        low, high = _ring_run(ks, len(b) - 1, pads[near]) or (0, 0)
        if held is not None:
            # The trailing-edge bond stands on the vertex itself: its foot is no web's.
            feet = [k for k in range(len(b))
                    if b[k][0][0] == "junction" and b[k][0][1] != BOND_NAME and b[k][0] not in held[j]]
            low = min([low, *(k - 1 for k in feet if 1 <= k <= low)])
            high = min([high, *(len(b) - 2 - k for k in feet if len(b) - 1 - high <= k <= len(b) - 2)])
        shut[j] = frozenset(k for k in ks if k < low or k >= len(b) - 1 - high)
        for k in range(0, low + 1):
            if b[k][0][0] != "end":
                b[k] = (b[k][0], 0.0)
        for k in range(len(b) - 1 - high, len(b)):
            if b[k][0][0] != "end":
                b[k] = (b[k][0], 1.0)
    return frozenset().union(*at.values()), shut, [at.get(j, frozenset()) for j in range(n_st)]


#: Bounds on how far from the wide row to the narrow row the two inside nodes
#: of a three-to-one pattern stand; between them the nodes stand one wide edge
#: short of the narrow row (R9 section 3.5). The upper bound only keeps them off
#: that row: a bay beside a blade's tip may be a hundred times as long as its edges.
_TRANSITION_DEPTH = (0.5, 0.999)


def _transition_edges(fw: Sequence[float] | np.ndarray, fn: Sequence[float] | np.ndarray) -> set[int]:
    """The narrow row's edges that carry a three-to-one pattern.

    ``fw`` and ``fn`` are the two rows' node fractions along the segment.
    Walking the narrow row, an edge carries a pattern where the wide row's
    third node ahead is nearer the edge's end than its next node is, so the
    patterns stand where the two rows' spacings part and the plain quads
    beside them stay square; the last edges carry what is left.
    """
    n_wide, n_narrow = len(fw) - 1, len(fn) - 1
    left = (n_wide - n_narrow) // 2
    marks: set[int] = set()
    i = 0
    for q in range(n_narrow):
        if left and (left >= n_narrow - q or abs(fw[i + 3] - fn[q + 1]) < abs(fw[i + 1] - fn[q + 1])):
            marks.add(q)
            left -= 1
            i += 3
        else:
            i += 1
    return marks


def _quad_transition(wide: Sequence[int], narrow: Sequence[int], fw: Sequence[float] | np.ndarray,
                     fn: Sequence[float] | np.ndarray, between, flip: bool):
    """All-quad strip between a row of ``len(wide) - 1`` edges and one of two (four, ...) fewer.

    A narrow edge that carries the pattern faces three wide edges: three quads
    on the wide row, one on the narrow row, two nodes inside the bay (decision
    0052, rule 2). ``between(w, n0, n1, f)`` makes the inside node between wide
    node ``w`` and the point at fraction ``f`` of the narrow edge. Yields
    ``(quad, on_wide, i)``: the row the quad's edge ``(i, i + 1)`` is on.
    """
    marks = _transition_edges(fw, fn)
    i = 0
    for q in range(len(narrow) - 1):
        n0, n1 = narrow[q], narrow[q + 1]
        if q in marks:
            pa = between(wide[i + 1], n0, n1, 1.0 / 3.0)
            pb = between(wide[i + 2], n0, n1, 2.0 / 3.0)
            quads = [((wide[i], wide[i + 1], pa, n0), True, i), ((wide[i + 1], wide[i + 2], pb, pa), True, i + 1),
                     ((wide[i + 2], wide[i + 3], n1, pb), True, i + 2), ((pa, pb, n1, n0), False, q)]
            i += 3
        else:
            quads = [((wide[i], wide[i + 1], n1, n0), True, i)]
            i += 1
        for quad, on_wide, e in quads:
            yield (tuple(reversed(quad)) if flip else quad), on_wide, e


def _pentagon_edges(fw: Sequence[float] | np.ndarray, fn: Sequence[float] | np.ndarray) -> set[int]:
    """The narrow row's edges that face two wide edges, by the rule of :func:`_transition_edges`."""
    n_wide, n_narrow = len(fw) - 1, len(fn) - 1
    left = n_wide - n_narrow
    marks: set[int] = set()
    i = 0
    for q in range(n_narrow):
        if left and (left >= n_narrow - q or abs(fw[i + 2] - fn[q + 1]) < abs(fw[i + 1] - fn[q + 1])):
            marks.add(q)
            left -= 1
            i += 2
        else:
            i += 1
    return marks


def _pentagon_transition(wide: Sequence[int], narrow: Sequence[int], fw: Sequence[float] | np.ndarray,
                         fn: Sequence[float] | np.ndarray, between, flip: bool):
    """Strip between a row of ``len(wide) - 1`` edges and one of fewer, a pentagon per edge of difference.

    A narrow edge that carries the change faces two wide edges and is one
    five-sided element with them: three nodes on the wide row, two on the
    narrow one, no node inside the bay (plan row SS8). The nodes run as a
    quad's do, along the root row and back along the tip row, so the row with
    three nodes is the first three (wide row at the root) or the last three.
    The count changes by at most the narrow row's count in one bay. Yields as
    :func:`_quad_transition` does; ``between`` is not used.
    """
    marks = _pentagon_edges(fw, fn)
    i = 0
    for q in range(len(narrow) - 1):
        n0, n1 = narrow[q], narrow[q + 1]
        if q in marks:
            cell: tuple[int, ...] = (wide[i], wide[i + 1], wide[i + 2], n1, n0)
            step = 2
        else:
            cell = (wide[i], wide[i + 1], n1, n0)
            step = 1
        yield (tuple(reversed(cell)) if flip else cell), True, i
        i += step


#: The element patterns that change a column count between two rows, and the
#: step the count changes by: ``transitions`` of :func:`partition_mesh`.
_TRANSITIONS = {"quad": (_quad_transition, 2), "pentagon": (_pentagon_transition, 1)}


#: The lean a column may keep through a bay where its segment's count changes, in units
#: of a plain column's (:data:`~implicit_geometry_kernel.mesh.shell.span_fairing.LEAN`):
#: 45 degrees. Less would press the pattern's own quads out of shape.
_CHANGE_LEAN = 2.0


def _pattern_joins(fa: np.ndarray, fb: np.ndarray, step: int) -> list[Join]:
    """The joins of a bay whose two rows differ in count, root-side row first (:func:`fair_strip`).

    A node that runs through the bay is joined to its node on the other row.
    A node that ends in a pattern is joined to the place on the narrow edge it
    faces (a third or two thirds along it for a three-to-one pattern, its
    middle for a pentagon); that join is not held to the lean.
    """
    wide_first = len(fa) > len(fb)
    fw, fn = (fa, fb) if wide_first else (fb, fa)
    marks = _transition_edges(fw, fn) if step == 2 else _pentagon_edges(fw, fn)
    joins: list[Join] = []
    i = 0

    def join(wide, narrow, allowed: float) -> None:
        joins.append((wide, narrow, allowed) if wide_first else (narrow, wide, allowed))

    for q in range(len(fn) - 1):
        join(((i, 1.0),), ((q, 1.0),), _CHANGE_LEAN)
        if q in marks:
            for m in range(1, step + 1):
                share = m / (step + 1.0)
                join(((i + m, 1.0),), ((q, 1.0 - share), (q + 1, share)), 0.0)
            i += step
        i += 1
    join(((i, 1.0),), ((len(fn) - 1, 1.0),), _CHANGE_LEAN)
    return joins


def _station_runs(web_src: Mapping, name: str, n_st: int) -> list[list[int]]:
    """The unbroken runs of stations at which web ``name`` is there, root first."""
    runs: list[list[int]] = []
    for j in range(n_st):
        if (j, name) in web_src:
            if runs and runs[-1][-1] == j - 1:
                runs[-1].append(j)
            else:
                runs.append([j])
    return runs


def _fair_run(ts: Sequence[np.ndarray], z: Sequence[float], length: Sequence[float],
              changing: Sequence[bool], step: int) -> list[np.ndarray]:
    """A strip's node places at a run of stations, faired along the span (R9.34).

    ``ts`` holds each station's places across the strip, both ends included, in the
    units of ``length`` (the length of the whole line at that station, in metres per
    unit). A bay whose two rows differ in count is crossed only where ``changing``.
    """
    if len(ts) < 2:
        return list(ts)
    given = [(t - t[0]) / _strip_width(t) for t in ts]
    joins: list = []
    for fa, fb, crossed in zip(given, given[1:], changing):
        if len(fa) == len(fb):
            joins.append(same_columns(len(fa) - 1))
        else:
            joins.append(_pattern_joins(fa, fb, step) if crossed else None)
    faired = fair_strip(given, z, [_strip_width(t) * float(m) for t, m in zip(ts, length)], joins)
    if faired is given:
        return list(ts)
    return [np.concatenate([[t[0]], t[0] + f[1:-1] * (t[-1] - t[0]), [t[-1]]]) for t, f in zip(ts, faired)]


def _skin_bay(a: Sequence[int], b: Sequence[int], sa: Sequence[int], sb: Sequence[int],
              ua: np.ndarray, ub: np.ndarray, zipped: frozenset = frozenset(), between=None,
              closure_end: Mapping[int, int] | None = None, pattern=_quad_transition):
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
    ``closure_end`` names, for a segment the closure covers at one station of
    the bay only, that station (0 or 1): the segment's triangles are the
    closure's there, whichever row their edge is on.
    """
    closure_end = closure_end or {}
    for k in range(len(sa) - 1):
        na, nb = sa[k + 1] - sa[k], sb[k + 1] - sb[k]
        if na == nb:
            for m in range(na):
                i, q = sa[k] + m, sb[k] + m
                yield (a[i], a[i + 1], b[q + 1], b[q]), 0, (i, i + 1)
            continue
        if k not in zipped and between is not None and na and nb:
            # Counts follow the width (decision 0052, rule 2): quads only, each
            # owned by the bay's root station like a plain quad (BG-067), at the
            # root row's edge its middle faces.
            row_a, row_b = a[sa[k]:sa[k + 1] + 1], b[sb[k]:sb[k + 1] + 1]
            fa, fb = _segment_fractions(ua, sa[k], na), _segment_fractions(ub, sb[k], nb)
            strip = (pattern(row_a, row_b, fa, fb, between, False) if na > nb
                     else pattern(row_b, row_a, fb, fa, between, True))
            for quad, on_wide, e in strip:
                if on_wide == (na > nb):
                    i = e
                else:
                    mid = 0.5 * (fb[e] + fb[e + 1])
                    i = int(np.clip(np.searchsorted(fa, mid, side="right") - 1, 0, na - 1))
                yield quad, 0, (sa[k] + i, sa[k] + i + 1)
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
                if closure_end.get(k) == 1 and nb:
                    qe = sb[k] + min(q, nb - 1)
                    yield (a[ia], a[ia + 1], b[qb]), 1, (qe, qe + 1)
                else:
                    yield (a[ia], a[ia + 1], b[qb]), 0, (ia, ia + 1)
                i += 1
            else:
                ia, qb = sa[k] + i, sb[k] + q
                if closure_end.get(k) == 0 and na:
                    ie = sa[k] + min(i, na - 1)
                    yield (a[ia], b[qb + 1], b[qb]), 0, (ie, ie + 1)
                else:
                    yield (a[ia], b[qb + 1], b[qb]), 1, (qb, qb + 1)
                q += 1


def _run_length(run) -> float:
    """Arc length of a run's polyline in its section plane."""
    pts = np.asarray(run.points, float)[:, :2]
    return float(np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1)))


def _web_bay(a: Sequence[int], b: Sequence[int], ca: Sequence[int], cb: Sequence[int],
             ta: np.ndarray, tb: np.ndarray, between, pattern=_quad_transition):
    """Elements of one bay of a web, segment by segment: ``(element, owning row, edge index on it)``."""
    ia = ib = 0
    for na, nb in zip(ca, cb):
        fa = (ta[ia:ia + na + 1] - ta[ia]) / max(ta[ia + na] - ta[ia], _T_TOL)
        fb = (tb[ib:ib + nb + 1] - tb[ib]) / max(tb[ib + nb] - tb[ib], _T_TOL)
        if na == nb:
            for m in range(na):
                yield (a[ia + m], a[ia + m + 1], b[ib + m + 1], b[ib + m]), 0, ia + m
        elif na > nb:
            for quad, on_wide, e in pattern(a[ia:ia + na + 1], b[ib:ib + nb + 1], fa, fb, between, False):
                yield (quad, 0, ia + e) if on_wide else (quad, 1, ib + e)
        else:
            for quad, on_wide, e in pattern(b[ib:ib + nb + 1], a[ia:ia + na + 1], fb, fa, between, True):
                yield (quad, 1, ib + e) if on_wide else (quad, 0, ia + e)
        ia, ib = ia + na, ib + nb


#: A segment may keep a count up to this fraction above the one its width needs,
#: so a width that wavers about a whole number of edges does not change the count.
_COUNT_SLACK = 0.1
#: The edge measure aims at the chordal tolerance itself, so the check of a chord
#: against the ring allows this fraction over it: a count is raised for a real
#: overshoot, not for round-off about the tolerance.
_CHORD_MARGIN = 0.02


def _columns(width: float) -> int:
    """Columns a width in local edges needs: the next whole number, a whole width as itself."""
    return int(math.ceil(width - 1e-9))


def _follow_width(need: Sequence[int], most: Sequence[int] | None = None, step: int = 2,
                  least: Sequence[int] | None = None) -> list[int]:
    """Column count of one segment at each station, from the count its width needs there.

    The counts keep one parity along the span (that of the narrowest station,
    or with ``most`` the parity that changes the count least often), so every
    change is by two and a bay between two counts is all quads
    (decision 0052, rule 2); a bay changes by no more than twice its smaller
    count, one three-to-one pattern per narrow edge. ``most``, if given, is
    the largest count each station may take (:data:`_COUNT_SLACK` above its
    need): the count then changes only where no one count serves a run of
    stations, each run taking the largest need in it. With ``step`` 1
    (pentagon transitions, plan row SS8) the counts keep no parity, and a bay
    changes by no more than its smaller count, one pentagon per narrow edge.
    ``least``, if given, is the smallest count each station may take in place
    of one the parity would lift past ``most``.
    """
    def runs(odd: int | None) -> list[int]:
        out = [n if odd is None else n + (n - odd) % 2 for n in need]
        if most is None:
            return out
        if least is not None and odd is not None:
            out = [n - 1 if o > m and n - 1 >= max(lo, 1) else o for o, n, m, lo in zip(out, need, most, least)]
        top = [max(lo, m if odd is None else m - (m - odd) % 2) for lo, m in zip(out, most)]
        j = 0
        while j < len(out):
            e, lo, hi = j, out[j], top[j]
            while e + 1 < len(out) and max(lo, out[e + 1]) <= min(hi, top[e + 1]):
                e += 1
                lo, hi = max(lo, out[e]), min(hi, top[e])
            out[j:e + 1] = [lo] * (e + 1 - j)
            j = e + 1
        return out

    if step == 1:
        out = runs(None)
    elif most is None:
        out = runs(min(need) % 2)
    else:
        # The parity that least often splits a strip of one column (it may be far
        # narrower than an edge), then the one with fewer changes of count along the
        # span, then fewer columns.
        out = min((runs(0), runs(1)), key=lambda c: (sum(n > m for n, m, lo in zip(c, most, need) if lo <= 1),
                                                     sum(a != b for a, b in zip(c, c[1:])), sum(c)))
    # A dip shorter than three stations is not worth two transitions.
    j = 1
    while j < len(out) - 1:
        e = j
        while e < len(out) - 1 and out[e] == out[j]:
            e += 1
        if e < len(out) and e - j < 3 and out[j - 1] > out[j] < out[e]:
            out[j:e] = [min(out[j - 1], out[e])] * (e - j)
        j = e
    changed = True
    while changed:
        changed = False
        for j in range(len(out) - 1):
            lo = j if out[j] <= out[j + 1] else j + 1
            if abs(out[j + 1] - out[j]) > step * out[lo]:
                out[lo] += step
                changed = True
    return out


#: The longest edge the sizing contract allows, in local edges (decision 0052).
_LONGEST = 1.5

#: A bay shorter than this many of the segment's own edges is too short for a
#: change of count: the transition pattern in it is flat (its inside nodes sit
#: within a fraction of an edge of both rows).
_SHORT_BAY = 0.75


def _change_in_long_bays(counts: Sequence[int], length: Sequence[float], bays: Sequence[float], step: int) -> list[int]:
    """``counts`` of one segment, a change of count moved out of a bay too short for its pattern.

    Rows stand a fraction of an edge apart beside an event (a layer's end, a
    web's start). A change of count there is made in the first longer bay on
    the side of the smaller count: the stations up to it take the larger count,
    so no edge grows. The change stays where the next bay is no longer, or
    where the move would break the rule of one pattern per narrow edge.
    """
    out = list(counts)
    for _ in range(len(out)):
        moved = False
        for b in range(len(out) - 1):
            if out[b] == out[b + 1]:
                continue
            lo, hi = (b, b + 1) if out[b] < out[b + 1] else (b + 1, b)
            if out[lo] <= 0 or bays[b] >= _SHORT_BAY * length[lo] / out[lo]:
                continue
            # Walk on the smaller count's side to the first bay long enough (or the first
            # longer one where the count changes again), lifting the stations passed.
            d = -1 if lo == b else 1
            end = lo
            while (0 <= end + d < len(out) and out[end + d] == out[lo]
                   and bays[min(end, end + d)] < _SHORT_BAY * length[lo] / out[lo]):
                end += d
            far = end + d
            if not 0 <= far < len(out) or bays[min(end, far)] <= bays[b]:
                continue
            if out[far] != out[lo] and abs(out[far] - out[hi]) > step * min(out[far], out[hi]):
                continue
            for j in range(min(lo, end), max(lo, end) + 1):
                out[j] = out[hi]
            moved = True
        if not moved:
            break
    return out


def _change_before_sliver(counts: Sequence[int], width: Sequence[float]) -> list[int]:
    """``counts`` of one segment, none going from three to one onto a row too narrow for the pattern.

    The three-to-one pattern's inside edges are a third of the narrow row's
    one edge. On a row narrower than three merge distances (``width`` in local
    edges) they are shorter than the contract's least edge, so the change is
    made a row earlier, where the strip is still wide: the row of three takes
    one column when that is no longer than :data:`_LONGEST` local edges.
    """
    out = list(counts)
    least = 3.0 * DEFAULT_TOLERANCES.mesh_line * (1.0 + _COUNT_SLACK)
    for j, n in enumerate(counts):
        beside = [i for i in (j - 1, j + 1) if 0 <= i < len(out)]
        if (n == 3 and width[j] <= _LONGEST and all(out[i] <= 3 for i in beside)
                and any(counts[i] == 1 and width[i] < least for i in beside)):
            out[j] = 1
    return out


def _segment_fractions(u: np.ndarray, start: int, n: int) -> np.ndarray:
    """Fraction along a ring segment of its ``n + 1`` row nodes (all zero for a shut one)."""
    seg = np.asarray(u[start:start + n + 1], float)
    if n == 0:
        return np.zeros(1)
    return (seg - seg[0]) / max(float(seg[-1] - seg[0]), 1e-300)


#: Two mesh lines round the loop closer than this (in normalised loop arc
#: length) are one point: they share a node.
_U_TOL = DEFAULT_TOLERANCES.solve


#: Where a band edge on its host's end waits, held, in the host's own ``t``.
_HOLD_T = 1e-3


_LINE_RANK = {"junction": 0, "partition_boundary": 1, "band": 2}
"""Which of two close lines keeps its place: a web foot, then a partition boundary, then a band edge."""


def _snap_close_lines(real: list[dict], tols: Sequence[float], lengths: Sequence[float],
                      z_list: Sequence[float], foot_lines: Sequence[dict] = ()) -> list[dict]:
    """Lines closer than ``e h`` wherever they are stand on one point (decision 0052, rule 1).

    ``tols[j]`` is ``e h`` in normalised ring ``u`` at station ``j``. A line takes
    the place of another when, at every station where it is real, the other is
    real too and within the tolerance. The lines are taken in rank order (web
    feet, partition boundaries, band edges; then by key), and a line only
    takes the place of one that keeps its own. Only a partition boundary
    moves. A web foot does not (two feet that close are a web that is ending,
    an event of rule 3); a boundary of the trailing-edge closure shuts onto
    the ring start by its own rule (decision 0030); and a sub-partition band
    edge stands on another line by :func:`_merge_close_lines`, which keeps the
    two edges of one band apart.
    Lines on one point share a node at
    every station, so no column lies between them. Each line keeps its key, so
    the skeleton still names it. A line does not move over a web foot, held feet
    (``foot_lines``) included: it is keyed by the foot before it, and the lines
    held beside that foot would then be on its other side. One ``clamp`` event
    per line that moves gives its largest move in metres.

    Lines that are close along part of the span only keep their own places:
    joining them there changes the column count between rows, which is rule 2.
    """
    keys = sorted({k for at in real for k in at}, key=lambda k: (_LINE_RANK.get(k[0], 3), repr(k)))
    target: dict = {}
    for key in keys:
        if key[0] != "partition_boundary" or CLOSURE_NAME in key[1][0]:
            continue
        at_stations = [j for j, at in enumerate(real) if key in at]
        best = None
        for other in keys:
            if other == key or other in target:
                continue
            if _LINE_RANK.get(other[0], 3) > _LINE_RANK.get(key[0], 3) or (
                    _LINE_RANK.get(other[0], 3) == _LINE_RANK.get(key[0], 3) and repr(other) > repr(key)):
                continue
            if not all(other in real[j] for j in at_stations):
                continue
            if foot_lines and any(_foot_between(foot_lines[j], real[j][key], real[j][other]) for j in at_stations):
                continue
            gaps = [abs(float(real[j][key]) - float(real[j][other])) for j in at_stations]
            if all(g <= tols[j] for g, j in zip(gaps, at_stations)) and any(g > _U_TOL for g in gaps):
                far = max(g * float(lengths[j]) for g, j in zip(gaps, at_stations))
                if best is None or far < best[1]:
                    best = (other, far)
        if best is not None:
            target[key] = best[0]
            zs = [float(z_list[j]) for j in at_stations]
            emit_event("clamp", "mesh.shell.partition_mesh",
                       f"mesh line {key!r} stands on {best[0]!r} from z = {min(zs):.6g} to {max(zs):.6g} m",
                       line=repr(key), onto=repr(best[0]), stations=len(zs), z_first=min(zs), z_last=max(zs),
                       distance=best[1])
    if not target:
        return real
    return [{key: (at[target[key]] if key in target else u) for key, u in at.items()} for at in real]


class _StationLoop:
    """The skin loop at one station as one closed ring along the loop direction.

    ``points`` run from the start of the first partition round to it again;
    ``u`` is their normalised arc length and ``w`` the graded edge measure,
    each partition's own measure laid end to end. ``boundaries`` holds the
    ``u`` of each partition boundary but the ring start.
    """

    def __init__(self, graph, flip: frozenset, loop_names: Sequence[str], h: float, chord: float,
                 seam: int | None = None, stub: float = 0.0):
        by_name = {r.name: r for r in graph.loop}
        self.runs = [by_name[n] for n in loop_names]
        self._h, self._chord, self._stub = float(h), float(chord), float(stub)
        self._cones: tuple[tuple[float, float], ...] = ()
        #: ``(u, edge)``: the cap on the edge that grading along the span puts on this station.
        self.span_cap: tuple[np.ndarray, np.ndarray] | None = None
        self._oriented: list[np.ndarray] = []
        for r in self.runs:
            p = np.asarray(r.points, float)
            self._oriented.append(p[::-1].copy() if r.name in flip else p)
        names = list(loop_names)
        #: ``(t, name)`` when the ring starts inside its first partition, at that
        #: partition's own ``t``: the part after the start is first and the part
        #: before it last (the trailing-edge closure about the trailing-edge vertex).
        self.seam: tuple[float, str] | None = None
        if seam is not None:
            p = self._oriented[0]
            self.seam = (float(run_t(p[:, :2])[seam]), names[0])
            self._oriented = [p[seam:], *self._oriented[1:], p[:seam + 1]]
            self.runs.append(self.runs[0])
            names.append(names[0])
        lengths = [float(np.sum(np.linalg.norm(np.diff(p[:, :2], axis=0), axis=1))) if len(p) > 1 else 0.0
                   for p in self._oriented]
        self._lengths = lengths
        self.length = float(sum(lengths)) or 1.0
        self.s0 = np.concatenate([[0.0], np.cumsum(lengths)[:-1]]) / self.length
        self.s1 = np.cumsum(lengths) / self.length
        self._build(())
        self.index = {name: i for i, name in enumerate(names[:len(loop_names)])}
        #: ``[(kind pair, u)]``: each boundary but the ring start, with the kinds
        #: of the partitions before and after it (see :func:`_kind`).
        self.boundaries = [((_kind(names[i - 1]), _kind(names[i])), float(self.s0[i])) for i in range(1, len(names))]
        if seam is None and len(names) > 1 and names[-1] == CLOSURE_NAME:
            # The closure ends on the ring start (a flat face split at its pressure-side
            # corner): its boundary with the first partition is there, on the start, not absent.
            self.boundaries.insert(0, ((_kind(names[-1]), _kind(names[0])), 0.0))

    def _build(self, cones: Sequence[tuple[float, float]]) -> None:
        """``points``, ``u`` and ``w`` round the ring, with junction ``cones`` ``(u, edge)`` (may be empty)."""
        pts_all: list[np.ndarray] = []
        u_all: list[np.ndarray] = []
        w_all: list[np.ndarray] = []
        w_off = 0.0
        for i, (p, n) in enumerate(zip(self._oriented, self._lengths)):
            cap = None
            span = self.span_cap
            if cones or span is not None:
                def cap(s_local: np.ndarray, _s0: float = float(self.s0[i]) * self.length, _span=span) -> np.ndarray:
                    out = _cone_cap(_s0 + s_local, cones, self.length) if cones else np.full(np.shape(s_local), np.inf)
                    if _span is not None:
                        out = np.minimum(out, np.interp((_s0 + s_local) / self.length, _span[0], _span[1]))
                    return out
            tt, w = _edge_measure(p, self._h, self._chord, cap, self._stub)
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

    def refine_at(self, cones: Sequence[tuple[float, float]]) -> None:
        """Rebuild the edge measure with the edge capped at ``edge`` at each ring ``u`` (junction refinement)."""
        if cones:
            self._cones = tuple((float(u), float(e)) for u, e in cones)
            self._build(self._cones)

    def edge_at(self, u: np.ndarray) -> np.ndarray:
        """The edge in metres the measure asks for at ring ``u``."""
        mid = 0.5 * (self.u[1:] + self.u[:-1])
        edge = np.diff(self.u) * self.length / np.diff(self.w)  # the measure is strictly increasing
        return np.interp(u, mid, edge)

    def cap_along_span(self, u: np.ndarray, edge: np.ndarray) -> None:
        """Rebuild the edge measure with the edge capped by ``edge`` at ring ``u`` (grading along the span)."""
        self.span_cap = (np.asarray(u, float), np.asarray(edge, float))
        self._build(self._cones)

    def u_of(self, host: str, t: float) -> float:
        """Ring ``u`` of the point at ``t`` (along the loop direction) on partition ``host``."""
        i = self.index[host]
        if self.seam is not None and host == self.seam[1]:
            t0 = self.seam[0]
            if float(t) < t0:  # the part before the ring start is the ring's last
                return float(self.s0[-1] + float(t) / t0 * (self.s1[-1] - self.s0[-1]))
            return float(self.s0[0] + (float(t) - t0) / (1.0 - t0) * (self.s1[0] - self.s0[0]))
        return float(self.s0[i] + float(t) * (self.s1[i] - self.s0[i]))

    def spans(self, host: str) -> list[tuple[float, float]]:
        """The ring ``u`` intervals partition ``host`` holds: two when the ring starts inside it."""
        i = self.index[host]
        out = [(float(self.s0[i]), float(self.s1[i]))]
        if self.seam is not None and host == self.seam[1]:
            out.append((float(self.s0[-1]), float(self.s1[-1])))
        return out

    def run_at(self, u: float):
        """The loop partition holding ring parameter ``u``."""
        i = int(np.searchsorted(self.s1, float(u), side="right"))
        return self.runs[min(i, len(self.runs) - 1)]


def _kind(name: str) -> str:
    """A partition's kind without its place: ``skin_suction_surface:bay_3`` and
    ``skin_suction_surface:trailing_edge`` are both ``skin_suction_surface``, and
    ``spar_cap_suction_surface_2`` is ``spar_cap_suction_surface``. Partition
    names renumber as webs and caps come and go; kinds do not."""
    return re.sub(r"_\d+$", "", name.split(":")[0])


#: How far, in normalised loop arc length, a partition boundary may move from
#: one station to the next and still be the same mesh line.
_TRACK_U = 0.03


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
    apart = _apart(real)
    rank: dict = {}
    for order in (range(1, n), range(n - 2, -1, -1)):
        for j in order:
            ref = lines[j - 1] if order.step == 1 else lines[j + 1]
            ring = _ring_order(ref, rank, apart, j - order.step)
            rank = {k: i for i, k in enumerate(ring)}
            for key in [k for k in ring if k not in lines[j]]:
                hint = hints[j].get(key) if hints is not None else None
                lines[j][key] = float(hint) if hint is not None else _held_u(ref, lines[j], key, rank)
    return lines


def _hold_among_feet(real: list[dict], foot_lines: list[dict], hints: list[dict] | None = None) -> list[dict]:
    """:func:`_hold_absent` of every line, a held web foot staying where ``foot_lines`` has it.

    A partition boundary is keyed by the foot line before it round the ring
    (:func:`_track_boundaries`), held feet included. So a held foot keeps the
    place the keys were made against: held anew among all the lines it could
    land on the other side of a boundary keyed to it, and that boundary's held
    line would then cross the foot where the web starts (BG-133).
    """
    return _hold_absent([{**foot_lines[j], **at} for j, at in enumerate(real)], hints)


def _slot(foot_lines: dict, u: float):
    """The web-foot line just before ``u`` round the ring (``None`` before the first)."""
    before = [(v, k) for k, v in foot_lines.items() if v < u - _U_TOL]
    return max(before)[1] if before else None


def _track_boundaries(loops: Sequence[Any], feet: dict, foot_lines: list[dict],
                      z_list: Sequence[float] | None = None) -> list[dict]:
    """``{key: u}`` per station of the partition boundaries no web foot sits on.

    Boundaries are followed along the span by kind pair, by the web-foot line
    they follow, and by position, not by partition name: each takes the
    line of the same kind pair and foot in the same place round the ring where
    the station before has as many of them and none moves more than
    :data:`LEAN` metres across per metre of span, else the nearest one seen at
    an earlier station within :data:`_TRACK_U`, or starts a new line. A cap edge that crosses a
    web foot therefore becomes a new line on the far side, and the old one is
    held on its own side, so lines never cross. A line that ended before another
    of its kind pair and foot began is not taken up again: it has been held on
    one side of the later line, and the boundary may be on the other (BG-146).
    """
    out: list[dict] = []
    last: dict = {}  # key -> u where last seen
    seen: dict = {}  # key -> station where last seen
    begun: dict = {}  # kind pair and foot -> station where its newest line began
    counter: dict = {}
    now: dict = {}  # key -> kind pair and foot it follows, its own until it leaves a foot beside another partition
    waiting: dict = {}  # key -> station where it last waited on a foot, and that foot
    for j, lp in enumerate(loops):
        foot_u = [u for (jj, _w, _e), u in feet.items() if jj == j]

        def beside(foot, at=foot_lines[j]):  # a foot on the ring start is no foot before a line
            return None if foot is None or at.get(foot, 1.0) <= _U_TOL else foot

        found = [((pair, _slot(foot_lines[j], u)), u) for pair, u in lp.boundaries
                 if not any(min(abs(u - f), 1.0 - abs(u - f)) <= _U_TOL for f in foot_u)]
        # A boundary of the trailing-edge closure (decision 0030) is one line
        # whatever it moves: there is one per kind pair, and on a root cylinder
        # turning into an aerofoil it moves fast as the aft arc shrinks.
        cands = sorted(
            (abs(u - lu), i, key) for i, (pair, u) in enumerate(found) for key, lu in last.items()
            if (now[key] == pair and seen[key] >= begun[pair]
                and (abs(u - lu) <= _TRACK_U or CLOSURE_NAME in pair[0]))
            # The closure's boundary on the ring start follows no web foot there: it is the
            # line of its kind pair, whatever foot that line followed before (BG-148), unless
            # that foot stands off the ring start: the line would have crossed it (BG-166).
            or (u <= _U_TOL and CLOSURE_NAME in pair[0] and now[key][0] == pair[0]
                and foot_lines[j].get(now[key][1], 0.0) <= _U_TOL)
        )
        # As many lines of a kind pair and foot as at the station before are the same
        # lines in the same order, when a long bay lets them move that far (BG-168).
        reach = LEAN * (z_list[j] - z_list[j - 1]) if z_list is not None and j else 0.0
        taken: dict = {}
        for pair in {pair for pair, _u in found} if reach else ():
            here = sorted((u, i) for i, (p, u) in enumerate(found) if p == pair)
            there = sorted((u, key) for key, u in last.items() if now[key] == pair and seen[key] == j - 1)
            if len(here) == len(there) and all(
                    abs(u - v) * lp.length <= reach for (u, _i), (v, _k) in zip(here, there)):
                taken.update({i: key for (_u, i), (_v, key) in zip(here, there)})
        used: set = set(taken.values())
        for _d, i, key in cands:
            if i in taken or key in used:
                continue
            taken[i] = key
            used.add(key)
        at: dict = {}
        for i, (pair, u) in enumerate(found):
            key = taken.get(i)
            if reach and waiting and (key is None or seen[key] < j - 1):
                # The closure's end leaves the foot it waited on beside another partition than it
                # came with, or the partition's end there without the closure: it is that line, and
                # not one of the boundary's own kind that ended further back (BG-168). It moved
                # with the foot while it waited, so its way is measured from the foot.
                left = [(abs(u - foot_lines[j].get(foot, last[k])), k) for k, (since, foot) in waiting.items()
                        if since == j - 1 and k not in used and beside(now[k][1]) == beside(pair[1])
                        and (_same_edge(now[k][0], pair[0]) or _end_without_closure(now[k][0], pair[0]))]
                if left and min(left)[0] * lp.length <= reach:
                    key = min(left)[1]
                    used.add(key)
                    now[key] = pair
                    begun[pair] = j
            if key is None:
                counter[pair] = counter.get(pair, -1) + 1
                key = ("partition_boundary", pair, counter[pair])
                begun[pair] = j
                now[key] = pair
            at[key] = u
            last[key] = u
            seen[key] = j
        # A line that has run onto a foot beside it waits there: the boundary that leaves
        # the foot on the same side is the same line again (BG-168).
        for pair, u in lp.boundaries if reach else ():
            on = {beside(side): k for k, v in foot_lines[j].items() if (j, *k[1:]) in feet and abs(u - v) <= _U_TOL
                  for side in (k, _slot(foot_lines[j], v - 2.0 * _U_TOL))}
            waits = [(abs(u - last[key]), key) for key in last
                     if key not in at and seen[key] == j - 1 and _same_edge(now[key][0], pair) and beside(now[key][1]) in on]
            # (the closure's boundary is one line whatever it moves, as above)
            if waits and (min(waits)[0] * lp.length <= reach or (CLOSURE_NAME in pair and now[min(waits)[1]][0] == pair)):
                key = min(waits)[1]
                last[key], seen[key], waiting[key] = u, j, (j, on[beside(now[key][1])])
        out.append(at)
    return out


def _same_edge(a: tuple, b: tuple) -> bool:
    """Whether two kind pairs are one edge: the same pair, or the same end of the trailing-edge closure."""
    return a == b or any(x == y == CLOSURE_NAME for x, y in zip(a, b))


def _end_without_closure(a: tuple, b: tuple) -> bool:
    """Whether one of two kind pairs is the end of a partition at the closure and the other that end without it."""
    return any(x == y for x, y in zip(a, b)) and (CLOSURE_NAME in a) != (CLOSURE_NAME in b)


def _ends_on_feet(loops: Sequence[Any], feet: dict, foot_lines: list[dict], bounds: list[dict],
                  z_list: Sequence[float]) -> list[dict]:
    """``{key: u}`` per station of the partition boundaries that have run onto a web foot there.

    A cap edge that crosses a web foot ends as one line and begins as another
    (:func:`_track_boundaries`). At a station where it stands on the foot
    itself it is neither, only the foot; so the line it was one station before,
    or is one station after, is held on that foot, and the bay between is
    divided where the partitions are (BG-168). Only where the line reaches the
    foot at no more than :data:`LEAN` metres across per metre of span.
    From both sides, where the line is real on both.
    """
    out: list[dict] = [{} for _ in loops]
    for j, lp in enumerate(loops):
        for pair, u in lp.boundaries:
            foot = next((("junction", w, e) for (jj, w, e), f in feet.items()
                         if jj == j and min(abs(u - f), 1.0 - abs(u - f)) <= _U_TOL), None)
            if foot is None:
                continue
            near_by: dict = {}  # line -> whether it reaches the foot slowly enough from every side it comes from
            for i in (j - 1, j + 1):
                if not 0 <= i < len(loops) or foot not in foot_lines[i]:
                    continue
                at = foot_lines[i][foot]
                near = [(abs(v - at), key) for key, v in bounds[i].items()
                        if _same_edge(key[1][0], pair) and key not in bounds[j]
                        and not any(min(v, at) + _U_TOL < f < max(v, at) - _U_TOL for f in foot_lines[i].values())]
                if near:
                    gap, key = min(near)
                    near_by[key] = near_by.get(key, True) and gap * loops[i].length <= LEAN * abs(z_list[i] - z_list[j])
            out[j].update({key: foot_lines[j][foot] for key, slow in near_by.items() if slow})
        # The end of the trailing-edge closure is one edge, whatever partition is beside it:
        # where a cap takes the skin's place there, one line gives way to the other in place.
        # So does any boundary that stays where it is, as at the leading edge when the caps reach it.
        for key, u in bounds[j].items():
            for i in (j - 1, j + 1):
                if not 0 <= i < len(loops):
                    continue
                for other, v in bounds[i].items():
                    if other in bounds[j] or key in bounds[i] or other[1][1] != key[1][1]:
                        continue
                    one_end = any(a == b == CLOSURE_NAME for a, b in zip(key[1][0], other[1][0]))
                    if abs(u - v) <= _U_TOL or (one_end and abs(u - v) * lp.length <= LEAN * abs(z_list[i] - z_list[j])):
                        out[j][other] = u
    return out


def _station_loop(graph, flip: frozenset, loop_names: Sequence[str], h: float, chord: float,
                  seam: int | None = None, stub: float = 0.0) -> _StationLoop:
    return _StationLoop(graph, flip, loop_names, h, chord, seam, stub)


def _seam_at_te(graph, flip: frozenset, loop_names: Sequence[str]) -> tuple[tuple, int | None]:
    """``loop_names`` turned so the ring starts at the trailing-edge vertex, and where in the closure that is.

    With a trailing-edge closure (decision 0030) the ring's trailing-edge
    vertex, where the suction and pressure runs met before the closure was
    split out of them, is on the closure: inside it, or at one of its ends
    where a cap has taken one side of the face. The vertex moves smoothly
    along the span; the closure's ends do not (a web that starts takes a
    cap to the vertex in one step), so the ring starts at the vertex. Returns
    the names from the partition that holds the vertex and the index of the
    vertex in that partition's points along the loop, ``None`` at its start.
    """
    names = list(loop_names)
    vertex = getattr(graph, "_aft_face_vertex", None)
    if CLOSURE_NAME not in names or vertex is None:
        return tuple(names), None
    i0 = names.index(CLOSURE_NAME)
    names = names[i0:] + names[:i0]
    run = next(r for r in graph.loop if r.name == CLOSURE_NAME)
    p = np.asarray(run.points, float)[:, :2]
    p = p[::-1] if CLOSURE_NAME in flip else p
    k = _nearest(p, np.asarray(vertex, float))
    if k == 0:
        return tuple(names), None
    if k == len(p) - 1:
        return tuple(names[1:] + names[:1]), None
    return tuple(names), k


def _nearest(points: np.ndarray, target: np.ndarray) -> int:
    return int(np.argmin(np.linalg.norm(np.asarray(points, float)[:, :2] - np.asarray(target, float)[:2], axis=1)))


def _start_at_te(graph, flip: frozenset, loop_names: Sequence[str], te: np.ndarray) -> tuple:
    """``loop_names`` turned to start at the partition whose start is nearest ``te``.

    A trailing-edge closure (decision 0030) is always first: the trailing-edge
    point is near the middle of its arc, as far from one end as the other, so
    nearest-start would pick either end from one station to the next.
    """
    if CLOSURE_NAME in loop_names:
        i0 = list(loop_names).index(CLOSURE_NAME)
        return tuple(list(loop_names)[i0:] + list(loop_names)[:i0])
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


def _held_u(ref: dict, here: dict, key, rank: dict | None = None) -> float:
    """``u`` here of a line known only at ``ref``: same fraction between its neighbours there.

    ``rank`` is the lines' order round the ring at ``ref``. It tells which of
    several lines on one point is the neighbour: they may part here.
    """
    u = ref[key]
    shared = {k: v for k, v in ref.items() if k != key and k in here}
    if rank is None:
        below = [(v, k) for k, v in shared.items() if v <= u]
        above = [(v, k) for k, v in shared.items() if v > u]
        # By position alone: two neighbours at one ``u`` have keys of different kinds,
        # which do not compare (BG-140).
        lo_u, lo_k = max(below, key=lambda p: p[0]) if below else (0.0, None)
        hi_u, hi_k = min(above, key=lambda p: p[0]) if above else (1.0, None)
    else:
        lo_k = max((k for k in shared if rank[k] < rank[key]), key=rank.__getitem__, default=None)
        hi_k = min((k for k in shared if rank[k] > rank[key]), key=rank.__getitem__, default=None)
        lo_u = 0.0 if lo_k is None else shared[lo_k]
        hi_u = 1.0 if hi_k is None else shared[hi_k]
    frac = (u - lo_u) / (hi_u - lo_u) if hi_u > lo_u else 0.0
    lo_here = here[lo_k] if lo_k is not None else 0.0
    hi_here = here[hi_k] if hi_k is not None else 1.0
    if hi_here < lo_here:  # the upper neighbour is the ring start, reached going round
        hi_here += 1.0
    # On its upper neighbour it is there exactly: a rounding error would part them.
    v = hi_here if frac == 1.0 else lo_here + frac * (hi_here - lo_here)
    # Not :func:`_wrap`: a held line just short of the ring end would snap onto
    # the ring start, at the other end of the ring from its neighbours.
    return v if v < 1.0 else v - 1.0


#: The least distance, in local edges, a held line keeps from its neighbours
#: where the gap between the lines that are there has room for it.
_HELD_CLEAR = 0.5


def _space_held_lines(ring_breaks: list, held: Sequence[frozenset], loops: Sequence[Any],
                      closure_at: Sequence[frozenset], z_list: Sequence[float]) -> None:
    """Move held lines clear of their neighbours, in place (decision 0052, rule 1).

    A held line keeps the fraction of the gap it had where its member ended
    (:func:`_held_u`); a web that ends as it nears another line leaves its foot
    held a hair from that line for the rest of the span, a strip no wider than
    the hair. A held line marks no feature, so each run of them between two
    lines that are there is spread to stand at least :data:`_HELD_CLEAR` local
    edges from its neighbours, or evenly where the gap is too short for that.
    The move grows along the span no faster than :data:`LEAN` metres across per
    metre of span (R9.41), from nothing where the line's member ended: spread at
    once, the columns of a short bay beside a web's end would lean across it. A
    held line on another (within the meeting tolerance) stays on it, and the
    trailing-edge closure's own lines (``closure_at``: its segments at each
    station) are left where the closure put them.
    """
    n_st, n = len(ring_breaks), len(ring_breaks[0])
    move = np.zeros((n_st, n))  # metres round the loop, each line at each station
    runs: list = []  # (station, the line that is there before a run of held ones, the one after)
    for j, b in enumerate(ring_breaks):
        lp = loops[j]
        fixed = [k[0] not in held[j] for k in b]
        for k in range(n - 1):
            if k in closure_at[j] or b[k + 1][1] - b[k][1] <= _U_TOL:
                # A closure segment's lines and lines that meet stay as they are.
                fixed[k] = fixed[k + 1] = True
        w = [float(np.interp(u, lp.u, lp.w)) for _key, u in b]
        there = [k for k in range(n) if fixed[k]]
        for i, e in zip(there, there[1:]):
            if e - i < 2:
                continue
            runs.append((j, i, e))
            clear = min(_HELD_CLEAR, (w[e] - w[i]) / (e - i))
            for m in range(i + 1, e):
                w[m] = max(w[m], w[m - 1] + clear)
            for m in range(e - 1, i, -1):
                w[m] = min(w[m], w[m + 1] - clear)
                move[j, m] = (float(np.interp(w[m], lp.w, lp.u)) - b[m][1]) * lp.length
    # The largest moves either way that stay under the wanted ones and grow no faster than LEAN.
    reach = LEAN * np.diff(np.asarray(z_list, float))[:, None]
    ahead, back = np.maximum(move, 0.0), np.maximum(-move, 0.0)
    for part in (ahead, back):
        for j in range(1, n_st):
            part[j] = np.minimum(part[j], part[j - 1] + reach[j - 1])
        for j in range(n_st - 2, -1, -1):
            part[j] = np.minimum(part[j], part[j + 1] + reach[j])
    move = ahead - back
    for j, i, e in runs:
        b = ring_breaks[j]
        u = np.array([at for _key, at in b[i:e + 1]])
        gap = float(np.diff(u).min())  # lines keep their order, no closer than the closest were
        u[1:-1] += move[j, i + 1:e] / loops[j].length
        for m in range(1, len(u) - 1):
            u[m] = max(u[m], u[m - 1] + gap)
        for m in range(len(u) - 2, 0, -1):
            u[m] = min(u[m], u[m + 1] - gap)
        for m in range(i + 1, e):
            b[m] = (b[m][0], float(u[m - i]))


def _meet_close_lines(ring_breaks: list, held: Sequence[frozenset], loops: Sequence[Any],
                      collapsed: Sequence[frozenset], z_list: Sequence[float], e: float,
                      edges_on: Mapping = MappingProxyType({}), placed: Sequence[Mapping] = (),
                      reach: float = math.inf, closing: frozenset = frozenset()) -> None:
    """Neighbouring lines within ``e`` local edges of each other at a station meet there (decision 0052, rule 1).

    A strip between two lines that narrows to nothing along the span (a cap
    edge that runs onto a web foot, a boundary that runs into the trailing
    edge) would be a column of slivers from where it is thinner than ``e``
    edges. At each such station the line that marks less takes the other's
    place, in place in ``ring_breaks``: a held line before a band edge, a band
    edge before a partition boundary, a partition boundary before a web foot;
    web feet, the ring's ends and the lines of a shut closure stay. The two
    edges of one band (``edges_on``: the band edges that stand on a line) keep
    the band's own width, however narrow, unless the band closes to nothing
    somewhere (``closing``), and no band edge goes further than ``reach`` metres
    from its own place (``placed``). The two then share a node and
    the strip ends in one triangle in the bay where they part (the
    maintainer's decision of 22 Dec 2026). One ``clamp`` event per pair gives
    the span and the largest move in metres.
    """
    met: dict = {}

    def local_edge(j: int, u: float) -> float:
        """The edge in metres the sizing rule asks for at ``u`` of station ``j``."""
        lp = loops[j]
        i = int(np.clip(np.searchsorted(lp.u, u), 1, len(lp.u) - 1))
        return float((lp.u[i] - lp.u[i - 1]) * lp.length / max(lp.w[i] - lp.w[i - 1], 1e-300))

    def edges_of(key) -> set:
        """The band edges on line ``key``, itself included."""
        return ({key} if key[0] == "band" else set()) | edges_on.get(key, set())

    for j, b in enumerate(ring_breaks):
        lp = loops[j]

        def rank(k: int) -> int:
            key = b[k][0]
            if key[0] == "end" or k in collapsed[j] or k - 1 in collapsed[j]:
                return 0
            if key in held[j]:
                return 4
            return {"band": 3, "partition_boundary": 2, "junction": 1}.get(key[0], 0)

        def bands_at(k: int) -> set:
            """The bands with an edge at line ``k``'s place."""
            return {edge[1] for key, u in b if abs(u - b[k][1]) <= _U_TOL and key not in held[j] for edge in edges_of(key)}

        def too_far(k: int, u: float) -> bool:
            """Whether a band edge on line ``k`` would stand further than ``reach`` from its own place at ``u``."""
            return any(abs(placed[j][edge] - u) * float(lp.length) > reach
                       for edge in edges_of(b[k][0]) if edge in placed[j])

        w = [float(np.interp(u, lp.u, lp.w)) for _key, u in b]
        # Where the ring starts inside a partition (the closure, about the
        # trailing-edge vertex) its start marks nothing: the strip either side of
        # it is one strip, as wide as from the last line before it to the first after.
        # A line that meets the start marks it from then on.
        across = None
        if lp.seam is not None:
            inside = [v for (_key, u), v in zip(b, w) if _U_TOL < u < 1.0 - _U_TOL]
            across = (min(inside) - w[0]) + (w[-1] - max(inside)) if inside else None
        for k in list(range(len(b) - 1)) * 2:
            gap = w[k + 1] - w[k]
            if across is not None and (b[k][1] <= _U_TOL or b[k + 1][1] >= 1.0 - _U_TOL):
                gap = across
            ra, rb = rank(k), rank(k + 1)
            if j and max(ra, rb) == 4 and gap < 2.0 * e:
                # A bay's elements are asked for the edge of its root row, so a strip beside a
                # held line is measured in that edge too where it is the longer (BG-167).
                at = 0.5 * (ring_breaks[j - 1][k][1] + ring_breaks[j - 1][k + 1][1])
                gap = min(gap, gap * local_edge(j, 0.5 * (b[k][1] + b[k + 1][1])) / local_edge(j - 1, at))
            if b[k + 1][1] - b[k][1] <= _U_TOL or gap >= e:
                continue
            if max(ra, rb) < 2 or (bands_at(k) & bands_at(k + 1)) - closing:
                continue
            mover, onto = (k + 1, k) if rb >= ra else (k, k + 1)
            if (b[onto][0][0] == "end" and b[mover][0][0] == "partition_boundary"
                    and CLOSURE_NAME in b[mover][0][1][0] and b[mover][0] not in held[j]):
                continue  # the closure keeps its extent until the bond takes over (decision 0030)
            group = [mover]
            while mover == k and group[-1] > 0 and b[group[-1]][1] - b[group[-1] - 1][1] <= _U_TOL:
                group.append(group[-1] - 1)  # the lines it already stands on go with it
            if any(rank(i) < 2 for i in group[1:]):
                continue  # or it stays on one of them that does not move
            if any(too_far(i, b[onto][1]) for i in group):
                continue
            for i in group:
                moved = abs(b[i][1] - b[onto][1]) * float(lp.length)
                met.setdefault((b[i][0], b[onto][0]), []).append((float(z_list[j]), moved))
                b[i] = (b[i][0], b[onto][1])
                w[i] = w[onto]
            if b[onto][1] <= _U_TOL or b[onto][1] >= 1.0 - _U_TOL:
                across = None
    for (mover, onto), hits in met.items():
        zs = [z for z, _d in hits]
        emit_event("clamp", "mesh.shell.partition_mesh",
                   f"mesh line {mover!r} meets {onto!r} at {len(zs)} stations from z = {min(zs):.6g} to {max(zs):.6g} m",
                   line=repr(mover), onto=repr(onto), stations=len(zs), z_first=min(zs), z_last=max(zs),
                   distance=max(d for _z, d in hits), meeting=True)


def _edges_on_lines(alias: Mapping) -> dict:
    """``{line: edges}``: the band edges :func:`_merge_close_lines` stood on each line."""
    out: dict = {}
    for edge, line in alias.items():
        out.setdefault(line, set()).add(edge)
    return out


def _closing_bands(bands: Sequence[Any], z_list: Sequence[float]) -> frozenset:
    """Names of the bands whose two edges meet at some station of their span window."""
    return frozenset(s.name for s in bands if any(t1 - t0 <= _T_TOL for t0, t1 in (_band_t(s, z) for z in z_list)))


def _ring_breaks(at: dict, held: frozenset = frozenset(), order: dict | None = None,
                 apart: Any = None, j: int = 0) -> list:
    """``[(key, u)]`` round the ring from ``("end", 0)`` to ``("end", 1)``.

    A real line within :data:`_U_TOL` of the ring start sits on it (a held
    line keeps its place between its neighbours). Lines at the same ``u`` keep
    their places in ``order`` (a neighbouring station's ring, so two lines
    that run onto each other keep the order they had apart, BG-097), else
    sort by key.
    """
    place = {}
    for key, u in at.items():
        u = float(u)
        place[key] = 0.0 if key not in held and (u <= _U_TOL or u >= 1.0 - _U_TOL) else u
    items = [(key, place[key]) for key in _ring_order(place, order or {}, apart, j)]
    return [(("end", 0), 0.0)] + items + [(("end", 1), 1.0)]


def _stable_ring_breaks(lines: list[dict], held: list[frozenset], real: Sequence[dict] = ()) -> list:
    """:func:`_ring_breaks` at every station, ties ordered as at the nearest station where they part.

    A forward pass carries each station's order to the next; a backward pass
    then carries it inwards, so lines that meet at the root and part further
    out take the order they part in. ``real`` is the stations' lines that are not held.
    """
    n = len(lines)
    known = _apart(real)

    def ring(j: int, by: int | None = None) -> list:
        rank = {} if by is None else {k: i for i, (k, _) in enumerate(rings[by])}
        return _ring_breaks(lines[j], held[j], rank, known, j)

    rings: list = []
    rings.append(ring(0))
    for j in range(1, n):
        rings.append(ring(j, j - 1))
    for j in range(n - 2, -1, -1):
        rings[j] = ring(j, j + 1)
    return rings


#: How fast the local edge may grow along a run, per metre of arc (graded sizing).
_GRADING = GRADING


def _grade_edges_along_span(loops: Sequence[Any], z_list: Sequence[float], n: int = 721) -> None:
    """Grade each station's edge measure along the span as it is graded round the section (BG-236).

    The edge a station asks for at ring ``u`` is at most a neighbouring
    station's there plus :data:`_GRADING` per metre of span, so a refinement
    that one station has and the next has not (a corner whose curvature falls
    below the sagitta rule's floor between two rows) fades over the rows beside
    it and no bay takes the whole change of spacing.
    """
    u = np.linspace(0.0, 1.0, n)
    own = [lp.edge_at(u) for lp in loops]
    edge = [e.copy() for e in own]
    for j in range(1, len(loops)):
        edge[j] = np.minimum(edge[j], edge[j - 1] + _GRADING * (z_list[j] - z_list[j - 1]))
    for j in range(len(loops) - 2, -1, -1):
        edge[j] = np.minimum(edge[j], edge[j + 1] + _GRADING * (z_list[j + 1] - z_list[j]))
    for lp, e0, e1 in zip(loops, own, edge):
        if np.any(e1 < e0 * (1.0 - 1e-6)):
            lp.cap_along_span(u, e1)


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


def _edge_measure(pts: np.ndarray, h: float, chord: float | None, cap=None,
                  stub: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """``(t, W)`` at the run's points: ``W(t)`` is how many edges fit from the start to ``t``.

    The local edge is ``h``, or on the skin (``chord`` given) the sagitta edge
    ``sqrt(8 EPS_OVER_C c / kappa)`` where that is shorter, the same rule as the
    ruled-strip mesher's region counts. It is graded so it grows by at most
    :data:`_GRADING` per metre of arc, which spreads the leading-edge refinement
    smoothly into the flatter skin. ``cap``, if given, maps arc length from
    the run start (metres) to a further edge cap (junction refinement), already
    graded. ``stub`` is that of :func:`graded_edge`. Equal steps in ``W`` give the
    node spacing.
    """
    pts = np.asarray(pts, float)
    tt = run_t(pts)
    seg = np.linalg.norm(np.diff(pts[:, :2], axis=0), axis=1)
    length = float(seg.sum())
    if length <= 0.0 or len(pts) < 2:
        return np.array([0.0, 1.0]), np.array([0.0, 0.0])
    edge = graded_edge(pts, h, chord, stub)
    if cap is not None:
        s_at = np.concatenate([[0.0], np.cumsum(seg)])
        edge = np.minimum(edge, np.asarray(cap(s_at), float))
    density = 1.0 / edge  # edges per metre
    w = np.concatenate([[0.0], np.cumsum(0.5 * (density[1:] + density[:-1]) * seg)])
    return tt, w


def _strip_width(ts: np.ndarray | None) -> float:
    """Width in ring ``u`` of a segment whose nodes stand at ``ts``; 0 for a segment with no nodes."""
    return float(ts[-1] - ts[0]) if ts is not None else 0.0


def _ts_between(tt: np.ndarray, w: np.ndarray, t0: float, t1: float, n: int) -> np.ndarray:
    """``n + 1`` run parameters from ``t0`` to ``t1`` at equal steps of the edge measure."""
    w0, w1 = float(np.interp(t0, tt, w)), float(np.interp(t1, tt, w))
    if not w1 > w0:
        return np.linspace(t0, t1, n + 1)
    ts = np.interp(np.linspace(w0, w1, n + 1), w, tt)
    ts[0], ts[-1] = t0, t1
    return ts


def _chord_height(curve, points: np.ndarray, ts: np.ndarray) -> float:
    """Largest distance from the ring's smooth curve to the middles of the chords between the nodes at ``ts``."""
    mids = np.atleast_2d(curve.at_fraction(0.5 * (ts[:-1] + ts[1:])))
    ends = np.array([run_point_at(points, float(t))[:2] for t in ts])
    return float(np.linalg.norm(mids - 0.5 * (ends[:-1] + ends[1:]), axis=1).max())


#: How many columns more than its edge measure asks a segment may take to hold the chordal tolerance.
_SAGITTA_EXTRA = 4


#: A span bay may be this many times the station's mean skin edge (as the ruled mesher).
_SPAN_OVER_EDGE = 1.25


def _stub(geo) -> float:
    """The longest end piece of a skin that stands for a blunt face lower than its closing wall may be, in metres.

    With ``trailing_edge="medial"`` a face lower than two plies has no closing
    wall (decision 0030, amendment 1) and each skin runs on over its half.
    """
    return structural_min_thickness(geo) if getattr(geo, "trailing_edge", None) == "medial" else 0.0


def _typical_loop_edge(graph, h: float, chord: float, stub: float = 0.0) -> float:
    """The graded edge that half the skin loop's length is at least as long as, at one station.

    The median of the local edge over the loop's arc length. The mean (loop
    length over its edge measure) is pulled down by the many short edges of a
    tight nose, which hold little of the loop.
    """
    edges: list[np.ndarray] = []
    lengths: list[np.ndarray] = []
    for run in graph.loop:
        pts = np.asarray(run.points, float)
        if len(pts) < 2:
            continue
        edge = graded_edge(pts, h, chord, stub)
        edges.append(0.5 * (edge[1:] + edge[:-1]))
        lengths.append(np.linalg.norm(np.diff(pts[:, :2], axis=0), axis=1))
    if not edges:
        return float(h)
    edge, length = np.concatenate(edges), np.concatenate(lengths)
    order = np.argsort(edge)
    share = np.cumsum(length[order])
    if not share[-1] > 0.0:
        return float(h)
    return float(edge[order][int(np.searchsorted(share, 0.5 * share[-1]))])


def _grade_span(geo, z_list: list[float], graphs: list, h: float) -> tuple[list[float], list]:
    """Split span bays longer than :data:`_SPAN_OVER_EDGE` times the skin edge at either end.

    Curvature sizing shortens the skin edges near the nose; without this the
    quads there would be long in span and short across it. One pass, evenly,
    and never into steps under ``h / 2``.
    """
    mean = [_typical_loop_edge(g, h, float(geo.interpolate(z)[0]), _stub(geo)) for z, g in zip(z_list, graphs)]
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
                   workers: int | None = None, counts: str = "width",
                   transitions: str = "quad") -> ShellMesh:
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
    counts:
        ``"width"`` (the default): each segment between two mesh lines has the
        column count its width needs at each station, with all-quad transitions
        between rows (decision 0052, rule 2). ``"span"``: one count along the
        whole span, the largest any station needs, so every station has the
        same columns and held lines stay at their fraction of the gap; the
        layered solid mesher builds on such a mesh. ``"solve"``: as ``"width"``,
        with each segment's counts along the span found together as the run of
        least cost (:func:`~implicit_geometry_kernel.mesh.shell.counts.solve_counts`,
        plan row SS7): about the same quality with a few per cent fewer elements.
    transitions:
        The elements that change a count between two rows (with
        ``counts="width"``). ``"quad"`` (the default): three wide edges face
        one narrow edge in four quads with two nodes inside the bay, so a
        count changes by two. ``"pentagon"``: two wide edges face one narrow
        edge in one five-sided element with no node inside the bay, so a count
        changes by one; such an element is a five-node entry of ``elements``
        on the skin or a web, its nodes in a quad's order (along the root row,
        back along the tip row), and a consumer needs a five-sided shell
        element or a split of its own to analyse it. One kind per mesh.

    Rib stations are added to ``zs``. Each rib face and the tip closure is
    split into cells by the webs; each cell is a triangle fill whose boundary
    nodes are the skin and web nodes of that station, so only interior nodes
    are new.

    Raises
    ------
    PartitionMeshError
        If the loop is open or branched, a web stops and starts again within three rows, or mesh
        lines round the loop would cross or meet at some stations only.
    """
    with ParallelCuts(geo, workers):
        return _partition_mesh(geo, h=h, zs=zs, sub_partitions=sub_partitions, polygon_size=polygon_size,
                               junction_refine=junction_refine, section_curve=section_curve,
                               section_rtol=section_rtol, section_sampling=section_sampling, counts=counts,
                               transitions=transitions)


def _loops_past_ends(geo, z_list: Sequence[float], h: float, chords: Sequence[float],
                     te_pts: np.ndarray) -> dict:
    """``{station: loop}`` of the skin loop just outboard of each row where an authored window ends.

    A web, a cap edge or a stringer is still there on the section at the end of its
    span window, so that row keeps its own section: its nodes, and the ending
    member's strip up to it. The bay that starts on the row has none of the member,
    and a skin element takes its partition from the row at its bay's root. For that
    bay alone the partitions are read a solve tolerance past the end, as for a web
    that leaves the section by itself (``web_events`` keeps the outboard cut).
    """
    tip = float(geo.stations[-1].z)
    ends = [w.z1 for w in (*geo.region_graph.webs, *geo.region_graph.anchors)]
    ends += [m.extent[1] for m in geo.stringers if m.extent is not None]
    side = DEFAULT_TOLERANCES.solve
    at_end = {round(float(z), 9) for z in ends if z is not None and float(z) + side < tip}
    out: dict = {}
    for j, z in enumerate(z_list):
        if round(z, 9) not in at_end:
            continue
        g = shell_graph_at(geo, z + side)
        flip = _flipped(g)
        names, seam = _seam_at_te(g, flip, _start_at_te(g, flip, _graph_signature(g)[0], np.asarray(te_pts[j], float)))
        out[j] = _station_loop(g, flip, names, float(h), chords[j], seam, _stub(geo))
    return out


def _shared_event_run(geo, name: str, z_row: float, side: float, reach: float):
    """The run of web ``name`` at the live end of its event, when that event shares the row ``z_row``.

    ``side`` is +1 where the web starts past the row and -1 where it ends before
    it. Only an event strictly inside the bay and within ``reach`` of the row is
    taken; any other end is found by the cut a hair inside the span.
    """
    change = "seed" if side > 0 else "termination"
    for event in _web_events(geo):
        if event.feature != name or event.change != change or event.bracket is None:
            continue
        live = event.bracket[1] if side > 0 else event.bracket[0]
        if not 0.0 < side * (live - z_row) <= reach:
            continue
        graph = shell_graph_at(geo, live)
        return next((w for w in (*graph.webs, *graph.branches) if w.name == name), None)
    return None


def _partition_mesh(geo, *, h: float, zs: Sequence[float] | None, sub_partitions: Sequence[Any],
                    polygon_size: float | None, junction_refine: float | None, section_curve: str,
                    section_rtol: float, section_sampling: str, counts: str = "width",
                    transitions: str = "quad") -> ShellMesh:
    """:func:`partition_mesh` itself, with any worker pool already running."""
    if counts not in ("width", "solve", "span"):
        raise ValueError(f'counts must be "width", "solve" or "span", got {counts!r}')
    if transitions not in _TRANSITIONS:
        raise ValueError(f"transitions must be one of {tuple(_TRANSITIONS)}, got {transitions!r}")
    follow = counts != "span"
    pattern, step = _TRANSITIONS[transitions]
    if not float(h) > 0.0:
        raise ValueError("element size h must be positive")
    if junction_refine is not None and not 0.0 < float(junction_refine) <= 1.0:
        raise ValueError(f"junction_refine must be in (0, 1], got {junction_refine!r}")
    if section_curve not in SECTION_CURVES:
        raise ValueError(f"section_curve must be one of {SECTION_CURVES}, got {section_curve!r}")
    if section_sampling not in ("raise", "flag"):
        raise ValueError(f'section_sampling must be "raise" or "flag", got {section_sampling!r}')
    smooth = section_curve == "spline"
    z_list = [float(z) for z in (zs if zs is not None else _rows_with_windows(geo, float(h), sub_partitions))]
    if zs is None:
        # Span sagitta (R9.15), as the ruled mesher: split a bay whose leading or
        # trailing edge bows past the chord-height budget, so a smooth (PCHIP)
        # planform or aerofoil is sampled finely enough along the span.
        z_list = [float(z) for z in _freeze_sagitta(geo, z_list, float(h), None)[0]]
    for m in getattr(geo, "transverse", ()) or ():
        if min(z_list) - 1e-9 <= float(m.z) <= max(z_list) + 1e-9:
            z_list.append(float(m.z))
    # A band's span window ends are mesh stations, so its step is a row of edges.
    # Ends closer than e h to a row, or to each other, stand on one row (BG-216).
    z_list = sorted({round(z, 9): z for z in z_list}.values())
    z_list, window_rows = _window_rows(z_list, sub_partitions, lambda z: float(h))
    if len(z_list) < 2:
        raise ValueError("the partition mesher needs at least two stations")
    prefetch_shell_graphs(geo, z_list)
    graphs = [shell_graph_at(geo, z) for z in z_list]
    if zs is None:
        z_list, graphs = _grade_span(geo, z_list, graphs, float(h))
    # Metric band edges (decision 0031) become t laws through these stations.
    sub_partitions = resolve_insets(sub_partitions, geo, z_list, graphs=graphs)
    # Bands whose t edges are mesh lines; a layer extent with mesh_lines="span"
    # keeps its stations but no lines (its elements carry a covered share).
    line_bands = [s for s in sub_partitions if getattr(s, "mesh_lines", "all") == "all"]
    line_rows = {id(s): w for s, w in zip(sub_partitions, window_rows)}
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
    names_at, seams = [], []
    for j, g in enumerate(graphs):
        names, seam = _seam_at_te(g, flips[j], _start_at_te(g, flips[j], chains[j], np.asarray(te_pts[j], float)))
        names_at.append(names)
        seams.append(seam)
    loop_names = sorted({n for c in chains for n in c})
    loops = [_station_loop(g, flips[j], names_at[j], float(h), chords[j], seams[j], _stub(geo)) for j, g in enumerate(graphs)]
    past_ends = _loops_past_ends(geo, z_list, float(h), chords, te_pts)

    # Webs may start or stop inside the span. Each web's stations must be one
    # unbroken run. A web that ends on a station (a birth or death anchor) is
    # taken from the section a hair inside its span there, so its strip reaches
    # that station.
    # Stringers (graph branches) are meshed as webs with one foot: a strip from
    # their foot line to a free edge, surface ``"stringer"``.
    web_names = sorted({w.name for g in graphs for w in (*g.webs, *g.branches)})
    kind_of = {b.name: BOND_NAME if b.name == BOND_NAME else "stringer" for g in graphs for b in g.branches}
    web_src: dict = {}  # (station, web) -> (run, skeleton, or None for a run from just inside the span)
    for j, g in enumerate(graphs):
        for w in (*g.webs, *g.branches):
            web_src[(j, w.name)] = (w, skeletons[j])
    for name in web_names:
        # A web that leaves the section and returns (a blade that narrows and widens
        # again) has one run of stations each time, and each run is a strip (BG-149).
        found = _station_runs(web_src, name, n_st)
        for before, after in zip(found, found[1:]):
            # Each run reaches one row further (below); a row with no web must be left between them.
            if after[0] - before[-1] < 4:
                raise PartitionMeshError(
                    f"web {name!r} stops and starts again within three rows at z={z_list[before[-1]]:g}; "
                    "the partition mesher needs a row without the web between its two runs"
                )
        for j, side in [(js[0] - 1, 1.0) for js in found] + [(js[-1] + 1, -1.0) for js in found]:
            if not 0 <= j < n_st:
                continue
            # A found web end is good to about 1e-5 of the span, so look a
            # little further in, up to a thousandth of the bay.
            bay = abs(z_list[j + int(side)] - z_list[j])
            # An event that shares this row (decision 0052, rule 3) is up to
            # ``mesh_line * h`` inside the bay: take the web from the event's own
            # verified live cut, so its strip reaches the shared row.
            shared = _shared_event_run(geo, name, z_list[j], side, DEFAULT_TOLERANCES.mesh_line * float(h))
            if shared is not None:
                web_src[(j, name)] = (shared, None)
                continue
            for k in range(7, 2, -1):
                try:
                    gd = shell_graph_at(geo, z_list[j] + side * bay * 10.0 ** -k)
                except Exception as exc:  # noqa: BLE001 - a cut that fails there (BG-062): try nearer, else stop
                    from implicit_geometry_kernel.provenance import emit_event
                    emit_event("fallback", "mesh.shell.partition_mesh", "a cut near the junction failed; trying nearer", error=str(exc))
                    continue
                run = next((w for w in (*gd.webs, *gd.branches) if w.name == name), None)
                if run is not None:
                    web_src[(j, name)] = (run, None)
                    break
    # A member found at one station only (the trailing-edge bond on the tip
    # station alone, decision 0030) has no bay to mesh: leave it out.
    for name in list(web_names):
        for js in _station_runs(web_src, name, n_st):
            if len(js) < 2:
                web_src.pop((js[0], name), None)
        if not any((j, name) in web_src for j in range(n_st)):
            web_names.remove(name)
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
    foot_real = [{("junction", w, end): u for (jj, w, end), u in feet.items() if jj == j} for j in range(n_st)]
    foot_lines = _hold_absent(foot_real)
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
    if follow:
        # With one count along the span the measure stays each station's own,
        # which the layered solid's columns are built on.
        _grade_edges_along_span(loops, z_list)
    # A held foot stands on the side of a boundary it starts on, so the boundary is one line (BG-247).
    foot_lines, bounds = settle_held_feet(lambda at: _track_boundaries(loops, feet, at, z_list), feet, foot_lines,
                                          [lp.length for lp in loops], z_list)
    on_feet = _ends_on_feet(loops, feet, foot_lines, bounds, z_list) if follow else [{} for _ in loops]
    real: list[dict] = []
    hints: list[dict] = []
    for j, lp in enumerate(loops):
        at: dict = dict(foot_real[j])
        hint: dict = {}
        at.update(bounds[j])
        zj = z_list[j]
        for s in line_bands:
            window = line_rows[id(s)]
            in_window = window is None or window[0] - 1e-9 <= zj <= window[1] + 1e-9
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
    ring_m = [max(lp.length, 1e-300) for lp in loops]
    close = [DEFAULT_TOLERANCES.mesh_line * float(h) / m for m in ring_m]
    drawn = [max(e, _CROSS_CHORD * c / m) for e, c, m in zip(close, chords, ring_m)]
    real, hints = _split_crossing_edges(real, hints, foot_lines, drawn)
    placed = [dict(at) for at in real]  # each line's own place, before any stands on another
    # Lines closer than ``e h`` stand on one point (decision 0052, rule 1): the
    # partition boundaries first, then the band edges on the places those took.
    real = _snap_close_lines(real, close, ring_m, z_list, foot_lines)
    real, line_alias = _merge_close_lines(real, close, drawn, ring_m, z_list)
    # A line whose feature is absent at a station (a web that has ended, a
    # partition that has vanished) is held between the same two neighbouring
    # lines, at the same fraction of the gap, as at the nearest station with
    # the feature; so it moves with the loop and never crosses its neighbours.
    # A line that stands on another where it is real goes with that one, not to its own old place.
    onto = {k for at, own in zip(real, placed) for k, u in at.items() if u != own.get(k, u)}
    on_feet = [{k: u for k, u in stood.items() if k not in onto or u in at.values()} for stood, at in zip(on_feet, foot_lines)]
    known = [{**foot_lines[j], **stood, **at} for j, (stood, at) in enumerate(zip(on_feet, real))]
    lines = _hold_among_feet(known, foot_lines, hints)
    held = [frozenset(lines[j]) - frozenset(foot_real[j]) - frozenset(real[j]) for j in range(n_st)]
    ring_breaks = _stable_ring_breaks(lines, held, known)
    keys0 = [k for k, _ in ring_breaks[0]]
    for j in range(1, n_st):
        keys = [k for k, _ in ring_breaks[j]]
        if keys != keys0:
            prev = [k for k, _ in ring_breaks[j - 1]]
            moved = [(a, b) for a, b in zip(prev, keys) if a != b][:2]
            raise PartitionMeshError(
                f"the skin loop's mesh lines change order or number at z={z_list[j]:g}"
                + (f" (from z={z_list[j - 1]:g}: {moved[0][0]} and {moved[0][1]} swap)" if moved else "")
            )
    # Trailing-edge closure (decision 0030): at a station without one, the
    # closure's segments shut onto the ring's trailing-edge vertex, so its
    # lines share one node there and the changeover bay is a row of triangles.
    closure_ks, collapsed, covered = _collapse_closure(graphs, loops, names_at, ring_breaks, z_list, held)
    # A closure segment is the closure's at a station where the closure covers it or is shut on it.
    closure_at = [covered[j] | collapsed[j] for j in range(n_st)]
    if follow:
        # With one count along the span the lines stay where decision 0018 held them,
        # which the layered solid's columns are built on.
        _space_held_lines(ring_breaks, held, loops, closure_at, z_list)
        _meet_close_lines(ring_breaks, held, loops, collapsed, z_list, DEFAULT_TOLERANCES.mesh_line,
                          _edges_on_lines(line_alias), placed, DEFAULT_TOLERANCES.mesh_line * float(h),
                          _closing_bands(line_bands, z_list))
    # Lines that meet (two feet on one point, or a foot on the ring start) share
    # a node; they must meet at every station where both are real or at none.
    # A held line follows that choice: squeezed between converging neighbours it
    # may come within the tolerance of one without meeting it.
    # Two lines that meet at some stations and part at others (a layer edge
    # that runs onto another and stays there, BG-097) zip: their segment takes
    # its own count at each station, none where they meet, and the bay between
    # is a row of triangles, as for the trailing-edge closure.
    n_ring = len(keys0) - 1
    shut = [False] * n_ring
    zip_ks: set = set()
    for k in range(n_ring):
        seen = None
        for j in range(n_st):
            a, b = ring_breaks[j][k], ring_breaks[j][k + 1]
            here = b[1] - a[1] <= _U_TOL
            if k in collapsed[j] or (not follow and (a[0] in held[j] or b[0] in held[j])):
                continue
            if seen is not None and here != seen:
                zip_ks.add(k)
                break
            seen = here
        if k not in zip_ks:
            shut[k] = bool(seen) if seen is not None else ring_breaks[0][k + 1][1] - ring_breaks[0][k][1] <= _U_TOL
    own_count = set(closure_ks) | zip_ks
    ring_counts = [0 if shut[k] else 1 for k in range(n_ring)]
    # The closure's segments take their own count at each station, from their
    # length there (decision 0030): a root cylinder's aft arc is many elements,
    # the face near the changeover one. Where the count drops, the bay has a
    # triangle per edge dropped; where the closure is absent, none.
    seg_counts = [[0] * n_ring for _ in range(n_st)]
    seg_most = [[0] * n_ring for _ in range(n_st)]  # the largest count a station may take (_COUNT_SLACK)
    seg_least = [[0] * n_ring for _ in range(n_st)]  # the smallest, where parity would pass the largest
    seg_width = [[0.0] * n_ring for _ in range(n_st)]  # width in edges of the size asked for
    seg_len = [[0.0] * n_ring for _ in range(n_st)]  # width in metres
    bays = [z_list[j + 1] - z_list[j] for j in range(n_st - 1)]
    rib_z = {round(float(m.z), 9) for m in getattr(geo, "transverse", ()) or ()}
    rib_rows = {j for j, z in enumerate(z_list) if round(z, 9) in rib_z}

    def along(need: list[int], most: list[int] | None, width: list[float], length: list[float], j0: int,
              least: list[int] | None = None) -> list[int]:
        """Counts of one segment over a run of stations from ``j0``: solved together, else by the segment rule."""
        if counts == "solve":
            got = solve_counts(need, width, length, bays[j0:j0 + len(need) - 1], step, {r - j0 for r in rib_rows})
            if got is not None:
                return got
            emit_event("fallback", "mesh.shell.partition_mesh",
                       "no run of counts satisfies the bounds; the per-segment rule is used", station=j0)
        got = _follow_width(need, most, step, least)
        got = _change_before_sliver(got, width) if step == 2 else got
        return _change_in_long_bays(got, length, bays[j0:j0 + len(need) - 1], step)
    ring_curves: dict = {}  # station -> the ring as a smooth curve, for the chord height of a count
    for j, lp in enumerate(loops):
        b = ring_breaks[j]
        for k in range(n_ring):
            if shut[k] or k in collapsed[j]:
                continue
            span = float(np.interp(b[k + 1][1], lp.u, lp.w) - np.interp(b[k][1], lp.u, lp.w))
            seg_width[j][k], seg_len[j][k] = span, float(b[k + 1][1] - b[k][1]) * lp.length
            n_seg = _columns(span)
            n_most = _columns(span * (1.0 + _COUNT_SLACK)) - n_seg
            seg_least[j][k] = _columns(span / (1.0 + _COUNT_SLACK))
            sized = span > 0.0 and (b[k + 1][1] - b[k][1]) * lp.length < span * float(h) * (1.0 - 1e-6)
            if follow and sized and n_seg >= 1 and b[k + 1][1] - b[k][1] > _U_TOL:
                # Only where the local edge is shorter than h, so the sagitta governs.
                # The sagitta edge is sized by the curvature at a point (R9.4); where the
                # curvature changes along an edge the chord can stand further off than
                # the tolerance, so the count is checked against the ring itself. With
                # one count along the span the finest station's count hid the difference.
                budget = EPS_OVER_C * chords[j] * (1.0 + _CHORD_MARGIN)
                if j not in ring_curves:
                    ring_curves[j] = ring_curve(lp.points)
                for _ in range(_SAGITTA_EXTRA):
                    ts = _ts_between(lp.u, lp.w, b[k][1], b[k + 1][1], n_seg)
                    if _chord_height(ring_curves[j], lp.points, ts) <= budget:
                        break
                    n_seg += 1
            if k in closure_ks and k not in zip_ks:
                seg_counts[j][k] = max(n_seg, 1)
                seg_most[j][k] = max(n_seg, 1) + n_most
            elif k in zip_ks:
                seg_counts[j][k] = 0 if b[k + 1][1] - b[k][1] <= _U_TOL else max(n_seg, 1)
                seg_most[j][k] = seg_counts[j][k] + (n_most if seg_counts[j][k] else 0)
            else:
                ring_counts[k] = max(ring_counts[k], n_seg)
                seg_counts[j][k] = max(n_seg, 1)
                seg_most[j][k] = max(n_seg, 1) + n_most
    # A coarse h must still leave a closed loop that a rib or the tip closure
    # can fill (decision 0007): at least _MIN_LOOP_EDGES edges round the loop,
    # added one at a time to the longest-per-edge segment.
    while sum(ring_counts[k] for k in range(n_ring) if k not in own_count) < _MIN_LOOP_EDGES:
        b, length = ring_breaks[0], loops[0].length
        k_best = max((k for k in range(n_ring) if ring_counts[k] > 0 and k not in own_count),
                     key=lambda k: (b[k + 1][1] - b[k][1]) * length / ring_counts[k])
        ring_counts[k_best] += 1
    grew = [ring_counts[k] - max(seg_counts[j][k] for j in range(n_st)) if k not in own_count else 0
            for k in range(n_ring)]
    for k in range(n_ring):
        if shut[k]:
            continue
        if k in own_count:
            # Two lines that meet along part of the span, or a segment the
            # closure covers at some stations only: where the segment is open
            # skin its count follows the width like any other, one parity per
            # such run, and it ends in triangles only where the lines meet or
            # the closure takes it. A row the closure covers is part of the run
            # whether or not the segment shuts elsewhere along the span (BG-217).
            j = 0
            while follow and j < n_st:
                e = j
                while e < n_st and seg_counts[e][k] > 0 and (k not in closure_at[e] or k in covered[e]):
                    e += 1
                # A run the closure covers throughout keeps the closure's own counts (decision 0030).
                if e > j and not all(k in closure_at[i] for i in range(j, e)):
                    for i, n in enumerate(along([seg_counts[i][k] for i in range(j, e)],
                                                [max(seg_most[i][k], seg_counts[i][k]) for i in range(j, e)],
                                                [seg_width[i][k] for i in range(j, e)],
                                                [seg_len[i][k] for i in range(j, e)], j,
                                                [seg_least[i][k] for i in range(j, e)])):
                        seg_counts[j + i][k] = n
                j = e + 1
            continue
        col = [seg_counts[j][k] for j in range(n_st)]
        col = (along(col, [seg_most[j][k] for j in range(n_st)], [seg_width[j][k] for j in range(n_st)],
                     [seg_len[j][k] for j in range(n_st)], 0) if follow else [max(col)] * n_st)
        for j in range(n_st):
            seg_counts[j][k] = col[j] + grew[k]

    # Mesh lines on each web: the same keys, in the same order, at every
    # station that has the web.
    breaks: dict = {}
    web_counts: dict = {}  # (station, web) -> column count of each of its segments
    measure: dict = {}  # (station, web) -> (t, W), the graded edge measure
    web_alias: dict = {}  # web -> {layer edge: the line it stands on}
    web_off: dict = {}  # (web, layer edge, station) -> metres from the edge's own place to that line
    for name in web_names:
        stations = [j for j in range(n_st) if (j, name) in web_src]
        per_station: dict = {}
        web_lines: list[dict] = []
        for j in stations:
            run, sk = web_src[(j, name)]
            if sk is not None:
                bp = _breakpoints(sk, run, line_bands, z=z_list[j])
            else:
                bp = {("band", s.name, k): t for s in line_bands if s.host == name
                      for k, t in enumerate(_band_t(s, z_list[j])) if _T_TOL < t < 1.0 - _T_TOL}
            web_lines.append({("end", 0): 0.0, **bp, ("end", 1): 1.0})
        # A layer edge close to the web's end or to another edge stands on it (R9.36).
        tall_m = [_run_length(web_src[(j, name)][0]) or 1.0 for j in stations]
        stood, web_alias[name] = _merge_close_lines(web_lines, [DEFAULT_TOLERANCES.mesh_line * float(h) / m for m in tall_m],
                                                    None, tall_m, [z_list[j] for j in stations])
        for j, drawn_at, at in zip(stations, web_lines, stood):
            per_station[j] = _segment_breaks({k: t for k, t in at.items() if k[0] != "end"})
            for key, root in web_alias[name].items():
                if key in drawn_at:
                    web_off[(name, key, j)] = (at[root] - drawn_at[key]) * tall_m[stations.index(j)]
        wkeys = [k for k, _ in per_station[stations[0]]]
        for j in stations[1:]:
            if [k for k, _ in per_station[j]] != wkeys:
                raise PartitionMeshError(f"web {name!r}: its mesh lines change order or number at z={z_list[j]:g}")
        need = {j: [1] * (len(wkeys) - 1) for j in stations}
        most = {j: [1] * (len(wkeys) - 1) for j in stations}
        wide = {j: [1.0] * (len(wkeys) - 1) for j in stations}
        tall = {j: [0.0] * (len(wkeys) - 1) for j in stations}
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
            for k in range(len(wkeys) - 1):
                span = float(np.interp(b[k + 1][1], tt, w) - np.interp(b[k][1], tt, w))
                need[j][k] = max(1, _columns(span))
                most[j][k] = max(1, _columns(span * (1.0 + _COUNT_SLACK)))
                wide[j][k] = span
                tall[j][k] = float(b[k + 1][1] - b[k][1]) * _run_length(web_src[(j, name)][0])
        breaks[name] = per_station
        for k in range(len(wkeys) - 1):
            # Counts follow the web's height as they follow a skin segment's width.
            col = [need[j][k] for j in stations]
            top = [most[j][k] for j in stations]
            for js in _station_runs(web_src, name, n_st):
                at_run = slice(stations.index(js[0]), stations.index(js[-1]) + 1)
                got = (along(col[at_run], top[at_run], [wide[j][k] for j in js], [tall[j][k] for j in js], js[0])
                       if follow else [max(col[at_run])] * len(js))
                for j, n in zip(js, got):
                    web_counts[(j, name)] = web_counts.get((j, name), []) + [n]

    # The topology is whole here: the block graph is built and checked before
    # any node is placed (structured-grid practice, plan row SS4b).
    block_members = [BlockMember(
        LOOP, tuple(range(n_st)), tuple(keys0),
        tuple(tuple(float(u) for _, u in ring_breaks[j]) for j in range(n_st)),
        tuple(tuple(key in held[j] for key in keys0) for j in range(n_st)),
        tuple(tuple(k in closure_at[j] for k in range(n_ring)) for j in range(n_st)),
        tuple(tuple(int(n) for n in seg_counts[j]) for j in range(n_st)))]
    for name, run_no, rows_of in ((name, r, js) for name in web_names
                                  for r, js in enumerate(_station_runs(web_src, name, n_st))):
        wlines = tuple(k for k, _ in breaks[name][rows_of[0]])
        block_members.append(BlockMember(
            name if run_no == 0 else f"{name}#{run_no + 1}", tuple(rows_of), wlines,
            tuple(tuple(float(t) for _, t in breaks[name][j]) for j in rows_of),
            tuple((False,) * len(wlines) for _ in rows_of),
            tuple((False,) * (len(wlines) - 1) for _ in rows_of),
            tuple(tuple(int(n) for n in web_counts[(j, name)]) for j in rows_of)))
    block_graph = BlockGraph(tuple(z_list), tuple(block_members), transitions, tuple(sorted(own_count)), follow)
    block_graph.check()

    nodes: list[np.ndarray] = []

    def new_node(p: np.ndarray) -> int:
        nodes.append(np.asarray(p, float))
        return len(nodes) - 1

    ids: dict = {}  # (station, "loop" or web) -> node ids; the loop ring is closed (last id is the first)
    ring_u: dict = {}  # station -> u of each ring node
    web_t: dict = {}  # (station, web) -> run fraction of each node of its row
    seg_start: dict = {}  # station -> index in the ring row of each segment's first node, and of the closing node
    skel: dict = {}  # key -> (kind, member, node per station, held per station)

    def mark(key, kind: str, member: str, j: int, nid: int, is_held: bool = False, offset: float = 0.0) -> None:
        line = skel.setdefault(key, (kind, member, [-1] * n_st, [False] * n_st, [0.0] * n_st))
        line[2][j] = int(nid)
        line[3][j] = bool(is_held)
        line[4][j] = float(offset)

    def shift(key, j: int, u: float) -> float:
        """Metres round the ring from a line's own place at station ``j`` to ``u``, 0 where it is not there."""
        du = u - placed[j][key] if key in placed[j] else 0.0
        return (du - round(du)) * loops[j].length
    # Where each skin node sits round its ring: equal steps of the station's
    # edge measure, then each strip's columns faired along every run of
    # stations that share its count (R9.34).
    ring_ts: dict = {}  # (station, segment) -> u of the segment's nodes, both ends included
    for j, lp in enumerate(loops):
        for k in range(n_ring):
            if seg_counts[j][k] > 0:
                ring_ts[(j, k)] = _ts_between(lp.u, lp.w, ring_breaks[j][k][1], ring_breaks[j][k + 1][1], seg_counts[j][k])
    for k in range(n_ring):
        j = 0
        while j < n_st:
            j1 = j
            while j1 < n_st and _strip_width(ring_ts.get((j1, k))) > 0.0:
                j1 += 1
            run = range(j, j1)
            faired = _fair_run([ring_ts[(i, k)] for i in run], [z_list[i] for i in run], [loops[i].length for i in run],
                               [follow and k not in closure_at[i] | closure_at[i + 1] for i in run[:-1]], step)
            for i, ts in zip(run, faired):
                ring_ts[(i, k)] = ts
            j = max(j1, j + 1)
    # A web's nodes likewise, each of its segments along every run of stations
    # where the web has the same segments.
    web_ts: dict = {}  # (station, web) -> per segment, t of its nodes, both ends included
    for (j, name), (tt, w) in measure.items():
        wb = breaks[name][j]
        web_ts[(j, name)] = [_ts_between(tt, w, wb[k][1], wb[k + 1][1], web_counts[(j, name)][k]) for k in range(len(wb) - 1)]
    for name in sorted({name for _j, name in web_ts}):
        has_web = sorted(j for j, n in web_ts if n == name)
        j = 0
        while j < len(has_web):
            j1 = j + 1
            while j1 < len(has_web) and has_web[j1] == has_web[j1 - 1] + 1 and len(web_ts[(has_web[j1], name)]) == len(web_ts[(has_web[j], name)]):
                j1 += 1
            run = has_web[j:j1]
            for k in range(len(web_ts[(run[0], name)])):
                if all(_strip_width(web_ts[(i, name)][k]) > 0.0 for i in run):
                    faired = _fair_run([web_ts[(i, name)][k] for i in run], [z_list[i] for i in run],
                                       [_run_length(web_src[(i, name)][0]) for i in run], [follow] * (len(run) - 1), step)
                    for i, ts in zip(run, faired):
                        web_ts[(i, name)][k] = ts
            j = j1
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
            ts = ring_ts[(j, k)]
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
        at_u = dict(b)
        for key, nid in line_ids.items():
            if key[0] in ("end", "ring_start") or nid is None:
                continue
            member = str(key[1]) if key[0] in ("junction", "band") else ""
            mark(key, str(key[0]), member, j, nid, key in held[j], shift(key, j, at_u[key]))
        # A band edge that stands on another line keeps its own record, on that line's node.
        for key, root in line_alias.items():
            root_nid = line_ids.get(root)
            if root_nid is not None:
                mark(key, str(key[0]), str(key[1]), j, root_nid, key not in placed[j], shift(key, j, at_u[root]))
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
                ts = web_ts[(j, name)][k]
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
            at_line = {wb[k][0]: wrow[sum(web_counts[(j, name)][:k])] for k in range(len(wb))}
            for key, nid in at_line.items():
                if key[0] != "end":
                    mark(("web_line", name, key), "web_line", name, j, nid)
            for key, root in web_alias[name].items():
                mark(("web_line", name, key), "web_line", name, j, at_line[root], (name, key, j) not in web_off,
                     web_off.get((name, key, j), 0.0))

    transition_nodes: list[int] = []

    mid_graphs: dict = {}

    def between(member: str, w: int, n0: int, n1: int, f: float) -> int:
        """A pattern's inside node: between the rows, then onto the member's own section there."""
        far = (1.0 - f) * nodes[n0] + f * nodes[n1]
        # As far from the narrow row as a wide edge is long: in a bay much longer
        # than its edges the pattern's quads keep their corners open.
        rise = float(np.linalg.norm(far - nodes[w]))
        edge = float(np.linalg.norm(nodes[n1] - nodes[n0])) / 3.0
        depth = min(max(1.0 - edge / rise, _TRANSITION_DEPTH[0]), _TRANSITION_DEPTH[1]) if rise > 0.0 else 0.5
        p = (1.0 - depth) * nodes[w] + depth * far
        zkey = round(float(p[2]), 12)
        if zkey not in mid_graphs:
            mid_graphs[zkey] = shell_graph_at(geo, float(p[2]))
        graph = mid_graphs[zkey]
        if member == "loop":
            ring = station_ring_points(graph)
            line: np.ndarray | None = np.vstack([ring, ring[:1]])
        else:
            run = next((r for r in graph.webs if r.name == member), None)
            line = None if run is None else np.asarray(run.points, float)
        if line is not None and len(line) >= 2:
            t, _dist = _closest_t(line[:, :2], p[:2])
            q = run_point_at(line, t)
            p = np.array([q[0], q[1], p[2]])
        nid = new_node(p)
        transition_nodes.append(nid)
        return nid

    # Each bay's walls are read half-way between its rows (BG-340). A run that is not in the
    # section there (the layout changes inside the bay) is read at the owning station.
    z_mid = [0.5 * (a + b) for a, b in zip(z_list[:-1], z_list[1:])]
    prefetch_shell_graphs(geo, z_mid)
    mid_runs = [{r.name: r for r in (*g.loop, *g.webs, *g.branches)} for g in (shell_graph_at(geo, z) for z in z_mid)]

    elements: list[tuple[int, ...]] = []
    rows: list[tuple] = []
    targets: list[float] = []  # the edge the sizing rule asks for at each element (decision 0052)

    def target(t0: float, t1: float, tt: np.ndarray, w: np.ndarray, length: float) -> float:
        dw = float(np.interp(t1, tt, w) - np.interp(t0, tt, w))
        return abs(t1 - t0) * length / dw if dw > 0.0 else float(h)

    def own_width(j: int, jo: int, i0: int) -> float:
        """Width of the ring segment that holds row edge ``i0`` of station ``jo``, where that is the member's own size.

        A strip of one column between two lines that are both there (a web's
        foot and the trailing edge, say) cannot be wider than the gap between
        them: that gap is the geometry, and the edge the sizing rule asks for
        there (decision 0052). Held lines between the two split the gap into
        strips of one column each; its size is still the gap. So is the width of the
        trailing-edge closure where it is one column. The smaller of the
        widths at the two stations of bay ``j``.
        """
        k = int(np.clip(np.searchsorted(seg_start[jo], i0, side="right") - 1, 0, len(seg_start[jo]) - 2))
        width = float("inf")
        for jj in (j, j + 1):
            starts, b = seg_start[jj], ring_breaks[jj]

            def there(m: int, b=b, jj=jj) -> bool:  # a line that is there, or a held one standing on such a line
                return any(abs(u - b[m][1]) <= _U_TOL and key not in held[jj] for key, u in b)

            lo, hi = k, k + 1
            while k not in covered[jj] and lo > 0 and not there(lo):
                lo -= 1
            while k not in covered[jj] and hi < len(b) - 1 and not there(hi):
                hi += 1
            if starts[k + 1] - starts[k] == 1 and all(starts[m + 1] - starts[m] <= 1 for m in range(lo, hi)):
                width = min(width, float(b[hi][1] - b[lo][1]) * loops[jj].length)
        return width

    for j in range(n_st - 1):
        # Skin: each quad takes the partition its middle lies in at the lower
        # station of the bay, so a cap that ends at a station ends on that row.
        for elem, own, (i0, i1) in _skin_bay(ids[(j, "loop")], ids[(j + 1, "loop")], seg_start[j],
                                             seg_start[j + 1], ring_u[j], ring_u[j + 1],
                                             closure_at[j] | closure_at[j + 1] if follow else frozenset(own_count),
                                             partial(between, "loop"),
                                             {**{k: 0 for k in closure_at[j] - closure_at[j + 1]},
                                              **{k: 1 for k in closure_at[j + 1] - closure_at[j]}} if follow else None,
                                             pattern):
            # The owning station names the element's partition: the bay's root row, or, for a
            # triangle of a changeover bay, the station that has the closure. Thickness,
            # eccentricity, layers and layer thicknesses all come from one section (BG-067),
            # that partition's half-way along the bay (BG-340).
            jo = j + own
            # A bay whose root row is the end of a web's span has the partitions past that end (BG-143).
            named = past_ends.get(jo, loops[jo]) if own == 0 else loops[jo]
            r0 = named.run_at(0.5 * (ring_u[jo][i0] + ring_u[jo][i1]))
            wall = mid_runs[j].get(r0.name)
            wall, wall_z = (r0, z_list[jo]) if wall is None else (wall, z_mid[j])
            elements.append(elem)
            asked = target(ring_u[jo][i0], ring_u[jo][i1], loops[jo].u, loops[jo].w, loops[jo].length)
            targets.append(min(asked, own_width(j, jo, i0)))
            rows.append((r0.name, "skin", float(wall.thickness), float(wall.eccentricity_m), tuple(wall.layers),
                         tuple(wall.layer_thicknesses_m), j, z_list[j], z_list[j + 1], r0.name, "partition",
                         z_list[jo], r0.skin_side or "", wall_z))
        for name in web_names:
            if (j, name) not in ids or (j + 1, name) not in ids:
                continue  # the web is absent at one end of the bay
            a, b = ids[(j, name)], ids[(j + 1, name)]
            runs = (web_src[(j, name)][0], web_src[(j + 1, name)][0])
            wall = mid_runs[j].get(name)
            wall, wall_z = (runs[0], z_list[j]) if wall is None else (wall, z_mid[j])
            ecc = float(wall.eccentricity_m)
            # A run with a thickness per node (the trailing-edge bond, decision 0030) half-way
            # along the bay: an element takes the mean at its two nodes' places on it.
            by_node = len(wall.node_thickness_m) == len(wall.points) >= 2 and wall is not runs[0]
            th_at: list[np.ndarray | None] = []
            for own, run in enumerate(runs):
                th_at.append(None)
                if len(run.node_thickness_m) == len(run.points) >= 2:
                    # The same on the owning station, where the run is not half-way along the bay.
                    th_at[own] = np.interp(web_t[(j + own, name)], run_t(np.asarray(run.points, float)[:, :2]),
                                           np.asarray(run.node_thickness_m, float))
            ca, cb = web_counts[(j, name)], web_counts[(j + 1, name)]
            for elem, own, i in _web_bay(a, b, ca, cb, web_t[(j, name)], web_t[(j + 1, name)], partial(between, name), pattern):
                if by_node:
                    ends = web_t[(j + own, name)][i:i + 2]
                    if ca == cb:  # a strip of quads: its middle line, not its root row
                        ends = 0.5 * (web_t[(j, name)][i:i + 2] + web_t[(j + 1, name)][i:i + 2])
                    th_i = float(np.mean(np.interp(ends, run_t(np.asarray(wall.points, float)[:, :2]),
                                                   np.asarray(wall.node_thickness_m, float))))
                elif wall is not runs[0]:
                    th_i = float(wall.thickness)
                else:
                    th_i = float(runs[own].thickness) if th_at[own] is None else float(
                        0.5 * (th_at[own][i] + th_at[own][i + 1]))
                elements.append(elem)
                tt_w, wt_o = measure[(j + own, name)], web_t[(j + own, name)]
                # A web shorter than the edge asked for is its own size, and so is a
                # strip of one column between two of its lines (decision 0052).
                strip = int(np.searchsorted(np.cumsum(web_counts[(j + own, name)]), i, side="right"))
                size = min(_run_length(run) * (wb[strip + 1][1] - wb[strip][1] if n[strip] == 1 else 1.0)
                           for run, wb, n in zip(runs, (breaks[name][j], breaks[name][j + 1]), (ca, cb)))
                targets.append(min(target(wt_o[i], wt_o[i + 1], tt_w[0], tt_w[1], _run_length(runs[own])), size))
                rows.append((name, kind_of.get(name, "web"), th_i, ecc, tuple(wall.layers), tuple(wall.layer_thicknesses_m),
                             j, z_list[j], z_list[j + 1], name, "partition", z_list[j], "", wall_z))

    n_source = len(nodes)
    origins = ["station"] * n_source
    for nid in transition_nodes:
        origins[nid] = "transition"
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
                    targets.append(float(polygon_size))
                    rows.append((f"{label}:cell_{k}", surface, th, 0.0, layers, (th,), j, z, z, part, "interior"
                                 if any(i >= n_source for i in tri_ids) else "inherited", z, "", z))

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
        wall_z=tuple(float(r[13]) for r in rows),
        constructor=tuple(r[10] for r in rows),
        flipped=tuple(int(f) for f in flipped),
        node_origin=tuple(origins),
        section_distance=np.zeros(len(pts)),
        recipe=MeshRecipe(tip_h_over_c=None, h=float(h), h_over_c=None, n_span=None, region_h=(),
                          refine=(), edge=tuple(float(h) for _ in z_list),
                          junction_refine=None if junction_refine is None else float(junction_refine),
                          section_curve=section_curve),
        skeleton=tuple(SkeletonLine(key, kind, member, tuple(node), tuple(hl), tuple(off))
                       for key, (kind, member, node, hl, off) in skel.items()),
        geometry_digest=geometry_digest(geo, z_list),
        blocks=block_graph,
    )
    # The same quality table, rollup and assembled tables as the ruled-strip mesh.
    thickness = np.asarray(mesh.thickness, float)
    table, jmax = _measure(np.asarray(pts, float), mesh.elements, thickness, with_ratio=False)
    facts = assemble(mesh, float(z_list[0]))
    table["target_edge"] = np.asarray(targets, float)
    _pentagon_quality(mesh, table)
    table["volume_ratio"] = volume_ratio_from_edges(facts["edges"], table["shell_volume"])
    return replace(mesh, element_quality=table, quality=quality_rollup(mesh.partition, table, jmax), **facts)


def _pentagon_quality(mesh: ShellMesh, table: np.ndarray) -> None:
    """Scaled Jacobian and condition number of each transition pentagon, from its two halves.

    The table's measure for a polygon compares it with the regular one, which a
    pentagon of two rows is not meant to be. Its own reference is two squares
    side by side: the element cut at the middle of its narrow side, the lower
    scaled Jacobian and the higher condition number of the two quads (R9.32).
    """
    found = {i: mesh.pentagon_rows(i) for i in mesh.polygons if mesh.surface[i] in ("skin", "web")}
    rows = {i: r for i, r in found.items() if r is not None}
    if not rows:
        return
    pts = np.asarray(mesh.nodes, float)
    corners = []
    for wide, narrow in rows.values():
        mid = 0.5 * (pts[narrow[0]] + pts[narrow[1]])
        corners += [pts[wide[0]], pts[wide[1]], mid, pts[narrow[0]], pts[wide[1]], pts[wide[2]], pts[narrow[1]], mid]
    quality = linear_jacobian_quality(np.asarray(corners), [tuple(range(k, k + 4)) for k in range(0, len(corners), 4)])
    idx = np.fromiter(rows, int)
    table["scaled_jacobian"][idx] = quality["scaled_jacobian"].reshape(-1, 2).min(axis=1)
    table["condition"][idx] = quality["condition"].reshape(-1, 2).max(axis=1)


__all__ = ["PartitionMeshError", "junction_edge", "partition_mesh"]
