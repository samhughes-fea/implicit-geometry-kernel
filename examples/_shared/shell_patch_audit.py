"""Section-graph and per-element measurements for the shell patch studies.

These checks operate on a supplied geometry and mesh. Gallery drivers own the
fixtures, candidate connectivity, reporting and choice of qualification gates.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import asdict
from functools import lru_cache

import numpy as np

from implicit_geometry_kernel.blade.skeleton import run_point_at
from implicit_geometry_kernel.blade.topology.map_walk import _chord_fracs
from implicit_geometry_kernel.blade.trailing_edge import BOND_NAME, CLOSURE_NAME
from implicit_geometry_kernel.mesh.quality import element_quality
from implicit_geometry_kernel.mesh.quality.jacobian import ACCEPTABLE
from implicit_geometry_kernel.mesh.shell.partition_mesh import _closest_t
from implicit_geometry_kernel.mesh.shell.stations import (
    ShellEvent,
    _anchor_stations,
    _crossing_events,
    _event_cut,
    _event_probes,
    _shell_events,
)
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES


def edges(cycle):
    return zip(cycle, cycle[1:] + cycle[:1])


def key(a, b):
    return (min(a, b), max(a, b))


def closure_event_probes(mesh, events):
    """Sample the interiors of realised closure bays touching constraint brackets."""
    rows = np.asarray(mesh.stations)
    closure_bays = {bay for bay, host in zip(mesh.bay, mesh.partition) if host == CLOSURE_NAME}
    selected = set()
    for event in events:
        lo, hi = event.bracket or (event.z, event.z)
        selected.update(closure_bays.intersection(np.flatnonzero((rows[:-1] <= hi) & (lo <= rows[1:]))))
    return [float(z) for j in sorted(selected) for z in np.linspace(rows[j], rows[j + 1], 9)]


def topology_grid(geo, *, mesh=None):
    """Report authored rows and bounded observations of section topology."""
    events = _shell_events(geo)
    anchors = _anchor_stations(geo, defining=False)
    probes = _event_probes(geo, anchors)
    if mesh is not None:
        probes = sorted(set(probes).union(closure_event_probes(mesh, events)))
    unresolved = set()

    @lru_cache(maxsize=None)
    def features(z):
        cut = _event_cut(geo, z)
        if cut is None:
            return None
        graph = cut.shell_graph(include_solids=False)
        found = {(run.kind, run.name, run.skin_side or "")
                 for run in (*graph.loop, *graph.webs, *graph.branches)}
        for edge in graph.partition_edges():
            found.add(("adjacency", "|".join(sorted((edge.name_a, edge.name_b))), ""))
        if graph._aft_face_vertex is not None:
            face = CLOSURE_NAME if any(run.name == CLOSURE_NAME for run in graph.loop) else "interrupted"
        else:
            face = BOND_NAME if any(run.name == BOND_NAME for run in graph.branches) else "pinched"
        found.add(("physical_te", face, ""))
        if cut._te_measures is not None:
            found.add(("te_regime", cut._te_measures.regime, ""))
        return found

    tolerance = max(1e-9, 1e-7 * (probes[-1] - probes[0]))
    observations = []
    states = [features(z) for z in probes]
    for a, b, left, right in zip(probes, probes[1:], states, states[1:]):
        if left is None or right is None:
            unresolved.add((a, b))
            continue
        for key in sorted(left ^ right):
            lo, hi = a, b
            present_before = key in left
            while hi - lo > tolerance:
                mid = (lo + hi) / 2
                state = features(mid)
                if state is None:
                    unresolved.add((lo, hi))
                    break
                if (key in state) == present_before:
                    lo = mid
                else:
                    hi = mid
            else:
                kind, name, side = key
                observations.append(ShellEvent(hi, kind, name,
                                               "lost" if present_before else "gained", side, (lo, hi)))

    # Crossings on the actual anchor search and additional probe intervals are
    # both evidence. Only a crossing coincident with an actual row is anchored.
    events = (*events, *geo._mesh_event_z_crossings)
    crossings = _crossing_events(geo, probes)
    for event in crossings:
        if not any(event.kind == e.kind and event.feature == e.feature and event.side == e.side
                   and abs(event.z - e.z) <= tolerance for e in events):
            observations.append(event)
    return {
        "constraints": [asdict(event) for event in events],
        "observations": [asdict(event) for event in sorted(observations, key=lambda event: event.z)],
        "anchors_m": anchors,
        "unresolved_brackets_m": sorted(unresolved),
        "max_probe_gap_m": float(max(np.diff(probes))),
        "observation_tolerance_m": tolerance,
    }


def quality_stats(mesh, indices, arity=4):
    """Summarise the existing quality table with reproducible worst-cell locations."""
    idx = np.asarray(indices, dtype=int)
    q = mesh.element_quality[idx]
    metrics = {}
    for name, low_is_worse in (
        ("scaled_jacobian", True), ("aspect", False), ("skew", False),
        ("angle_min", True), ("angle_max", False), ("condition", False), ("warp", False),
        ("volume_ratio", False),
    ):
        values = q[name]
        i = int(np.argmin(values) if low_is_worse else np.argmax(values))
        cell = int(idx[i])
        metrics[name] = {
            "worst": float(values[i]) if np.isfinite(values[i]) else None,
            "tail": float(np.percentile(values, 5 if low_is_worse else 95)) if np.isfinite(values).all() else None,
            "nonfinite": int(np.count_nonzero(~np.isfinite(values))),
            "element": cell,
            "patch": mesh.name[cell],
            "z_m": [float(mesh.z0[cell]), float(mesh.z1[cell])],
        }
    ideal = 180 * (arity - 2) / arity
    corner_skew = np.maximum(ideal - q["angle_min"], q["angle_max"] - ideal)
    limit = ACCEPTABLE.get({3: "tri", 4: "quad"}.get(arity, ""), {}).get("scaled_jacobian")
    return {
        "count": len(idx),
        "shell_volume_m3": float(q["shell_volume"].sum()),
        "skew_angle_max_deg": float(corner_skew.max()),
        "aspect_over_50": int(np.count_nonzero(q["aspect"] > 50)),
        "jacobian_at_or_below_limit": int(np.count_nonzero(q["scaled_jacobian"] <= limit)) if limit else None,
        "quad_corner_outside_30_to_150_deg": int(np.count_nonzero(corner_skew > 60)) if arity == 4 else None,
        "metrics": metrics,
    }


def quality_grid(geo, mesh, anchors):
    """Group by actual mesh patch, span-event interval and cell shape."""
    z0, z1 = np.asarray(mesh.z0), np.asarray(mesh.z1)
    midpoint = (z0 + z1) / 2
    interval = np.clip(np.searchsorted(anchors, midpoint, side="right") - 1, 0, len(anchors) - 2)
    groups = defaultdict(list)
    for i, (name, host, surface, side, element, j) in enumerate(
        zip(mesh.name, mesh.partition, mesh.surface, mesh.side, mesh.elements, interval)
    ):
        groups[(name, host, surface, side, len(element), int(j))].append(i)
    patches = [
        {"patch": patch, "host": host, "surface": surface, "side": side, "nodes_per_cell": arity,
         "interval_m": [anchors[j], anchors[j + 1]], **quality_stats(mesh, indices, arity)}
        for (patch, host, surface, side, arity, j), indices in sorted(groups.items())
    ]
    # Same domain as the D-manual's comparison. Compute x/c in each row's
    # section frame using cell centres, so twist and sweep do not change it.
    z_maxc = max(geo.stations, key=lambda s: (s.chord, s.z)).z
    root_te = defaultdict(list)
    xyz = np.asarray(mesh.nodes)
    for j in np.unique(z0[z0 < z_maxc]):
        ids = [int(i) for i in np.flatnonzero(z0 == j)
               if mesh.surface[i] == "skin" and len(mesh.elements[i]) == 4]
        if not ids:
            continue
        centres = xyz[np.asarray([mesh.elements[i] for i in ids])].mean(axis=1)
        xc = _chord_fracs(geo.section_at(float(j)), centres)
        for i, value in zip(ids, xc):
            if value > 0.75:
                side = "closure" if mesh.partition[i] == CLOSURE_NAME else mesh.side[i]
                root_te[side or "unassigned"].append(i)
    return {
        "patches": patches,
        "all_quads": quality_stats(mesh, mesh.quads),
        "root_te": {side: quality_stats(mesh, indices) for side, indices in sorted(root_te.items())},
        "root_te_combined": quality_stats(mesh, sum(root_te.values(), [])) if root_te else None,
        "nonquad_ordinary_skin": sum(
            len(e) != 4 and surface == "skin" and part != CLOSURE_NAME
            for e, surface, part in zip(mesh.elements, mesh.surface, mesh.partition)
        ),
    }


def chart(mesh, runs, host, corners):
    """Bilinear interpolation of section arc and span on the named physical run."""
    points = mesh.nodes[list(corners)]
    z0, z1 = points[:2, 2]
    if z0 == z1 or tuple(points[2:, 2]) != (z1, z0):
        raise ValueError("End nodes do not lie on two matching station rows")
    arc = []
    for node, p in zip(corners, points):
        t, gap = _closest_t(runs(float(p[2]), host), p)
        if gap > DEFAULT_TOLERANCES.coincident:
            raise ValueError(f"Corner {node} at {p[2]:.9g} m lies off {host} by {gap:.6g} m")
        arc.append(t)

    def at(f, g):
        z = (1 - f) * z0 + f * z1
        t0 = (1 - g) * arc[0] + g * arc[3]
        t1 = (1 - g) * arc[1] + g * arc[2]
        xy = run_point_at(runs(float(z), host), (1 - f) * t0 + f * t1)[:2]
        return np.r_[xy, z]

    return at


def summary(table):
    return dict(cells=len(table), aspect_max=float(table["aspect"].max()),
                skew_max=float(table["skew"].max()), scaled_jacobian_min=float(table["scaled_jacobian"].min()),
                neighbour_volume_ratio_max=float(table["volume_ratio"].max()),
                shell_volume_m3=float(table["shell_volume"].sum()))


def measure(mesh, uses, nodes, children):
    """Keep two edge rings so every first-ring neighbour has its full volume stencil."""
    def neighbours(ids):
        return {j for i in ids for a, b in edges(mesh.elements[i]) for j in uses[key(a, b)]} - set(ids)

    halo = neighbours(children)
    stencil = sorted(set(children) | halo | neighbours(halo))
    parents, cells = [], []
    for i in stencil:
        replacements = children.get(i, [mesh.elements[i]])
        parents.extend([i] * len(replacements))
        cells.extend(replacements)
    trial = element_quality(nodes, cells, mesh.thickness[parents])
    parents = np.asarray(parents)

    def compare(ids):
        idx = sorted(ids)
        old = summary(mesh.element_quality[idx])
        new = summary(trial[np.isin(parents, idx)])
        return dict(before=old, after=new, shell_volume_change_pct=100 * (
            new["shell_volume_m3"] / old["shell_volume_m3"] - 1))

    return dict(cavity=compare(children), neighbours=compare(halo),
                parents=[dict(element=i, host=mesh.partition[i], **compare([i])) for i in children],
                adjacent_cells=[dict(element=i, host=mesh.partition[i], **compare([i])) for i in sorted(halo)])
