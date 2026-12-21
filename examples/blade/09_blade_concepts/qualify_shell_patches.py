"""Inventory topology events and qualify catalogue shell meshes by patch."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from functools import lru_cache, partial
import json
from pathlib import Path
import time

import numpy as np

from blade_concepts import KEYS, MESH_H, build
from implicit_geometry_kernel import Airfoil, BladeConcept, BladeGeometry, Station
from implicit_geometry_kernel.blade.topology.map_walk import _chord_fracs
from implicit_geometry_kernel.blade.trailing_edge import BOND_NAME, CLOSURE_NAME
from implicit_geometry_kernel.catalogue import SYSTEM_TYPE_KEYS
from implicit_geometry_kernel.contract import InfeasibleSectionGeometry
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.quality.jacobian import ACCEPTABLE
from implicit_geometry_kernel.mesh.shell.stations import (
    ShellEvent,
    _anchor_stations,
    _crossing_events,
    _event_cut,
    _event_probes,
    _shell_events,
)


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


def _trace_skin_row(mesh, corners, links, features):
    """Follow mesh edges from the cell's row to its neighbouring features."""
    first, last = corners[0], corners[-1]

    def walk(node, previous):
        chain = [node]
        seen = {node}
        while node not in features:
            following = links[node] - {previous}
            if len(following) != 1:
                return []
            previous, node = node, next(iter(following))
            if node in seen:
                return []
            seen.add(node)
            chain.append(node)
        return chain

    if first == last and first in features:
        left, right = [first], [first]
    elif first == last and len(links[first]) == 2:
        a, b = sorted(links[first], key=lambda n: (mesh.node_arc[n], n))
        left, right = [first, *walk(a, first)], [first, *walk(b, first)]
    else:
        left, right = walk(first, last), walk(last, first)
    trace = {
        "z_m": float(mesh.nodes[first, 2]),
        "corners": corners,
        "corner_arc_m": [float(mesh.node_arc[n]) if np.isfinite(mesh.node_arc[n]) else None for n in corners],
    }
    if not left or not right or left[-1] not in features or right[-1] not in features:
        return trace
    row = [*reversed(left), *right[int(first == last):]]
    distance = np.r_[0., np.cumsum(np.linalg.norm(np.diff(mesh.nodes[row], axis=0), axis=1))]
    width = float(distance[-1])
    trace.update(
        boundary_features=[features[left[-1]], features[right[-1]]],
        section_edge_nodes=row,
        section_width_m=width,
        corner_fractions=[float(distance[k] / width) if width else 0.
                          for k in range(len(left) - 1, len(left) - 1 + len(corners))],
    )
    return trace


def trace_skin_outliers(mesh, topology, patches):
    """Join limiting skin cells to the event grid and the meshed section traces."""
    links = defaultdict(set)
    for e, surface in zip(mesh.elements, mesh.surface):
        if surface != "skin":
            continue
        for a, b in zip(e, e[1:] + e[:1]):
            if mesh.nodes[a, 2] == mesh.nodes[b, 2]:
                links[a].add(b)
                links[b].add(a)

    features = defaultdict(list)
    for line in mesh.skeleton:
        for n, held in zip(line.node, line.held):
            if n in links:
                features[n].append({"key": line.key, "held": held, "node": n})

    reports = []
    for patch in patches:
        if patch["surface"] != "skin":
            continue
        metrics = patch["metrics"]
        cells = defaultdict(list)
        for name, outlier in (
            ("aspect", patch["aspect_over_50"]),
            ("skew", patch["nodes_per_cell"] == 4 and patch["skew_angle_max_deg"] > 40),
            ("scaled_jacobian", patch["jacobian_at_or_below_limit"]),
        ):
            if outlier:
                cells[metrics[name]["element"]].append(name)
        lo, hi = patch["interval_m"]
        for i, reasons in cells.items():
            elem = mesh.elements[i]
            z_values = sorted({float(mesh.nodes[n, 2]) for n in elem})
            pts = mesh.nodes[list(elem)]
            reports.append({
                "element": i,
                "patch": patch["patch"],
                "host": patch["host"],
                "side": patch["side"],
                "metrics": reasons,
                "owner_z_m": float(mesh.owner_z[i]),
                "interval_m": [lo, hi],
                "events": [event for event in topology["constraints"]
                           if min(abs(event["z"] - lo), abs(event["z"] - hi)) <= 1e-9],
                "observations": [event for event in topology["observations"] if lo < event["z"] < hi],
                "coordinates_m": pts.tolist(),
                "edge_lengths_m": np.linalg.norm(np.roll(pts, -1, axis=0) - pts, axis=1).tolist(),
                "section_rows": [
                    _trace_skin_row(mesh, [n for n in elem if mesh.nodes[n, 2] == z], links, features)
                    for z in z_values
                ],
            })
    return reports


def build_fixture(key, fixture):
    """Construct the selected concept on the varying gallery loft or the catalogue control."""
    if fixture == "constant":
        foil = Airfoil.naca4("0024")
        rows = [Station(z, 1.4, foil, pitch_axis=0.4) for z in (0.0, 1.5, 3.0)]
        return BladeGeometry.from_concept(BladeConcept(key), rows, 0.0024,
                                         spar_cap_thickness=0.0048, shear_web_thickness=0.0024,
                                         pitch_axis=0.4)
    return build(key)


def qualify(case, *, trace=False):
    key, spacings, station_count, junction_refine, fixture = case
    start = time.perf_counter()
    try:
        geo = build_fixture(key, fixture)
        grid = topology_grid(geo)
    except InfeasibleSectionGeometry as exc:
        return {"concept": key, "fixture": fixture, "topology": {},
                "meshes": [{"h_m": h, "error": str(exc), "error_type": type(exc).__name__} for h in spacings]}
    grid["seconds"] = time.perf_counter() - start
    results = []
    prescribed = None if station_count is None else np.linspace(
        geo.stations[0].z, geo.stations[-1].z, station_count)
    for h in spacings:
        start = time.perf_counter()
        try:
            mesh = shell_mesh(geo, h=h, zs=prescribed, strict=True, junction_refine=junction_refine)
        except ValueError as exc:
            results.append({"h_m": h, "error": str(exc), "error_type": type(exc).__name__})
            continue
        quality = quality_grid(geo, mesh, grid["anchors_m"])
        if trace:
            quality["skin_outliers"] = trace_skin_outliers(mesh, grid, quality["patches"])
        rows = np.asarray(mesh.stations)
        missing = [z for z in grid["anchors_m"] if min(abs(rows - z)) > 1e-9]
        straddled = []
        for event in grid["observations"]:
            lo, hi = event["bracket"]
            tol = grid["observation_tolerance_m"]
            j = np.searchsorted(rows, lo, side="right") - 1
            if 0 <= j < len(rows) - 1 and rows[j] + tol < lo and hi < rows[j + 1] - tol:
                straddled.append({"event": event, "bay_m": [float(rows[j]), float(rows[j + 1])]})
        results.append({"h_m": h, "cells": len(mesh.elements), "rows": len(rows),
                        "seconds": time.perf_counter() - start, "missing_anchors_m": missing,
                        "straddled_observations": straddled, **quality})
    return {"concept": key, "fixture": fixture, "prescribed_station_count": station_count,
            "junction_refine": junction_refine,
            "topology": grid, "meshes": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--keys", nargs="+", help="catalogue tokens (default set depends on fixture)")
    parser.add_argument("--fixture", choices=("gallery", "constant"), default="gallery",
                        help="use the example loft or the constant-section catalogue sweep")
    parser.add_argument("--h", nargs="+", type=float, help="target edges in metres")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--station-count", type=int, help="use equally spaced requested rows")
    parser.add_argument("--junction-refine", type=float, help="skin and web foot edge to h ratio")
    parser.add_argument("--trace-skin-outliers", action="store_true",
                        help="include event identities and section boundaries for poor skin cells")
    args = parser.parse_args()
    spacings = args.h or ([0.12] if args.fixture == "constant" else [MESH_H])
    keys = args.keys or (SYSTEM_TYPE_KEYS if args.fixture == "constant" else KEYS)
    if unknown := set(keys) - set((*KEYS, *SYSTEM_TYPE_KEYS)):
        parser.error(f"unsupported concept tokens: {', '.join(sorted(unknown))}")
    if any(not np.isfinite(h) or h <= 0 for h in spacings) or args.workers < 1:
        parser.error("h and workers must be positive")
    if args.station_count is not None and args.station_count < 2:
        parser.error("station count must be at least 2")
    if args.junction_refine is not None and not 0 < args.junction_refine <= 1:
        parser.error("junction refinement must be in (0, 1]")
    cases = [(key, spacings, args.station_count, args.junction_refine, args.fixture) for key in keys]
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for result in pool.map(partial(qualify, trace=args.trace_skin_outliers), cases):
            results.append(result)
            for mesh in result["meshes"]:
                print(result["concept"], mesh["h_m"], mesh.get("error", mesh.get("cells")), flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return int(any("error" in mesh or mesh["missing_anchors_m"] or mesh["nonquad_ordinary_skin"]
                   for result in results for mesh in result["meshes"]))


if __name__ == "__main__":
    raise SystemExit(main())
