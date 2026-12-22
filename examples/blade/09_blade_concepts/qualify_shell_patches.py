"""Inventory topology events and qualify catalogue shell meshes by patch."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path
import time

import numpy as np

from blade_concepts import KEYS, MESH_H, build
from _shared.shell_patch_audit import (
    CLOSURE_NAME as CLOSURE_NAME,
    closure_event_probes as closure_event_probes,
    quality_grid,
    quality_stats as quality_stats,
    topology_grid,
)
from implicit_geometry_kernel import Airfoil, BladeConcept, BladeGeometry, Station
from implicit_geometry_kernel.catalogue import SYSTEM_TYPE_KEYS
from implicit_geometry_kernel.contract import InfeasibleSectionGeometry
from implicit_geometry_kernel.mesh import shell_mesh


def span_spacing_stats(stations, anchors, *, trace=False):
    """Measure adjacent span pitches independently of cell angles."""
    rows = np.asarray(stations)
    pitch = np.diff(rows)
    growth = np.maximum(pitch[:-1] / pitch[1:], pitch[1:] / pitch[:-1])
    summary = {"minimum_pitch_m": float(pitch.min()), "maximum_pitch_m": float(pitch.max()),
               "maximum_adjacent_pitch_ratio": float(growth.max()) if growth.size else None}
    if trace:
        required = np.asarray(anchors)
        summary["transitions"] = [
            {"z_m": float(z), "inboard_pitch_m": float(left), "outboard_pitch_m": float(right),
             "adjacent_pitch_ratio": float(ratio), "topology_anchor": bool(np.any(abs(required - z) <= 1e-9))}
            for z, left, right, ratio in zip(rows[1:-1], pitch[:-1], pitch[1:], growth)
        ]
    return summary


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


def qualify(case, *, trace=False, station_align_tol=0.0):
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
            mesh = shell_mesh(geo, h=h, zs=prescribed, strict=True, junction_refine=junction_refine,
                              station_align_tol=station_align_tol)
        except ValueError as exc:
            results.append({"h_m": h, "error": str(exc), "error_type": type(exc).__name__})
            continue
        quality = quality_grid(geo, mesh, grid["anchors_m"])
        if station_align_tol and mesh.build is not None:
            quality["station_alignment"] = [dict(e.data) for e in mesh.build.events
                                            if e.kind == "station_alignment"]
        if trace:
            quality["skin_outliers"] = trace_skin_outliers(mesh, grid, quality["patches"])
        rows = np.asarray(mesh.stations)
        quality["span_spacing"] = span_spacing_stats(rows, grid["anchors_m"], trace=trace)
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
            "junction_refine": junction_refine, "station_align_tol_m": station_align_tol,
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
    parser.add_argument("--station-align-tol", type=float, default=0.0,
                        help="align requested interior rows to unique mandatory cuts within this distance in metres")
    parser.add_argument("--junction-refine", type=float, help="skin and web foot edge to h ratio")
    parser.add_argument("--trace-skin-outliers", action="store_true",
                        help="include boundary traces for poor skin cells and adjacent span pitches")
    args = parser.parse_args()
    spacings = args.h or ([0.12] if args.fixture == "constant" else [MESH_H])
    keys = args.keys or (SYSTEM_TYPE_KEYS if args.fixture == "constant" else KEYS)
    if unknown := set(keys) - set((*KEYS, *SYSTEM_TYPE_KEYS)):
        parser.error(f"unsupported concept tokens: {', '.join(sorted(unknown))}")
    if any(not np.isfinite(h) or h <= 0 for h in spacings) or args.workers < 1:
        parser.error("h and workers must be positive")
    if args.station_count is not None and args.station_count < 2:
        parser.error("station count must be at least 2")
    if not np.isfinite(args.station_align_tol) or args.station_align_tol < 0:
        parser.error("station alignment tolerance must be finite and nonnegative")
    if args.station_align_tol and args.station_count is None:
        parser.error("station alignment requires a station count")
    if args.junction_refine is not None and not 0 < args.junction_refine <= 1:
        parser.error("junction refinement must be in (0, 1]")
    cases = [(key, spacings, args.station_count, args.junction_refine, args.fixture) for key in keys]
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        worker = partial(qualify, trace=args.trace_skin_outliers, station_align_tol=args.station_align_tol)
        for result in pool.map(worker, cases):
            results.append(result)
            for mesh in result["meshes"]:
                print(result["concept"], mesh["h_m"], mesh.get("error", mesh.get("cells")), flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return int(any("error" in mesh or mesh["missing_anchors_m"] or mesh["nonquad_ordinary_skin"]
                   for result in results for mesh in result["meshes"]))


if __name__ == "__main__":
    raise SystemExit(main())
