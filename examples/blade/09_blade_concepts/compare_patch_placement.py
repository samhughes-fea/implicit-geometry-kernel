"""Compare fixed-perimeter node placement on two doubly curved shell patches."""

from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from blade_concepts import build
from implicit_geometry_kernel.blade.patch import PartitionPatch
from implicit_geometry_kernel.blade.skeleton import run_t
from implicit_geometry_kernel.blade.topology.map_walk import _chord_fracs
from implicit_geometry_kernel.blade.topology.sizing import EPS_OVER_C
from implicit_geometry_kernel.blade.trailing_edge import CLOSURE_NAME
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.quality.metrics import element_quality
from implicit_geometry_kernel.mesh.shell.fields import _foot_arc
from implicit_geometry_kernel.mesh.shell.sizing import curvature_metric


WINDOWS = {"4D-F-PA-10R": (2.84, 3.91), "5D-F-PA-10R": (1.8, 2.24)}
SHAPE_LIMITS = (
    "skew_max",
    "skew_p95",
    "aspect_max",
    "aspect_p95",
    "warp_max",
    "warp_p95",
    "metric_aspect_max",
    "metric_aspect_p95",
    "dihedral_deg_max",
    "dihedral_deg_p95",
)
SHAPE_TOLERANCE = 2e-6
# A micrometre of slack in comparing maximum sampled deviations.
DEVIATION_TOLERANCE_MM = 0.001
CELL_SAMPLES = np.array(
    [
        [0.25, 0.25, 0.25, 0.25],
        [0.5625, 0.1875, 0.0625, 0.1875],
        [0.1875, 0.5625, 0.1875, 0.0625],
        [0.0625, 0.1875, 0.5625, 0.1875],
        [0.1875, 0.0625, 0.1875, 0.5625],
    ]
)


class PatchTrial:
    """Slide eligible nodes along exact section runs within a fixed mesh perimeter."""

    def __init__(self, geo, mesh, window, h, *, aft):
        self.geo = geo
        self.mesh = mesh
        self.h = h
        a, b = window
        groups, incidence = defaultdict(list), defaultdict(set)
        for i, cell in enumerate(mesh.elements):
            for node in cell:
                incidence[node].add(i)
            if (
                mesh.surface[i] == "skin"
                and mesh.partition[i] != CLOSURE_NAME
                and len(cell) == 4
                and a <= mesh.z0[i] < mesh.z1[i] <= b
            ):
                groups[mesh.name[i]].append(i)
        fixed = {node for line in mesh.skeleton for node in line.node if node >= 0}
        candidates = []
        for name, ids in groups.items():
            cells = set(ids)
            moving = {n for i in cells for n in mesh.elements[i] if n not in fixed and incidence[n] <= cells}
            if not moving:
                continue
            affected = sorted({i for n in moving for i in incidence[n]})
            if aft:
                centre = mesh.nodes[sorted(moving)].mean(axis=0)
                if _chord_fracs(geo.section_at(centre[2]), centre[None])[0] < 0.75:
                    continue
            candidates.append((float(mesh.element_quality["skew"][affected].max()), name, affected, sorted(moving)))
        for _, name, ids, moving in sorted(candidates, reverse=True):
            if self._prepare(name, ids, moving):
                return
        raise ValueError(f"No doubly curved skin patch with movable interior nodes in {window}")

    def _run(self, z):
        key = round(float(z), 9)
        if key not in self.runs:
            cut = self.geo.section_at(float(z))
            graph = cut.shell_graph(include_solids=False)
            run = next((r for r in graph.loop if r.name == self.host), None)
            self.runs[key] = None if run is None else (run_t(run.points), np.asarray(run.points, float), cut.chord)
        return self.runs[key]

    def _prepare(self, name, ids, moving):
        self.name = name
        self.host = self.mesh.partition[ids[0]]
        self.runs = {}
        self.ids = ids
        elements = self.mesh.elements
        nodes = sorted({n for i in ids for n in elements[i]})
        local = {node: i for i, node in enumerate(nodes)}
        self.cells = np.array([[local[n] for n in elements[i]] for i in ids])
        self.points = self.mesh.nodes[nodes]
        self.moving = np.array([local[n] for n in moving])
        self.z = np.unique(self.points[:, 2])
        if len(self.z) < 3:
            return False
        dz = np.diff(self.z)
        sample_z = np.sort(np.r_[self.z, self.z[:-1] + 0.5 * dz])
        if any(self._run(z) is None for z in np.r_[sample_z, self.z[:-1] + 0.25 * dz, self.z[:-1] + 0.75 * dz]):
            return False
        arc = []
        for point in self.points:
            _, run_points, _ = self._run(point[2])
            distance, length = _foot_arc(run_points, point[:2])
            if distance > 1e-6:
                return False
            arc.append(length / np.linalg.norm(np.diff(run_points[:, :2], axis=0), axis=1).sum())
        self.t = np.asarray(arc)
        # Estimate the surface tensors from exact cuts within this patch, including mid-bay cuts.
        patch = PartitionPatch(self.geo, self.host, sample_z, sampling="flag", z_interp="pchip")
        tensors = patch.tensors(self.t[self.cells].mean(axis=1), self.points[self.cells, 2].mean(axis=1))
        self.doubly_curved = int(np.count_nonzero(np.minimum(abs(tensors.k1), abs(tensors.k2)) > 1e-6))
        if not self.doubly_curved:
            return False
        chord = float(self.geo.interpolate(float(self.points[:, 2].mean()))[0])
        metric = curvature_metric(tensors, eps=EPS_OVER_C * chord, h_max=self.h, aspect_max=3.0)
        self.metric = metric.matrix
        if not np.isfinite(self.metric).all():
            return False
        self.directional_targets = int(np.count_nonzero(metric.lam.max(axis=1) > 1.000001 * metric.lam.min(axis=1)))
        corners = self.points[self.cells]
        self.normals = np.cross(corners[:, 2] - corners[:, 0], corners[:, 3] - corners[:, 1])
        self.reference_length = np.linalg.norm(np.roll(corners, -1, axis=1) - corners, axis=2).max(axis=1)

        neighbours = defaultdict(set)
        for cell in self.cells:
            for u, v in zip(cell, np.roll(cell, -1)):
                if self.points[u, 2] == self.points[v, 2]:
                    neighbours[u].add(v)
                    neighbours[v].add(u)
        if any(len(neighbours[n]) != 2 for n in self.moving):
            return False
        limits = np.array([sorted(self.t[list(neighbours[n])]) for n in self.moving])
        self.initial = self.t[self.moving]
        if np.any((self.initial <= limits[:, 0]) | (self.initial >= limits[:, 1])):
            return False
        # Adjacent nodes cannot cross, even when both slide towards their common midpoint.
        self.lower = self.initial + 0.49 * (limits[:, 0] - self.initial)
        self.upper = self.initial + 0.49 * (limits[:, 1] - self.initial)
        return True

    def coordinates(self, t):
        points = self.points.copy()
        for z in self.z:
            ix = np.flatnonzero(self.points[self.moving, 2] == z)
            if not ix.size:
                continue
            arc, section, _ = self._run(z)
            points[self.moving[ix], :2] = np.column_stack([np.interp(t[ix], arc, section[:, k]) for k in (0, 1)])
        return points

    def metric_lengths(self, edges):
        return np.sqrt(np.maximum(np.einsum("eij,ejk,eik->ei", edges, self.metric, edges), 1e-14))

    def objective(self, t, *, curvature=True):
        corners = self.coordinates(t)[self.cells]
        edges = np.roll(corners, -1, axis=1) - corners
        previous = np.roll(edges, 1, axis=1)
        lengths = np.linalg.norm(edges, axis=2)
        cosine = np.einsum("eij,eij->ei", edges, previous) / (lengths * np.roll(lengths, 1, axis=1))
        if curvature:
            metric_lengths = self.metric_lengths(edges)
            metric_cosine = np.einsum("eij,ejk,eik->ei", edges, self.metric, previous)
            metric_cosine /= metric_lengths * np.roll(metric_lengths, 1, axis=1)
        else:
            metric_lengths, metric_cosine = lengths / self.h, cosine
        log_length = np.log(metric_lengths)
        diagonal_gap = (corners[:, 0] + corners[:, 2] - corners[:, 1] - corners[:, 3]) / (
            2 * self.reference_length[:, None]
        )
        residuals = np.column_stack(
            [
                2 * cosine,
                0.15 * metric_cosine,
                0.5 * log_length,
                0.25 * (log_length[:, :2] - log_length[:, 2:]),
                4 * diagonal_gap,
            ]
        )
        return float(np.mean(residuals**2))

    def quality(self, points, *, sample_surface=False):
        quality = element_quality(points, self.cells, [1.0] * len(self.cells))
        corners = points[self.cells]
        lengths = self.metric_lengths(np.roll(corners, -1, axis=1) - corners)
        metric_aspect = lengths.max(axis=1) / lengths.min(axis=1)
        stats = {"scaled_jacobian_min": float(quality["scaled_jacobian"].min())}
        metrics = {key: quality[key] for key in ("skew", "aspect", "warp")}
        metrics["metric_aspect"] = metric_aspect
        first = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
        second = np.cross(corners[:, 2] - corners[:, 0], corners[:, 3] - corners[:, 0])
        norm = np.linalg.norm(first, axis=1) * np.linalg.norm(second, axis=1)
        cos_dihedral = np.divide(
            np.einsum("ij,ij->i", first, second), norm, out=np.full(len(norm), -1.0), where=norm > 0.0
        )
        metrics["dihedral_deg"] = np.degrees(np.arccos(np.clip(cos_dihedral, -1.0, 1.0)))
        for key, values in metrics.items():
            stats[key + "_max"] = float(values.max())
            stats[key + "_p95"] = float(np.percentile(values, 95))
        if sample_surface:
            deviations, ratios = [], []
            samples = np.einsum("qi,eij->eqj", CELL_SAMPLES, corners).reshape(-1, 3)
            for point in samples:
                _, run, chord = self._run(point[2])
                distance, _ = _foot_arc(run, point[:2])
                deviations.append(distance)
                ratios.append(distance / (EPS_OVER_C * chord))
            stats["surface_deviation_mm"] = 1000 * max(deviations)
            stats["surface_budget_fraction"] = max(ratios)
        return stats

    def compare(self):
        before = self.quality(self.points, sample_surface=True)
        return {
            "patch": self.name,
            "span_m": [float(self.z[0]), float(self.z[-1])],
            "quads": len(self.cells),
            "movable_nodes": len(self.moving),
            "doubly_curved_quads": self.doubly_curved,
            "quads_with_directional_metric_targets": self.directional_targets,
            "baseline": before,
            "metric_placement": self._trial(before, curvature=True),
            "physical_placement": self._trial(before, curvature=False),
        }

    def _trial(self, before, *, curvature):
        span = self.upper - self.lower

        def constraints(x):
            row = self.quality(self.coordinates(self.lower + x * span))
            margins = [before[key] - row[key] for key in SHAPE_LIMITS]
            margins.append(row["scaled_jacobian_min"] - before["scaled_jacobian_min"])
            return np.asarray(margins) + SHAPE_TOLERANCE

        result = minimize(
            lambda x: self.objective(self.lower + x * span, curvature=curvature),
            (self.initial - self.lower) / span,
            method="SLSQP",
            bounds=[(0.0, 1.0)] * len(span),
            constraints=[{"type": "ineq", "fun": constraints}],
            options={"maxiter": 70, "ftol": 1e-9},
        )
        proposal = self.lower + result.x * span
        candidates = []
        for fraction in (1.0, 0.5, 0.25):
            sample = self.initial + fraction * (proposal - self.initial)
            points = self.coordinates(sample)
            after = self.quality(points, sample_surface=True)
            corners = points[self.cells]
            normals = np.cross(corners[:, 2] - corners[:, 0], corners[:, 3] - corners[:, 1])
            same_orientation = bool(np.all(np.einsum("ij,ij->i", normals, self.normals) > 0.0))
            shape_ok = (
                after["scaled_jacobian_min"] > 0.0
                and same_orientation
                and after["scaled_jacobian_min"] >= before["scaled_jacobian_min"] - 1.1 * SHAPE_TOLERANCE
                and all(after[k] <= before[k] + 1.1 * SHAPE_TOLERANCE for k in SHAPE_LIMITS)
            )
            surface_ok = after["surface_deviation_mm"] <= before[
                "surface_deviation_mm"
            ] + DEVIATION_TOLERANCE_MM and after["surface_budget_fraction"] <= max(
                1.0, before["surface_budget_fraction"]
            )
            improves = any(before[k] - after[k] > 0.001 for k in ("skew_max", "skew_p95", "warp_max", "warp_p95"))
            candidates.append(
                {
                    "fraction": fraction,
                    "shape_ok": shape_ok,
                    "surface_ok": surface_ok,
                    "improves": improves,
                    "quality": after,
                }
            )
        accepted = next((p for p in candidates if p["shape_ok"] and p["surface_ok"] and p["improves"]), None)
        return {
            "candidates": candidates,
            "accepted": accepted,
            "solver": {"converged": bool(result.success), "iterations": int(result.nit), "message": result.message},
        }


def compare_case(case, *, station_align_tol=0.0, window=None):
    key, h, prescribed = case
    geo = build(key)
    stations = np.linspace(geo.stations[0].z, geo.stations[-1].z, 41) if prescribed else None
    alignment = station_align_tol if prescribed else 0.0
    mesh = shell_mesh(geo, h=h, zs=stations, strict=True, station_align_tol=alignment)
    metadata = {"concept": key, "h_m": h, "prescribed_stations": 41 if prescribed else None,
                "station_align_tol_m": alignment}
    try:
        trial = PatchTrial(geo, mesh, window or WINDOWS[key], h, aft=key.startswith("5"))
    except ValueError as exc:
        return {**metadata, "comparison_unavailable": str(exc)}
    return {**metadata, **trial.compare()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--h", type=float, nargs="+", default=(0.08, 0.12))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--station-align-tol", type=float, default=0.0)
    parser.add_argument("--window", type=float, nargs=2, metavar=("Z0", "Z1"),
                        help="use this span window in metres for all concepts")
    args = parser.parse_args()
    if args.workers < 1 or any(not np.isfinite(h) or h <= 0 for h in args.h):
        parser.error("edge lengths and worker count must be positive")
    if not np.isfinite(args.station_align_tol) or args.station_align_tol < 0:
        parser.error("station alignment tolerance must be finite and nonnegative")
    if args.window and (not all(np.isfinite(args.window)) or args.window[0] >= args.window[1]):
        parser.error("window must have finite, increasing limits")
    cases = [(key, h, prescribed) for h in args.h for prescribed in (False, True) for key in WINDOWS]
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        worker = partial(compare_case, station_align_tol=args.station_align_tol, window=args.window)
        for result in pool.map(worker, cases):
            results.append(result)
            mode = "automatic" if result["prescribed_stations"] is None else "prescribed"
            print(result["concept"], result["h_m"], mode, result.get("patch", "comparison unavailable"), flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
