"""Trial a three-to-one span subdivision on event-adjacent cap/closure strips."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from implicit_geometry_kernel.blade.skeleton import run_point_at
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.quality import element_quality
from implicit_geometry_kernel.mesh.shell.partition_mesh import _closest_t
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES
from investigate_patch_graph import edges, key
from qualify_shell_patches import CLOSURE_NAME, build_fixture, topology_grid


def rotate(cell, first):
    i = cell.index(first)
    return cell[i:] + cell[:i]


def graded_fractions(width_a, width_b):
    """Equal steps in the integral of 1/width for a linearly opening strip."""
    thirds = np.array([1 / 3, 2 / 3])
    log_ratio = np.log(width_b / width_a)
    if abs(log_ratio) < np.finfo(float).eps:
        return thirds
    return np.expm1(thirds * log_ratio) / np.expm1(log_ratio)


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


def perimeter(cells):
    directed = Counter(edge for cell in cells for edge in edges(cell))
    return directed - Counter({(b, a): n for (a, b), n in directed.items()})


def subdivide(mesh, runs, uses, target):
    """Three central quads and four quads on either side, with fixed exterior."""
    cell = mesh.elements[target]
    a, b, c, d = rotate(cell, next(a for a, b in edges(cell) if mesh.nodes[a, 2] != mesh.nodes[b, 2]))
    side_edges = [(a, b), (d, c)]
    width_a, width_b = (np.linalg.norm(mesh.nodes[i] - mesh.nodes[j]) for i, j in ((a, d), (b, c)))
    if min(width_a, width_b) <= 0:
        raise ValueError("A collapsed end needs a different template")
    fractions = graded_fractions(width_a, width_b)
    central = chart(mesh, runs, mesh.partition[target], (a, b, c, d))
    new_points = []
    children = {}

    def insert(point):
        new_points.append(point)
        return len(mesh.nodes) + len(new_points) - 1

    shared = []
    for side, (start, end) in enumerate(side_edges):
        incident = uses[key(start, end)]
        if len(incident) != 2:
            raise ValueError("A split edge is attached to another member or open")
        other, = incident - {target}
        neighbour = mesh.elements[other]
        if len(neighbour) != 4 or mesh.surface[other] != "skin" or other in children:
            raise ValueError("Three distinct skin quads are required")
        split = [insert(central(f, side)) for f in fractions]
        shared.append(split)
        # Follow this parent's original winding around the shared side.
        corners = rotate(neighbour, start)
        positions = fractions
        if corners[1] != end:
            corners = rotate(neighbour, end)
            split = split[::-1]
            positions = 1 - fractions[::-1]
        aa, bb, cc, dd = corners
        at = chart(mesh, runs, mesh.partition[other], corners)
        for f, node in zip(positions, split):
            if np.linalg.norm(at(f, 0) - new_points[node - len(mesh.nodes)]) > DEFAULT_TOLERANCES.coincident:
                raise ValueError("Incident charts disagree on the split edge")
        u, v = (insert(at((f + regular) / 2, 0.5)) for f, regular in zip(positions, (1 / 3, 2 / 3)))
        p, q = split
        children[other] = [(aa, p, u, dd), (p, q, v, u), (q, bb, cc, v), (u, v, cc, dd)]
    left, right = [a, *shared[0], b], [d, *shared[1], c]
    children[target] = list(zip(left, left[1:], right[1:], right))
    if perimeter([mesh.elements[i] for i in children]) != perimeter(sum(children.values(), [])):
        raise ValueError("Template changes the oriented exterior")
    nodes = np.vstack((mesh.nodes, new_points))
    sections = []
    for f, i, j in zip([0, *fractions, 1], left, right):
        z = float(nodes[i, 2])
        run = runs(z, mesh.partition[target])
        sections.append(dict(z_m=z, width_m=float(np.linalg.norm(nodes[i] - nodes[j])),
                             linear_width_m=float((1 - f) * width_a + f * width_b),
                             run_arc_m=float(np.linalg.norm(np.diff(run[:, :2], axis=0), axis=1).sum())))
    return nodes, children, sections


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


def investigate_pitch(geo, mesh, grid):
    """Find closure quads sharing a span edge with a cap in a topology-event bay."""
    uses = defaultdict(set)
    for i, cell in enumerate(mesh.elements):
        for a, b in edges(cell):
            uses[key(a, b)].add(i)
    events = defaultdict(set)
    rows = np.asarray(mesh.stations)
    tol = grid["observation_tolerance_m"]
    for event in (*grid["constraints"], *grid["observations"]):
        lo, hi = event["bracket"] or (event["z"], event["z"])
        for j in np.flatnonzero((rows[:-1] <= hi + tol) & (rows[1:] >= lo - tol)):
            events[j].add((event["kind"], event["feature"], event["change"]))

    @lru_cache(maxsize=None)
    def runs(z, host):
        matches = [r for r in geo.section_at(z).shell_graph(include_solids=False).loop if r.name == host]
        if len(matches) != 1:
            raise ValueError(f"Expected one {host} on the cut at {z:.9g} m, found {len(matches)}")
        return matches[0].points

    records = []
    for i, cell in enumerate(mesh.elements):
        bay = mesh.bay[i]
        if (bay not in events or mesh.partition[i] != CLOSURE_NAME or len(cell) != 4
                or mesh.element_quality["aspect"][i] <= 100):
            continue
        span_edges = [(a, b) for a, b in edges(cell) if mesh.nodes[a, 2] != mesh.nodes[b, 2]]
        if len(span_edges) != 2 or not any("cap" in mesh.partition[j] for a, b in span_edges for j in uses[key(a, b)]):
            continue
        report = dict(target=i, span_m=list(rows[bay:bay + 2]), events=sorted(events[bay]))
        try:
            nodes, children, sections = subdivide(mesh, runs, uses, i)
            report.update(measure(mesh, uses, nodes, children), opening_cuts=sections)
        except ValueError as exc:
            report["blocked"] = str(exc)
        records.append(report)
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--keys", nargs="+", required=True)
    parser.add_argument("--fixture", choices=("constant", "gallery"), default="gallery")
    parser.add_argument("--h", type=float, required=True)
    parser.add_argument("--stations", type=int)
    args = parser.parse_args()
    report = []
    for concept in args.keys:
        geo = build_fixture(concept, args.fixture)
        rows = None if args.stations is None else np.linspace(geo.stations[0].z, geo.stations[-1].z, args.stations)
        mesh = shell_mesh(geo, h=args.h, zs=rows, strict=True)
        grid = topology_grid(geo, mesh=mesh)
        report.append(dict(concept=concept, h_m=args.h, prescribed_stations=args.stations, fixture=args.fixture,
                           trials=investigate_pitch(geo, mesh, grid)))
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
