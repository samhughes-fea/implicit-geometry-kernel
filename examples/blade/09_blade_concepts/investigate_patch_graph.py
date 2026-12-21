"""Reconstruct a skin patch graph from a meshed window and compare local count choices."""

from __future__ import annotations

import argparse
from collections import defaultdict, deque
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from blade_concepts import KEYS, MESH_H
from implicit_geometry_kernel.mesh import mesh_quality, shell_mesh
from qualify_shell_patches import CLOSURE_NAME, SYSTEM_TYPE_KEYS, build_fixture, quality_stats, topology_grid


def edges(cycle):
    return zip(cycle, cycle[1:] + cycle[:1])


def key(a, b):
    return (min(a, b), max(a, b))


def components(items, adjacent):
    remaining = set(items)
    for item in sorted(items):
        if item not in remaining:
            continue
        pending = [item]
        remaining.remove(item)
        group = []
        while pending:
            node = pending.pop()
            group.append(node)
            for other in adjacent[node]:
                if other in remaining:
                    remaining.remove(other)
                    pending.append(other)
        yield sorted(group)


def boundary_cycle(directed):
    """A simple oriented disk perimeter. Report unsupported faces explicitly."""
    following = dict(directed)
    if not following or len(following) != len(directed) or set(following) != set(following.values()):
        return []
    start = min(following)
    cycle = [start]
    node = following[start]
    while node != start:
        cycle.append(node)
        node = following[node]
    return cycle if len(cycle) == len(directed) else []


def patch_graph(mesh, start, stop):
    """Cut the actual skin along row edges, skeleton traces and changes of patch owner."""
    owners = defaultdict(list)
    lines = defaultdict(list)
    marks = defaultdict(list)
    for line in mesh.skeleton:
        for j in range(start, stop + 1):
            a = line.node[j]
            if a < 0:
                continue
            marks[a].append((line.key, line.held[j]))
            if j < stop and line.node[j + 1] >= 0:
                b = line.node[j + 1]
                lines[key(a, b)].append((line.key, line.held[j], line.held[j + 1]))

    cells = [i for i, surface in enumerate(mesh.surface) if surface == "skin" and start <= mesh.bay[i] < stop]
    for i in cells:
        for a, b in edges(mesh.elements[i]):
            owners[key(a, b)].append((i, a, b))

    adjacent = defaultdict(set)
    for edge, uses in owners.items():
        if len(uses) > 2:
            raise ValueError(f"Nonmanifold skin edge {edge}")
        if len(uses) == 2:
            (i, a, b), (j, c, d) = uses
            if (a, b) != (d, c):
                raise ValueError(f"Inconsistent skin orientation at {edge}")
            if mesh.bay[i] == mesh.bay[j] and mesh.name[i] == mesh.name[j] and edge not in lines:
                adjacent[i].add(j)
                adjacent[j].add(i)

    faces = {}
    sides = defaultdict(list)
    for group in components(cells, adjacent):
        i = group[0]
        members = set(group)
        perimeter = []
        interior_traces = set()
        for cell in group:
            for a, b in edges(mesh.elements[cell]):
                edge = key(a, b)
                if sum(j in members for j, _, _ in owners[edge]) == 1:
                    perimeter.append((a, b))
                    sides[edge].append(i)
                elif edge in lines:
                    interior_traces.add(edge)
        cycle = boundary_cycle(perimeter)
        faces[i] = dict(owner=mesh.name[i], host=mesh.partition[i], side=mesh.side[i], bay=mesh.bay[i],
                        cells=group, cycle=cycle, perimeter=len(perimeter), interior_traces=sorted(interior_traces))

    return faces, sides, lines, marks


def parity(faces, sides, mode):
    """Each split of a shared edge toggles the parity of both incident faces."""
    neighbours = defaultdict(dict)
    for edge, incident in sides.items():
        if len(incident) != 2 or mode == "fixed":
            continue
        i, j = incident
        if mode == "cap" and (faces[i]["host"] == faces[j]["host"]
                              or not any("cap" in faces[k]["host"] for k in incident)):
            continue
        neighbours[i][j] = neighbours[j][i] = edge

    odd = {i for i, f in faces.items() if f["perimeter"] % 2}
    unmatched = []
    splits = []
    for group in components(faces, neighbours):
        targets = set(group) & odd
        if len(targets) % 2:
            unmatched.append(sorted(targets))
            continue
        # Pair odd faces along a spanning tree. Splitting each selected
        # edge once provides a constructive certificate for the parity equations.
        if not targets:
            continue
        root = group[0]
        parents = {root: None}
        queue = deque([root])
        while queue:
            i = queue.popleft()
            for j in sorted(neighbours[i]):
                if j not in parents:
                    parents[j] = i
                    queue.append(j)
        for i in reversed(parents):
            if i in targets and (j := parents[i]) is not None:
                splits.append(neighbours[i][j])
                targets.symmetric_difference_update((i, j))
    return dict(feasible=not unmatched, unmatched=unmatched, splits=splits)


def regular_rows(mesh, face):
    """Get the two matching ordered section rows of a one-bay tensor-product block."""
    rows = logical_rows(mesh, face)
    if rows is None or any(len(mesh.elements[i]) != 4 for i in face["cells"]):
        return None
    bottom, top = rows
    if len(bottom) != len(top) or len(bottom) != len(face["cells"]) + 1:
        return None
    actual = {frozenset(mesh.elements[i]) for i in face["cells"]}
    if any(frozenset((a, b, c, d)) not in actual for a, b, c, d in zip(bottom, bottom[1:], top[1:], top)):
        return None
    return mesh.nodes[[bottom, top]]


def modulus_interval(rows, refinement=4):
    """P1 Dirichlet energies bound span/chord modulus on a fixed triangulated surface."""
    # Refine each of the two planar facets on its original diagonal.
    cols = rows.shape[1] - 1
    t = np.arange(cols * refinement + 1) / refinement
    k = np.minimum(t.astype(int), cols - 1)
    u = (t - k)[None, :, None]
    v = np.linspace(0, 1, refinement + 1)[:, None, None]
    xyz = ((1 - np.maximum(u, v)) * rows[0, k] + np.maximum(u - v, 0) * rows[0, k + 1]
           + np.minimum(u, v) * rows[1, k + 1] + np.maximum(v - u, 0) * rows[1, k])
    ids = np.arange(xyz.shape[0] * xyz.shape[1]).reshape(xyz.shape[:2])
    a, b, c, d = (q.ravel() for q in (ids[:-1, :-1], ids[:-1, 1:], ids[1:, 1:], ids[1:, :-1]))
    tris = np.vstack([np.column_stack((a, b, c)), np.column_stack((a, c, d))])
    pts = xyz.reshape(-1, 3)[tris]
    tangents = pts[:, 1:] - pts[:, :1]
    gram = tangents @ tangents.transpose(0, 2, 1)
    area = np.linalg.norm(np.cross(tangents[:, 0], tangents[:, 1]), axis=1) / 2
    if np.any(area <= 0):
        raise ValueError("Zero-area triangle on the candidate block")
    grad = np.array([[-1, -1], [1, 0], [0, 1]])
    local = area[:, None, None] * (grad @ np.linalg.inv(gram) @ grad.T)
    matrix = coo_matrix((local.ravel(), (np.repeat(tris, 3, axis=1).ravel(), np.tile(tris, 3).ravel())),
                        shape=(ids.size, ids.size)).tocsr()

    def energy(zero, one):
        free = np.setdiff1d(ids, np.r_[zero, one])
        potential = np.zeros(ids.size)
        potential[one] = 1
        if free.size:
            potential[free] = spsolve(matrix[free][:, free], -(matrix @ potential)[free])
        return float(potential @ (matrix @ potential))

    lo = 1 / energy(ids[0], ids[-1])
    hi = energy(ids[:, 0], ids[:, -1])
    if not (0 < lo <= hi * (1 + 1e-9) and np.isfinite(hi)):
        raise ValueError(f"Inconsistent reciprocal energy bounds {lo}, {hi}")
    return min(lo, hi), max(lo, hi)



def logical_rows(mesh, face):
    """Two section sides in matching orientation. A one-node side marks a collapsed end."""
    cycle = face["cycle"]
    if not cycle or face["interior_traces"]:
        return None
    lower = [mesh.nodes[n, 2] == mesh.stations[face["bay"]] for n in cycle]
    transitions = [k for k in range(len(cycle)) if lower[k] != lower[k - 1]]
    if len(transitions) != 2:
        return None
    start = next(k for k in transitions if lower[k])
    ordered = cycle[start:] + cycle[:start]
    split = sum(lower)
    return ordered[:split], ordered[split:][::-1]


def shared_counts(mesh, faces, sides, attached, mode, reblock=()):
    """Minimise added skin-edge subdivisions at fixed exterior nodes and attached members."""
    from scipy.optimize import Bounds, LinearConstraint, milp

    changeable = []
    for edge, incident in sides.items():
        if len(incident) != 2 or edge in attached or mode == "fixed":
            continue
        i, j = incident
        cap = faces[i]["host"] != faces[j]["host"] and any("cap" in faces[k]["host"] for k in incident)
        row = faces[i]["bay"] != faces[j]["bay"]
        if mode == "all" or cap or (mode == "cap_and_rows" and row):
            changeable.append(edge)
    index = {edge: k for k, edge in enumerate(changeable)}
    variables = len(index)
    constraints, rhs = [], []
    collapsed = []
    for i, face in faces.items():
        rows = logical_rows(mesh, face)
        if rows is None:
            raise ValueError(f"Face {i} needs a different logical-side decomposition")
        lower, upper = rows
        wedge = min(len(lower), len(upper)) == 1
        if wedge:
            collapsed.append(i)
        if wedge or i in reblock:
            coeff = {index[key(a, b)]: 1 for a, b in edges(face["cycle"]) if key(a, b) in index}
            coeff[variables] = -2
            variables += 1
            constraints.append(coeff)
            rhs.append(-face["perimeter"])
            continue
        for left, right in ((list(zip(lower, lower[1:])), list(zip(upper, upper[1:]))),
                            ([(lower[0], upper[0])], [(lower[-1], upper[-1])])):
            coeff = defaultdict(int)
            for sign, chain in ((1, left), (-1, right)):
                for a, b in chain:
                    if key(a, b) in index:
                        coeff[index[key(a, b)]] += sign
            constraints.append(coeff)
            rhs.append(len(right) - len(left))
    if not variables:
        return dict(feasible=not any(rhs), splits=[], collapsed=collapsed)
    matrix = np.zeros((len(rhs), variables))
    for i, row in enumerate(constraints):
        for j, value in row.items():
            matrix[i, j] = value
    result = milp(np.r_[np.ones(len(index)), np.zeros(variables - len(index))],
                  integrality=np.ones(variables), bounds=Bounds(0, np.inf),
                  constraints=LinearConstraint(matrix, rhs, rhs))
    if result.status == 2:
        return dict(feasible=False, splits=[], collapsed=collapsed)
    if not result.success:
        raise RuntimeError(result.message)
    values = np.rint(result.x).astype(int)
    if not np.all(matrix @ values == rhs) or np.any(values < 0):
        raise ValueError("Integer solution failed the original face constraints")
    return dict(feasible=True, splits=[(e, int(values[k])) for e, k in index.items() if values[k]],
                collapsed=collapsed)


def pair_rankings(mesh, faces, sides, refinement):
    """Compare local chord allocations with fixed corner nodes, shared span edge and total columns."""
    blocks = {i: r for i, face in faces.items() if (r := regular_rows(mesh, face)) is not None}
    moduli = {i: modulus_interval(r, refinement) for i, r in blocks.items()}
    pairs = []

    def sample(rows, n):
        section = []
        for row in rows:
            arc = np.r_[0., np.cumsum(np.linalg.norm(np.diff(row, axis=0), axis=1))]
            at = np.linspace(0, arc[-1], n + 1)
            section.append(np.column_stack([np.interp(at, arc, dim) for dim in row.T]))
        ids = np.arange(2 * (n + 1)).reshape(2, -1)
        cells = np.stack((ids[0, :-1], ids[0, 1:], ids[1, 1:], ids[1, :-1]), axis=1)
        return mesh_quality(np.vstack(section), cells, ["trial"] * n)[0]

    for edge, incident in sides.items():
        if len(incident) != 2 or mesh.nodes[edge[0], 2] == mesh.nodes[edge[1], 2]:
            continue
        i, j = incident
        if i not in blocks or j not in blocks:
            continue
        baseline = [blocks[k].shape[1] - 1 for k in incident]
        total = sum(baseline)
        if total < 3:
            continue
        trials = []
        for n in range(1, total):
            counts = [n, total - n]
            bounds = []
            for patch, count in zip(incident, counts):
                lo, hi = moduli[patch]
                rho = 1 / count
                bounds.append((max(1., rho / hi, lo / rho), max(rho / lo, hi / rho)))
            trials.append(dict(counts=counts, K_lower=max(b[0] for b in bounds), K_upper=max(b[1] for b in bounds)))
        best = min(trials, key=lambda t: (t["K_upper"], abs(t["counts"][0] - baseline[0])))
        for trial in (trials[baseline[0] - 1], best):
            if "aspect_max" in trial:
                continue
            quality = [sample(blocks[k], count) for k, count in zip(incident, trial["counts"])]
            trial.update(aspect_max=max(q.aspect_max for q in quality),
                         scaled_jacobian_min=min(q.scaled_jacobian_min for q in quality),
                         skew_angle_max_deg=max(max(90 - q.angle_min, q.angle_max - 90) for q in quality))
        pairs.append(dict(faces=incident, edge=edge, modulus=[moduli[i], moduli[j]], allocations=len(trials),
                          current=trials[baseline[0] - 1], preferred=best,
                          separated=all(best["K_upper"] < t["K_lower"] for t in trials if t is not best)))
    return pairs



def bind_events(mesh, grid, faces, sides, marks, vertices, start, stop):
    """Resolve supported event identities on their exact row; retain unresolved observations."""
    incident = defaultdict(set)
    for i, f in faces.items():
        for node in f["cycle"]:
            incident[node].add(i)
    pairs = defaultdict(set)
    for edge, uses in sides.items():
        if len(uses) == 2:
            names = tuple(sorted(faces[i]["host"] for i in uses))
            if names[0] != names[1]:
                pairs[names].update(edge)
    result = []
    for source in ("constraints", "observations"):
        for event in grid[source]:
            z = event["z"]
            if not mesh.stations[start] - 1e-9 <= z <= mesh.stations[stop] + 1e-9:
                continue
            row = [n for n in vertices if abs(mesh.nodes[n, 2] - z) <= 1e-9]
            kind, feature = event["kind"], event["feature"]
            matched = []
            if kind in ("web_intersection", "web_window", "web"):
                matched = [n for n in row if any(k[:2] == ("junction", feature) and not held for k, held in marks[n])]
            elif kind == "adjacency":
                pair = tuple(sorted(feature.split("|")))
                matched = [n for n in row if n in pairs[pair]]
            elif kind == "cap_closure_contact":
                for n in row:
                    hosts = {faces[i]["host"] for i in incident[n]}
                    if feature in hosts and any("cap" in h and event["side"] in h for h in hosts):
                        matched.append(n)
            elif kind in ("blade_boundary", "forced_station", "transverse"):
                matched = row
            status = "vertices" if matched else ("unresolved_on_row" if row else "between_rows")
            if not row and source == "observations" and event["bracket"]:
                lo, hi = event["bracket"]
                tol = grid["observation_tolerance_m"]
                if any(lo - tol <= station <= hi + tol for station in mesh.stations):
                    status = "near_station"
            if matched and kind in ("blade_boundary", "forced_station", "transverse"):
                status = "station_section"
            result.append(dict(source=source, **event, status=status, nodes=sorted(matched)))
    return result


def closure_probes(geo, mesh, faces, events):
    """Compare the physical closure at straddled adjacency brackets and on triangle mid-cuts."""
    brackets = sorted({tuple(e["bracket"]) for e in events if e["status"] == "between_rows"
                       and e["kind"] == "adjacency" and CLOSURE_NAME in e["feature"].split("|")})
    samples = []
    for bracket in brackets:
        ends = []
        for z in bracket:
            runs = geo.section_at(z).shell_graph(include_solids=False).loop
            closure = next((r for r in runs if r.name == CLOSURE_NAME), None)
            ends.append(None if closure is None else np.asarray(closure.points)[[0, -1], :2])
        step = None
        if all(e is not None for e in ends):
            step = min((np.linalg.norm(ends[0] - perm, axis=1) for perm in (ends[1], ends[1][::-1])), key=sum)
        samples.append(dict(bracket_m=bracket, ends_xy_m=[e.tolist() if e is not None else None for e in ends],
                            end_displacements_mm=None if step is None else (1000 * step).tolist()))

    triangles = []
    for face in faces.values():
        if face["host"] != CLOSURE_NAME:
            continue
        for i in face["cells"]:
            cell = mesh.elements[i]
            if len(cell) != 3 or not any(mesh.z0[i] < lo <= hi < mesh.z1[i] for lo, hi in brackets):
                continue
            pts = mesh.nodes[list(cell)]
            lower = pts[:, 2] == mesh.z0[i]
            point = 0.5 * (pts[lower].mean(axis=0) + pts[~lower].mean(axis=0))
            distances = {}
            for run in geo.section_at(float(point[2])).shell_graph(include_solids=False).loop:
                xy = np.asarray(run.points)[:, :2]
                v = np.diff(xy, axis=0)
                delta = point[:2] - xy[:-1]
                lensq = (v * v).sum(axis=1)
                t = np.divide((delta * v).sum(axis=1), lensq, out=np.zeros_like(lensq), where=lensq > 0)
                gap = np.linalg.norm(delta - np.clip(t, 0, 1)[:, None] * v, axis=1).min()
                distances[run.name] = min(distances.get(run.name, np.inf), float(1000 * gap))
            nearest = min(distances, key=distances.get)
            triangles.append(dict(element=i, point_m=point.tolist(), closest=nearest, closest_mm=distances[nearest],
                                  closure_mm=distances.get(CLOSURE_NAME), angle_min_deg=mesh.element_quality["angle_min"][i]))
    return dict(brackets=samples, triangle_midcuts=triangles)


def investigate(geo, mesh, grid, z, bays, refinement):
    start = int(np.searchsorted(mesh.stations, z, side="right") - 1)
    stop = start + bays
    if start < 0 or stop >= len(mesh.stations):
        raise ValueError(f"Requested {bays} bays from {z} m extend outside the blade")
    faces, sides, lines, marks = patch_graph(mesh, start, stop)
    attached = defaultdict(set)
    for i, cell in enumerate(mesh.elements):
        if mesh.surface[i] != "skin":
            for a, b in edges(cell):
                edge = key(a, b)
                if edge in sides:
                    attached[edge].add(mesh.name[i])
    vertices = sorted({n for edge in sides for n in edge})
    odd = [i for i, f in faces.items() if f["perimeter"] % 2]
    counts = {}
    single_face_trials = []
    eligible = {edge: inc for edge, inc in sides.items() if edge not in attached}
    checks = {mode: parity(faces, eligible, mode) for mode in ("fixed", "cap", "all")}
    unsupported = [i for i, f in faces.items() if logical_rows(mesh, f) is None]
    if not unsupported:
        counts = {mode: shared_counts(mesh, faces, sides, attached, mode)
                  for mode in ("fixed", "cap", "cap_and_rows", "all")}
        if checks["all"]["feasible"] and not counts["all"]["feasible"]:
            nearby = {i for inc in sides.values() if set(inc).intersection(odd) for i in inc}
            for i in sorted(nearby - set(counts["all"]["collapsed"])):
                trial = shared_counts(mesh, faces, sides, attached, "all", reblock=(i,))
                single_face_trials.append(dict(face=i, **trial))
    events = bind_events(mesh, grid, faces, sides, marks, vertices, start, stop)
    return dict(z_m=z, rows_m=mesh.stations[start:stop + 1], odd_faces=odd, unsupported_faces=unsupported,
                vertices=[dict(node=n, xyz_m=mesh.nodes[n].tolist(), host=mesh.node_host[n],
                                    arc_m=float(mesh.node_arc[n]) if np.isfinite(mesh.node_arc[n]) else None,
                                    marks=marks[n]) for n in vertices],
                edges=[dict(nodes=e, faces=inc, traces=lines.get(e, []), attached=sorted(attached.get(e, ())))
                       for e, inc in sorted(sides.items())], faces=faces,
                events=events, physical_closure=closure_probes(geo, mesh, faces, events),
                parity=checks, counts=counts, single_face_trials=single_face_trials,
                local_count_trials=pair_rankings(mesh, faces, sides, refinement))


def reference_moduli(refinement):
    """An axial cylinder strip unrolls to a rectangle of width radius times angle."""
    cases = []
    for columns in (2, 4, 8):
        span, radius, angle = 3., 2., np.pi / 2
        t = np.linspace(0, angle, columns + 1)
        for shape in ("rectangle", "cylinder"):
            base = (np.stack((radius * np.cos(t), radius * np.sin(t), np.zeros_like(t)), axis=1)
                    if shape == "cylinder" else np.stack((radius * t, t * 0, t * 0), axis=1))
            rows = np.stack((base, base + [0, 0, span]))
            bounds = modulus_interval(rows, refinement)
            facet_reference = span / np.linalg.norm(np.diff(base, axis=0), axis=1).sum()
            if not np.allclose(bounds, facet_reference, rtol=1e-8, atol=1e-12):
                raise AssertionError((shape, bounds, facet_reference))
            cases.append(dict(shape=shape, columns=columns, estimated=bounds,
                              facet_reference=facet_reference, smooth_reference=span / (radius * angle)))
    return cases


def event_windows(stations, grid, bays):
    """Select windows touching both sides of each event bracket and one quiet span interval."""
    rows = np.asarray(stations)
    n = len(rows) - 1
    width = min(bays, n)
    touched = {0, n - 1}
    brackets = list(grid["unresolved_brackets_m"])
    for event in (*grid["constraints"], *grid["observations"]):
        brackets.append(event["bracket"] or (event["z"], event["z"]))
    for lo, hi in brackets:
        first = max(0, int(np.searchsorted(rows, lo - 1e-9, side="left")) - 1)
        last = min(n - 1, int(np.searchsorted(rows, hi + 1e-9, side="right")) - 1)
        touched.update(range(first, last + 1))
    starts = {min(j, n - width) for j in touched}
    # Include an event-free control window if the topology admits one.
    quiet = sorted(set(range(n)) - touched)
    for interval in sorted(np.split(quiet, np.flatnonzero(np.diff(quiet) != 1) + 1),
                           key=lambda indices: len(indices), reverse=True):
        if len(interval) >= width:
            starts.add(int(interval[(len(interval) - width) // 2]))
            break
    return [(float(rows[j]), width) for j in sorted(starts)]


def window_summary(window, mesh):
    """Retain measured skin quality and blockers for matrix comparisons."""
    faces = window["faces"].values()
    ids = [i for f in faces for i in f["cells"]]
    quality = {}
    for arity in (3, 4):
        group = [i for i in ids if len(mesh.elements[i]) == arity]
        if group:
            stats = quality_stats(mesh, group, arity)
            metrics = stats["metrics"]
            quality[str(arity)] = dict(cells=stats["count"], min_scaled_jacobian=metrics["scaled_jacobian"]["worst"],
                                       max_aspect=metrics["aspect"]["worst"], aspect_p95=metrics["aspect"]["tail"],
                                       max_corner_skew_deg=stats["skew_angle_max_deg"],
                                       max_equiangle_skew=metrics["skew"]["worst"],
                                       max_neighbour_volume_ratio=metrics["volume_ratio"]["worst"],
                                       shell_volume_m3=stats["shell_volume_m3"])
    return dict(rows_m=window["rows_m"], faces=len(window["faces"]), odd_faces=window["odd_faces"],
                unsupported_faces=window["unsupported_faces"], skin_quality=quality,
                fixed_counts_feasible=window["counts"].get("fixed", {}).get("feasible"),
                events=[{k: v for k, v in e.items() if k != "nodes"} for e in window["events"]],
                physical_closure=window["physical_closure"], regular_pairs_ranked=len(window["local_count_trials"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--keys", nargs="+", help="catalogue tokens (default: all concepts in the fixture)")
    parser.add_argument("--fixture", choices=("gallery", "constant"), default="gallery")
    parser.add_argument("--h", type=float, default=MESH_H)
    parser.add_argument("--z", type=float, nargs="+", help="explicit window starts in metres (default: topology events and a control)")
    parser.add_argument("--bays", type=int, default=2)
    parser.add_argument("--refinement", type=int, default=4, help="P1 subdivisions per original element edge")
    parser.add_argument("--summary", action=argparse.BooleanOptionalAction,
                        help="compact results (default for automatic windows; --no-summary keeps the full graphs)")
    args = parser.parse_args()
    if args.bays < 1 or args.refinement < 1 or args.h <= 0:
        parser.error("bays, refinement and target spacing must be positive")
    report = dict(refinement=args.refinement, benchmarks=reference_moduli(args.refinement), cases=[])
    compact = args.z is None if args.summary is None else args.summary
    for concept in args.keys or (KEYS if args.fixture == "gallery" else SYSTEM_TYPE_KEYS):
        geo = build_fixture(concept, args.fixture)
        mesh = shell_mesh(geo, h=args.h, strict=True)
        grid = topology_grid(geo, mesh=mesh)
        selected = (event_windows(mesh.stations, grid, args.bays) if args.z is None
                    else [(z, args.bays) for z in args.z])
        windows = []
        for z, bays in selected:
            window = investigate(geo, mesh, grid, z, bays, args.refinement)
            windows.append(window_summary(window, mesh) if compact else window)
        uncovered = [event for event in (*grid["constraints"], *grid["observations"])
                     if not any(w["rows_m"][0] - 1e-9 <= event["z"] <= w["rows_m"][-1] + 1e-9 for w in windows)]
        report["cases"].append(dict(concept=concept, fixture=args.fixture, h_m=args.h, cells=len(mesh.elements),
                                    uncovered_events=uncovered,
                                    unresolved_brackets_m=grid["unresolved_brackets_m"], windows=windows))
        print(f"{concept}: {len(windows)} windows", flush=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
