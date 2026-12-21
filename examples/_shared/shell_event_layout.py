"""Finite-element surface coordinates and local quadrangulation with fixed exterior nodes."""

from __future__ import annotations

from collections import defaultdict
from itertools import combinations

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from _shared.surface_harmonic import grid_modulus, potential, stiffness

from _shared.shell_event_chart import TrialBlocked
from _shared.shell_patch_audit import edges, key


def oriented(lines, i):
    line = lines[abs(i) - 1]
    return line if i > 0 else line[::-1]


def strip_sides(graph, face):
    """Bottom, increasing span side, top, decreasing span side in cyclic order."""
    groups = []
    for i in face:
        line = oriented(graph.lines, i)
        dz = line[-1][0] - line[0][0]
        sense = int(np.sign(dz))
        if not groups or groups[-1][0] != sense:
            groups.append((sense, []))
        groups[-1][1].append(i)
    if len(groups) > 1 and groups[-1][0] == groups[0][0]:
        groups[0][1][:0] = groups.pop()[1]
    if len(groups) != 4:
        return None
    start = next((k for k, g in enumerate(groups) if g[0] == 0 and groups[(k + 1) % 4][0] == 1), None)
    if start is None:
        return None
    groups = groups[start:] + groups[:start]
    if [k for k, _ in groups] != [0, 1, 0, -1]:
        return None
    return [v for _, v in groups]


def polyline(lines, indices):
    return np.asarray(
        [p for i in indices for p in oriented(lines, i)[:-1]] + [oriented(lines, indices[-1])[-1]]
    )


def strip_geometry(section, graph, sides, n=8):
    right = polyline(graph.lines, sides[1])
    left = polyline(graph.lines, sides[3])[::-1]
    # The tile cycles in this chart go from PS to SS on the bottom.
    zs = np.linspace(left[0, 0], left[-1, 0], n + 1)
    low = np.interp(zs, left[:, 0], left[:, 1])
    high = np.interp(zs, right[:, 0], right[:, 1])
    xyz = np.array(
        [[section(z).point(q) for q in np.linspace(a, b, n + 1)] for z, a, b in zip(zs, low, high)]
    )
    return grid_modulus(xyz)


def allocation(graph, section, transition=None):
    """Minimise total splits subject to exterior, opposite counts and parity, then rank by modulus."""
    n = len(graph.lines)
    uses = np.zeros(n, int)
    regular = {}
    for j, face in enumerate(graph.faces):
        for i in face:
            uses[abs(i) - 1] += 1
        sides = strip_sides(graph, face)
        if sides and j != transition:
            regular[j] = (sides, strip_geometry(section, graph, sides))

    def vector(group):
        return np.bincount([abs(i) - 1 for i in group], minlength=n)

    # Include an integer half-perimeter for every face.
    nf = len(graph.faces)
    lower = np.r_[np.ones(n), np.full(nf, 1)]
    upper = np.r_[np.where(uses == 1, 1.0, np.inf), np.full(nf, np.inf)]
    mat = []
    lo = []
    hi = []

    def constraint(row, a, b):
        mat.append(row)
        lo.append(a)
        hi.append(b)

    for j, face in enumerate(graph.faces):
        row = np.r_[vector(face), np.zeros(nf)]
        row[n + j] = -2
        parity = int(j == transition)
        constraint(row, parity, parity)

    def solve():
        res = milp(
            np.r_[np.ones(n), np.zeros(nf)],
            integrality=np.ones(n + nf),
            bounds=Bounds(lower, upper),
            constraints=LinearConstraint(mat, lo, hi),
        )
        if res.status == 2:
            return None
        if not res.success:
            raise TrialBlocked(res.message)
        v = np.rint(res.x)
        if np.any(np.asarray(mat) @ v < np.array(lo) - 1e-7) or np.any(
            np.asarray(mat) @ v > np.array(hi) + 1e-7
        ):
            raise TrialBlocked("Rounded allocation failed its constraints")
        return v[:n].astype(int)

    if solve() is None:
        raise TrialBlocked("No common integer counts with the fixed exterior parity")
    # A column can terminate inside a transition face. Preserve the maximum
    # possible number of tensor-product faces on this small local graph.
    structured = tuple(regular)
    for released_count in range(len(structured) + 1):
        for released in combinations(structured, released_count):
            del mat[nf:], lo[nf:], hi[nf:]
            for j in structured:
                if j in released:
                    continue
                sides, _ = regular[j]
                for a, b in ((0, 2), (1, 3)):
                    constraint(np.r_[vector(sides[a]) - vector(sides[b]), np.zeros(nf)], 0, 0)
            counts = solve()
            if counts is not None:
                break
        if counts is not None:
            break
    regular = {j: v for j, v in regular.items() if j not in released}
    base = counts.copy()
    # Use the minimum feasible total as the resolution budget. Minimax ranking
    # at this budget cannot improve by creating arbitrarily many short edges.
    constraint(np.r_[np.ones(n), np.zeros(nf)], 0, sum(base))

    def score(c):
        worst = 1.0
        for sides, (lower_modulus, upper_modulus) in regular.values():
            ratio = (vector(sides[1]) @ c) / (vector(sides[0]) @ c)
            worst = max(worst, upper_modulus / ratio, ratio / lower_modulus)
        return worst

    limit = score(base)
    low, high = 1.0, limit
    for _ in range(14 if regular and limit > 1.001 else 0):
        mid = (low + high) / 2
        size = len(mat)
        for sides, (L, U) in regular.values():
            span, chord = vector(sides[1]), vector(sides[0])
            constraint(np.r_[span - U / mid * chord, np.zeros(nf)], 0, np.inf)
            constraint(np.r_[span - mid * L * chord, np.zeros(nf)], -np.inf, 0)
        trial = solve()
        del mat[size:], lo[size:], hi[size:]
        if trial is None:
            low = mid
        else:
            high = mid
            counts = trial
    return (
        counts,
        {j: s for j, (s, _) in regular.items()},
        dict(
            initial_K=limit,
            selected_K=score(counts),
            modulus_bounds={str(j): v[1] for j, v in regular.items()},
            counts=counts.tolist(),
            reblocked_faces=list(released),
        ),
    )


def det(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def triangulate(poly, xy):
    """Ear clipping with fixed collinear boundary subdivisions, preferring wide ears."""
    cycle = list(poly)
    coords = xy(cycle)
    if np.sum(det(coords, np.roll(coords, -1, axis=0))) < 0:
        cycle.reverse()
    eps = np.finfo(float).eps * max(np.ptp(coords, axis=0)) ** 2 * 16
    result = []
    while len(cycle) > 3:
        choices = []
        for j, b in enumerate(cycle):
            a, c = cycle[j - 1], cycle[(j + 1) % len(cycle)]
            t = xy([a, b, c])
            u = np.roll(t, -1, axis=0) - t
            area = det(u[0], -u[2])
            if area <= eps:
                continue
            remaining = xy([v for v in cycle if v not in (a, b, c)])
            if np.any(np.min(det(u, remaining[:, None, :] - t), axis=1) >= -eps):
                continue
            choices.append((area / np.max(np.linalg.norm(u, axis=1)) ** 2, j, (a, b, c)))
        if not choices:
            raise TrialBlocked("Boundary polygon has no positive ear")
        _, j, t = max(choices)
        result.append(t)
        cycle.pop(j)
    result.append(tuple(cycle))
    return result


def fill_polygon(poly, xy, insert):
    """Quadrangulate an even boundary via paired triangles and interior-only split edges."""
    tris = triangulate(poly, xy)
    if len(poly) % 2:
        ears = [
            t for t in tris if sum(key(a, b) in {key(c, d) for c, d in edges(poly)} for a, b in edges(t)) >= 2
        ]

        # Leave one actual closure triangle. Choose the ear with the widest minimum angle.
        def shape(t):
            a, b, c = xy(t)
            return (
                abs(det(b - a, c - a))
                / max(np.linalg.norm(a - b), np.linalg.norm(b - c), np.linalg.norm(c - a)) ** 2
            )

        ear = max(ears, key=shape)
        centre = next(
            n for n in ear if poly[poly.index(n) - 1] in ear and poly[(poly.index(n) + 1) % len(poly)] in ear
        )
        rest = [n for n in poly if n != centre]
        return [ear] + (fill_polygon(rest, xy, insert) if len(rest) >= 4 else [])
    incident = defaultdict(list)
    for j, t in enumerate(tris):
        for a, b in edges(t):
            incident[key(a, b)].append(j)
    neighbours = defaultdict(list)
    for e, js in incident.items():
        if len(js) == 2:
            a, b = js
            neighbours[a].append((b, e))
            neighbours[b].append((a, e))
    parent = {0: None}
    order = [0]
    for j in order:
        for k, e in neighbours[j]:
            if k not in parent:
                parent[k] = (j, e)
                order.append(k)
    odd = set(range(len(tris)))
    splits = set()
    for j in reversed(order[1:]):
        if j in odd:
            k, e = parent[j]
            splits.add(e)
            odd.symmetric_difference_update([j, k])
    if odd:
        raise TrialBlocked("Odd boundary in transition polygon")
    divided = [{key(a, b) for a, b in edges(t)} & splits for t in tris]
    merged = set()
    result = []
    for e in sorted(splits):
        j, k = incident[e]
        if len(divided[j]) != 1 or len(divided[k]) != 1:
            continue
        links = {a: b for t in (tris[j], tris[k]) for a, b in edges(t) if key(a, b) != e}
        a = e[0]
        quad = [a]
        for _ in range(3):
            quad.append(links[quad[-1]])
        pts = xy(quad)
        v = np.roll(pts, -1, axis=0) - pts
        if np.min(det(v, np.roll(v, -1, axis=0))) > 0:
            merged.update((j, k))
            result.append(tuple(quad))
    midpoints = {}
    for j, t in enumerate(tris):
        if j in merged:
            continue
        ring = []
        for a, b in edges(t):
            ring.append(a)
            e = key(a, b)
            if e in splits:
                if e not in midpoints:
                    midpoints[e] = insert(xy(e).mean(axis=0))
                ring.append(midpoints[e])
        if len(ring) == 6:
            centre = insert(xy(t).mean(axis=0))
            result.extend((ring[k], ring[k + 1], centre, ring[k - 1]) for k in (0, 2, 4))
        else:
            pts = xy(ring)
            inside = [
                insert(0.45 * p + 0.1 * pts[k - 1] + 0.1 * pts[(k + 1) % 4] + 0.35 * pts.mean(axis=0))
                for k, p in enumerate(pts)
            ]
            result.extend((ring[k], ring[(k + 1) % 4], inside[(k + 1) % 4], inside[k]) for k in range(4))
            result.append(tuple(inside))
    return result


def harmonic_positions(local, quads, boundary, to_reference, lift, refinement=3):
    """Invert boundary-constrained harmonic coordinates on a refined physical surface."""
    corners = sorted({n for cell in quads for n in cell})
    inside = sorted(set(corners) - set(boundary))
    if not inside:
        return {}
    # Integer barycentric labels weld the two traversals of every refined
    # edge, independently of coordinate scale and floating point rounding.
    points, physical, triangles = [], [], []
    index = {}
    corners_xyz = {n: lift(local[n]) for n in corners}

    def point(nodes, weights):
        label = tuple(sorted((n, w) for n, w in zip(nodes, weights) if w))
        if label not in index:
            index[label] = len(points)
            points.append(sum(w * local[n] for n, w in label) / refinement)
            physical.append(sum(w * corners_xyz[n] for n, w in label) / refinement)
        return index[label]

    fixed = {point((a, b), (refinement - i, i)) for a, b in edges(boundary) for i in range(refinement + 1)}
    for cell in quads:
        for j in range(1, len(cell) - 1):
            nodes = cell[0], cell[j], cell[j + 1]
            ids = {
                (i, k): point(nodes, (refinement - i - k, i, k))
                for i in range(refinement + 1)
                for k in range(refinement + 1 - i)
            }
            for i in range(refinement):
                for k in range(refinement - i):
                    triangles.append((ids[i, k], ids[i + 1, k], ids[i, k + 1]))
                    if i + k + 1 < refinement:
                        triangles.append((ids[i + 1, k], ids[i + 1, k + 1], ids[i, k + 1]))
    ref = np.array([to_reference(p) for p in points])
    xyz = np.asarray(physical)
    tri = np.asarray(triangles)
    matrix = stiffness(xyz, tri)
    fixed = np.array(sorted(fixed))
    flat = potential(matrix, fixed, ref[fixed])
    p = flat[tri]
    d = p[:, 1:] - p[:, :1]
    orig = ref[tri]
    od = orig[:, 1:] - orig[:, :1]
    jac = det(d[:, 0], d[:, 1])
    orig_jac = det(od[:, 0], od[:, 1])
    if np.any(jac * orig_jac <= 0):
        raise TrialBlocked("Fold in boundary-constrained harmonic coordinates")
    moved = {}
    for n in inside:
        delta = to_reference(local[n]) - p[:, 0]
        v = det(delta, d[:, 1]) / jac
        w = det(d[:, 0], delta) / jac
        weight = np.c_[1 - v - w, v, w]
        i = int(np.argmax(weight.min(axis=1)))
        if min(weight[i]) < -1e-7:
            raise TrialBlocked("Inverse harmonic coordinate outside the patch")
        moved[n] = weight[i] @ np.asarray(points)[tri[i]]
    return moved


def assemble_layout(graph, section, counts, regular, mesh):
    """Build each shared edge once and use the same cells for both placements."""
    ref_to_id = dict(graph.exterior)
    local = {i: np.array(p) for p, i in ref_to_id.items()}
    chart_scale = section(next(iter(ref_to_id))[0]).width
    # Use physical distance units in ear and quality comparisons.
    scale = np.array([1.0, chart_scale])

    def xy(ids):
        return np.array([local[i] for i in ids]) * scale

    first_new = max(len(mesh.nodes), max(local) + 1)

    def register(p):
        k = tuple(np.round(p, 13))
        if k not in ref_to_id:
            i = first_new + len(local) - len(graph.exterior)
            ref_to_id[k] = i
            local[i] = np.asarray(p)
        return ref_to_id[k]

    def lift(p):
        return section(float(p[0])).point(p[1])

    lines = []
    for curve, count in zip(graph.lines, counts):
        arr = np.array(curve)
        pts = np.array([lift(p) for p in arr])
        dist = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
        pos = np.linspace(0, dist[-1], count + 1)
        lines.append([register(p) for p in np.stack([np.interp(pos, dist, col) for col in arr.T], axis=1)])

    def chain(group):
        return [n for i in group for n in oriented(lines, i)[:-1]] + [oriented(lines, group[-1])[-1]]

    groups = []
    moved = {}
    blocks = []
    for j, face in enumerate(graph.faces):
        boundary = chain(face)[:-1]
        reference = lambda p: p * scale
        if j in regular:
            sides = regular[j]
            bottom, right, top, left = map(chain, sides)
            top = top[::-1]
            left = left[::-1]
            right_curve = polyline(graph.lines, sides[1])
            left_curve = polyline(graph.lines, sides[3])[::-1]

            def limits(z):
                return tuple(np.interp(z, c[:, 0], c[:, 1]) for c in (left_curve, right_curve))

            def reference(p):
                z, q = p
                a, b = limits(z)
                return np.array(
                    [(z - local[bottom[0]][0]) / (local[top[0]][0] - local[bottom[0]][0]), (q - a) / (b - a)]
                )

            rows = [bottom]
            for k, (a, b) in enumerate(zip(left[1:-1], right[1:-1]), 1):
                row = [a]
                f = k / (len(left) - 1)
                for d, u in zip(bottom[1:-1], top[1:-1]):
                    g = (1 - f) * reference(local[d])[1] + f * reference(local[u])[1]
                    z = (1 - g) * local[a][0] + g * local[b][0]
                    low, hi = limits(z)
                    row.append(register((z, low + g * (hi - low))))
                rows.append(row + [b])
            rows.append(top)
            cells = [
                (a, b, c, d)
                for lower, upper in zip(rows, rows[1:])
                for a, b, c, d in zip(lower, lower[1:], upper[1:], upper)
            ]
        else:
            cells = fill_polygon(boundary, xy, lambda p: register(p / scale))
        groups.append(cells)
        try:
            update = harmonic_positions(local, cells, boundary, reference, lift)
            moved.update(update)
            blocks.append(dict(face=j, regular=j in regular, interior=len(update)))
        except (TrialBlocked, np.linalg.LinAlgError) as exc:
            blocks.append(dict(face=j, regular=j in regular, blocked=str(exc)))
    return local, {**local, **moved}, groups, blocks
