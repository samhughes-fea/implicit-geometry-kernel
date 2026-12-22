"""Subdivide a continuing cap at the measured loss of its adjacent closure."""

from functools import lru_cache
from itertools import combinations
from typing import NamedTuple

import numpy as np

from implicit_geometry_kernel.mesh.quality.jacobian import linear_jacobian_quality
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES
from _shared.shell_event_chart import TrialBlocked, point_key
from _shared.shell_event_layout import det, fill_polygon
from _shared.shell_event_quality import outline
from _shared.shell_patch_audit import CLOSURE_NAME


def loss_corner(graph, z, side):
    """Find the cap corner by incidence with a closure face ending at this event."""
    z = point_key(z, 0)[0]
    terminal = set()
    continuing = set()
    for owner, face in zip(graph.owners, graph.faces):
        if owner[0] != CLOSURE_NAME:
            continue
        vertices = {p for i in face for p in graph.lines[abs(i) - 1]}
        last = max(p[0] for p in vertices)
        if last == z:
            terminal.update(map(abs, face))
        elif last > z:
            continuing.update(p for p in vertices if p[0] == z)
    hits = set()
    for j, (owner, face) in enumerate(zip(graph.owners, graph.faces)):
        if owner[1] != side or not owner[0].startswith("spar_cap_"):
            continue
        if not any(p[0] > z for i in face for p in graph.lines[abs(i) - 1]):
            continue
        for i in terminal.intersection(map(abs, face)):
            line = graph.lines[i - 1]
            if line[0][0] != line[-1][0]:
                hits.update((j, p) for p in (line[0], line[-1]) if p[0] == z and p not in continuing)
    if len(hits) != 1:
        raise TrialBlocked(f"Found {len(hits)} continuing cap corners at the closure loss")
    return hits.pop()


def perimeter(cells):
    """Recover the oriented single boundary cycle from the previous fill."""
    boundary = outline(cells)
    following = dict(boundary.keys())
    if not following or len(following) != sum(boundary.values()):
        raise TrialBlocked("Cap boundary branches or repeats an edge")
    ring = [min(following)]
    while ring[-1] in following:
        ring.append(following.pop(ring[-1]))
    if ring[-1] != ring[0] or following:
        raise TrialBlocked("Expected a single closed cap perimeter")
    return ring[:-1]


def split_rings(ring, end_index, middle):
    """Walk the cut in opposite directions to close the two subpatches."""
    return ring[: end_index + 1] + middle[::-1], [ring[0]] + middle + ring[end_index:]


def quad_scores(points, cells):
    """Screen for physical edge collapse before ranking by scaled Jacobian."""
    pts = points[np.asarray(cells)]
    lengths = np.linalg.norm(np.roll(pts, -1, axis=1) - pts, axis=2)
    quality = linear_jacobian_quality(points, cells)["scaled_jacobian"]
    return np.where(lengths.min(axis=1) > DEFAULT_TOLERANCES.coincident, quality, -np.inf)


def best_quads(ring, uv, xyz):
    """Maximise the minimum 3D scaled Jacobian of a vertex-only convex quad partition.

    Every quad incident to the closing edge leaves three smaller polygons.
    Odd edge-index gaps give each subpolygon an even vertex count. Convex
    positive turns in the oriented chart exclude inverted pieces.
    """
    n = len(ring)
    if n < 4 or n % 2:
        return None
    chart = np.array([uv[i] for i in ring])
    points = np.array([xyz[i] for i in ring])
    chart -= chart[0]
    sense = np.sign(sum(det(chart, np.roll(chart, -1, axis=0))))
    ids = np.array([c for c in combinations(range(n), 4) if all(g % 2 for g in np.diff(c))])
    d = np.roll(chart[ids], -1, axis=1) - chart[ids]
    ids = ids[np.all(sense * det(d, np.roll(d, -1, axis=1)) > 0, axis=1)]
    if not len(ids):
        return None
    quality = quad_scores(points, ids)
    scores = {tuple(c): float(q) for c, q in zip(ids, quality) if q > 0}

    @lru_cache(None)
    def solve(i, l):
        if l == i + 1:
            return (1.0, ())
        best = None
        for j in range(i + 1, l - 1, 2):
            for k in range(j + 1, l, 2):
                quad = (i, j, k, l)
                if quad not in scores:
                    continue
                children = [solve(a, b) for a, b in zip(quad, quad[1:])]
                if any(v is None for v in children):
                    continue
                score = min(scores[quad], *(v[0] for v in children))
                if best is None or score > best[0]:
                    cells = (tuple(ring[t] for t in quad),) + tuple(c for v in children for c in v[1])
                    best = score, cells
        return best

    return solve(0, n - 1)


def area(ring, uv):
    points = np.array([uv[n] for n in ring]) - uv[ring[0]]
    return det(points, np.roll(points, -1, axis=0)).sum()


def templates(ring, uv, physical, lift, scale, first, *, pairing=True):
    """Compare boundary-only quads, a fan about an interior node, and paired triangles."""
    options = []
    if (solution := best_quads(ring, uv, physical)) is not None:
        options.append((*solution, {}, "boundary"))
    coords = np.array([uv[i] for i in ring])
    centred = coords - coords[0]
    products = det(centred, np.roll(centred, -1, axis=0))
    centroid = coords[0] + (products[:, None] * (centred + np.roll(centred, -1, axis=0))).sum(axis=0) / (
        3 * products.sum()
    )

    def consider(cells, added, method):
        positions = {**uv, **added}
        polygons = np.array([[positions[n] for n in c] for c in cells])
        d = np.roll(polygons, -1, axis=1) - polygons
        if np.any(det(d, np.roll(d, -1, axis=1)) <= 0):
            return
        ids = sorted({n for c in cells for n in c})
        idx = {n: j for j, n in enumerate(ids)}
        xyz = np.array([physical[i] if i in physical else lift(positions[i]) for i in ids])
        conn = [[idx[i] for i in c] for c in cells]
        score = min(quad_scores(xyz, conn))
        if score > 0:
            options.append((float(score), cells, added, method))

    for centre in (centroid, coords.mean(axis=0)):
        for i in (0, 1):
            cells = [
                (ring[k], ring[(k + 1) % len(ring)], ring[(k + 2) % len(ring)], first) for k in range(i, len(ring), 2)
            ]
            consider(cells, {first: centre}, "fan")

    if not pairing:
        return max(options, key=lambda v: v[0]) if options else None

    placed = dict(uv)

    def xy(ids):
        return np.array([placed[i] for i in ids]) * scale

    def insert(p):
        i = first + len(placed) - len(uv)
        placed[i] = p / scale
        return i

    try:
        cells = fill_polygon(ring, xy, insert)
    except TrialBlocked:
        pass
    else:
        consider(cells, {n: p for n, p in placed.items() if n not in uv}, "paired triangles")
    return max(options, key=lambda v: v[0]) if options else None


def fill_half(ring, uv, physical, lift, scale, first):
    """Allow one additional interior diagonal if the long half needs more than one block."""
    best = templates(ring, uv, physical, lift, scale, first)
    for i in range(len(ring)):
        for j in range(i + 3, len(ring), 2):
            if len(ring) - j + i < 3:
                continue
            a, b = ring[i : j + 1], ring[j:] + ring[: i + 1]
            if min(area(a, uv), area(b, uv)) <= 0:
                continue
            left = templates(a, uv, physical, lift, scale, first, pairing=False)
            if left is None or (best and left[0] <= best[0]):
                continue
            right = templates(b, uv, physical, lift, scale, first + len(left[2]), pairing=False)
            if right is None:
                continue
            score = min(left[0], right[0])
            if best is None or score > best[0]:
                best = score, list(left[1]) + list(right[1]), {**left[2], **right[2]}, left[3] + " + " + right[3]
    return best


class Subdivision(NamedTuple):
    min_jacobian: float
    cells: list
    cut: list
    added: dict
    methods: list
    pieces: list
    endpoint_count: int
    feasible_routes: int


def subdivide(ring, anchor, uv, xyz, lift, foot_q, next_node, width):
    """Connect the loss corner to a perimeter node, fixing both sides of the selected cut."""
    if len(ring) % 2:
        raise TrialBlocked("An odd cap perimeter cannot bound an all-quad subdivision")
    clockwise = area(ring, uv) < 0
    if clockwise:
        ring = ring[::-1]
    p = ring.index(anchor)
    ring = ring[p:] + ring[:p]
    rows = [uv[i][0] for i in ring]
    ends = min(rows), max(rows)
    options = []
    tested = 0
    for pos in range(2, len(ring) - 1):
        end = ring[pos]
        z, q = uv[end]
        if z not in ends and q != foot_q:
            continue
        tested += 1
        start_uv, end_uv = uv[anchor], uv[end]
        midpoint = (start_uv + end_uv) / 2
        candidates = [[midpoint]] if pos % 2 == 0 else [[]]
        # Turn the cut across the section first, at the span of the event.
        # Compare a half-width step with one matching the shorter incident
        # boundary edge in physical length.
        near = min(np.linalg.norm(xyz[anchor] - xyz[n]) for n in (ring[1], ring[-1]))
        delta = end_uv[1] - start_uv[1]
        if delta and start_uv[0] != end_uv[0]:
            for step in sorted({abs(delta) / 2, min(abs(delta) / 2, near / width)}):
                across = start_uv + np.array([0, np.sign(delta) * step])
                candidates.append([across] if pos % 2 == 0 else [across, (across + end_uv) / 2])
        for interior_points in candidates:
            local = {n: uv[n] for n in ring}
            points = dict(xyz)
            middle = list(range(next_node, next_node + len(interior_points)))
            for i, pt in zip(middle, interior_points):
                local[i] = pt
                points[i] = lift(pt)
            halves = split_rings(ring, pos, middle)
            if any(area(h, local) <= 0 for h in halves):
                continue
            cells, methods, scores, pieces = [], [], [], []
            added = {i: local[i] for i in middle}
            for half in halves:
                solution = fill_half(half, local, points, lift, np.array([1.0, width]), next_node + len(added))
                if solution is None:
                    break
                score, quads, interior, method = solution
                scores.append(score)
                cells.extend(quads)
                added.update(interior)
                methods.append(method)
                pieces.append((half, quads))
            else:
                if outline(cells) == outline([ring]):
                    if clockwise:
                        pieces = [(half[::-1], [q[::-1] for q in block]) for half, block in pieces]
                        cells = [q for _, block in pieces for q in block]
                    options.append((min(scores), cells, [anchor] + middle + [end], added, methods, pieces))
    if not options:
        raise TrialBlocked(f"No positive two-block fill across {tested} candidate cuts")
    return Subdivision(*max(options, key=lambda v: v[0]), tested, len(options))
