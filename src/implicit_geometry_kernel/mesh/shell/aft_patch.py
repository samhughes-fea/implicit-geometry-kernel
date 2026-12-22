"""Skin patches bounded by the surviving web and the two sides of a closing aft face."""
from __future__ import annotations

from collections import defaultdict
import math

import numpy as np

from implicit_geometry_kernel.blade.section_curves import foot_on_both, member_curve, ring_curve
from implicit_geometry_kernel.blade.topology.map_walk import _chord_fracs
from implicit_geometry_kernel.blade.trailing_edge import CLOSURE_NAME
from implicit_geometry_kernel.mesh.quality.jacobian import linear_jacobian_quality
from implicit_geometry_kernel.mesh.quality.metrics import element_quality
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

_U_TOL = DEFAULT_TOLERANCES.solve


def _true_intervals(mask):
    """Half-open runs of true entries, including a run at either end."""
    padded = np.r_[False, mask, False]
    edges = np.flatnonzero(padded[1:] != padded[:-1])
    return zip(edges[::2], edges[1::2])


def _guide_intersection(u, x, target, lower, upper, expected, cut, curve):
    """Intersect the chord station with the skin inside this open arc interval."""
    hits = np.flatnonzero((x[:-1] != x[1:]) & ((x[:-1] - target) * (x[1:] - target) <= 0))
    t = (target - x[hits]) / (x[hits + 1] - x[hits])
    locations = u[hits] + t * (u[hits + 1] - u[hits])
    for i in np.argsort(abs(locations - expected)):
        k = hits[i]
        loc = locations[i]
        if curve is not None:
            from scipy.optimize import brentq

            def residual(v):
                return _chord_fracs(cut, curve.at_fraction(v)[None, :])[0] - target

            if residual(u[k]) * residual(u[k + 1]) > 0:
                continue
            loc = brentq(residual, u[k], u[k + 1])
        if lower + _U_TOL < loc < upper - _U_TOL:
            return float(loc)
    return None


def _inboard_foot_guides(geo, zs, loops, web_names, real, lines, web_src, smooth):
    """Continue each entering aft web foot at its seed x/c on its own skin.

    Use the ring order at the seed to identify webs aft of a surviving web.
    Intersect each inboard midsurface in its section frame. The closest
    intersection in the same bay disambiguates flatbacks and rounded skins.
    """
    guides: list[dict] = [{} for _ in loops]
    seeds = []
    for web in web_names:
        pair = tuple(("junction", web, end) for end in (0, 1))
        live = np.array([all(k in at for k in pair) for at in real])
        for start, stop in _true_intervals(~live):
            if stop < len(real):
                seeds.append((stop, start, pair))
    sections = {}
    for first, start, pair in sorted(seeds):
        at = real[first]
        lo, hi = sorted(at[key] for key in pair)
        surviving = [at[k] for k in real[first - 1].keys() & at.keys() if k[1] in web_names]
        if not surviving or not (lo < min(surviving) and max(surviving) < hi):
            continue
        for j in range(start, first + 1):
            if j not in sections:
                cut = geo.section_at(zs[j])
                curve = ring_curve(loops[j].points) if smooth else None
                sections[j] = (cut, curve, _chord_fracs(cut, loops[j].points))
        for key in pair:
            cut, curve, x = sections[first]
            target = np.interp(at[key], loops[first].u, x)
            if curve is not None:
                web = member_curve(web_src[first, key[1]][0].points)
                seed = foot_on_both(curve, web, curve.at_fraction(at[key]))
                target = _chord_fracs(cut, seed[None, :])[0]
            for j in range(first - 1, start - 1, -1):
                cut, curve, x = sections[j]
                expected = lines[j][key]
                fixed = real[j] | guides[j]
                before = [(lines[first][k], v) for k, v in fixed.items() if lines[first][k] < at[key]]
                after = [(lines[first][k], v) for k, v in fixed.items() if lines[first][k] > at[key]]
                ref_lo, lower = max(before, default=(0.0, 0.0))
                ref_hi, upper = min(after, default=(1.0, 1.0))
                loc = _guide_intersection(loops[j].u, x, target, lower, upper, expected, cut, curve)
                if loc is None:
                    loc = float(np.interp(at[key], [ref_lo, ref_hi], [lower, upper]))
                guides[j][key] = loc
    return guides


def _narrow_strip_rows(zs, loops, breaks, counts, affected, face, retired, guides, physical_face, h,
                       *, topology_events=(), grade_guides=True):
    """Grade span rows where real aft boundaries squeeze chordwise edges.

    A narrow row sets the first step. As the strip opens, its edge demand
    allows the next step to grow. The floor bounds the refinement imposed
    on the other patches sharing the row.
    """
    # Phase 2: Extract event brackets for span pitch grading
    event_brackets = [event.bracket for event in topology_events 
                      if event.bracket is not None and event.kind in ('cap_closure_contact', 'web_intersection')]
    
    active = np.flatnonzero(affected)
    if not active.size:
        return []
    width = np.full(counts.shape, np.inf)
    for j, (loop, row) in enumerate(zip(loops, breaks)):
        guide_keys = set().union(*guides[max(0, j - 1):j + 2])
        for k in active:
            if counts[j, k] == 0:
                continue
            if k in retired[j] or k + 1 in retired[j]:
                continue
            a, b = row[k:k + 2]
            if k in face[j] and a[0] not in guide_keys and b[0] not in guide_keys:
                continue
            width[j, k] = (b[1] - a[1]) * loop.length / counts[j, k]
    extra: list[float] = []
    for j, (a, b) in enumerate(zip(zs, zs[1:])):
        if not (physical_face[j] or physical_face[j + 1] or guides[j]):
            continue
        dz = b - a
        lo, hi = width[j], width[j + 1]
        wmin = np.minimum(lo, hi)
        needs = (wmin > 0) & (dz > 100 * wmin)
        
        # Phase 2: Insert additional rows near topology events to limit pitch ratios
        # Limit adjacent span pitch to 1.5:1 within 0.15m of topology anchors
        mid_z = (a + b) / 2
        for event_lo, event_hi in event_brackets:
            event_z = (event_lo + event_hi) / 2
            if abs(mid_z - event_z) < 0.15 and dz > 0.05:
                # Insert a row to break the bay into smaller steps
                if dz > 0.08:  # Only if bay is wide enough for two steps
                    extra.append((a + b) / 2)
                break
        
        if not needs.any():
            if grade_guides and guides[j]:
                row = breaks[j]
                guide_widths = [
                    (v1 - v0) * loops[j].length / counts[j, k]
                    for k, ((key0, v0), (key1, v1)) in enumerate(zip(row, row[1:]))
                    if counts[j, k] > 0 and (key0 in guides[j] or key1 in guides[j]) and v1 - v0 > _U_TOL
                ]
                if guide_widths:
                    pitch = max(0.5 * h, math.sqrt(h * min(guide_widths)))
                    n = min(math.ceil(dz / pitch - 1e-9), math.floor(dz / (0.45 * h)))
                    if n > 1:
                        extra.extend(np.linspace(a, b, n + 1)[1:-1])
            continue
        left = np.isfinite(lo) & needs
        right = np.isfinite(hi) & needs
        start = np.where(left, lo, hi)[needs]
        end = np.where(right, hi, lo)[needs]
        start[~left[needs]] = end[~left[needs]] + dz
        end[~right[needs]] = start[~right[needs]] + dz
        pitch_floor = h * 0.025
        aspect_target = 40.0
        x = 0.0
        while True:
            here = start + (end - start) * (x / dz)
            slope = (end - start) / dz
            pitch = max(pitch_floor, float(np.min(aspect_target * here / (1 - aspect_target * np.minimum(slope, 0)))))
            if dz - x <= 1.5 * pitch:
                break
            x += pitch
            extra.append(a + x)
    return extra


def _aft_bay_strips(keys, foot_real, graphs, face):
    """Envelope from the TE seam to the surviving aft web on each skin side."""
    affected = np.array([any(k in f for f in face) for k in range(len(keys) - 1)])
    for feet, graph in zip(foot_real, graphs):
        if graph._aft_face_vertex is None:
            continue
        webs = {w.name for w in graph.webs}
        ends = [k for k, key in enumerate(keys) if key in feet and key[1] in webs]
        if ends:
            affected[:ends[0]] = True
            affected[ends[-1]:] = True
    return affected


def _termination_guides(zs, loops, breaks, held, hints, counts, affected, h):
    """Project an entering or ending feature one cut across its event in local bay coordinates."""
    u = np.array([[v for _, v in row] for row in breaks])
    real = np.array([[key not in absent or key in hint for key, _ in row]
                     for row, absent, hint in zip(breaks, held, hints)])
    real[:, :-1] |= counts == 0
    real[:, 1:] |= counts == 0
    anchors_at = real.copy()
    dz = np.diff(zs)
    min_width = np.maximum(h, np.maximum(np.r_[dz, 0.0], np.r_[0.0, dz])) / 100.0
    for j, row in enumerate(breaks):
        projection_clearance = max(_U_TOL, min_width[j] / loops[j].length)
        for neighbour in (j - 1, j + 1):
            if not 0 <= neighbour < len(breaks):
                continue
            common = np.flatnonzero(real[j] & real[neighbour])
            for k in np.flatnonzero(~anchors_at[j] & real[neighbour]):
                if not (affected[k - 1] and affected[k]):
                    continue
                i = np.searchsorted(common, k)
                lo, hi = common[i - 1:i + 1]
                gap = u[neighbour, hi] - u[neighbour, lo]
                if gap <= _U_TOL:
                    continue
                t = (u[neighbour, k] - u[neighbour, lo]) / gap
                lower = np.flatnonzero(anchors_at[j, :k])[-1]
                upper = k + np.flatnonzero(anchors_at[j, k:])[0]
                target = u[j, lo] + t * (u[j, hi] - u[j, lo])
                clearance = _U_TOL
                key = row[k][0]
                merged_width = u[j, upper] - u[j, lower]
                if (key[0] == "partition_boundary" and CLOSURE_NAME not in key[1][0]
                        and merged_width >= 2 * projection_clearance):
                    clearance = projection_clearance
                if not u[j, lower] + clearance < target < u[j, upper] - clearance:
                    continue
                u[j, k] = target
                row[k] = (row[k][0], float(u[j, k]))
                anchors_at[j, k] = True
        ix = np.flatnonzero(anchors_at[j])
        for lo, hi in zip(ix, ix[1:]):
            u[j, lo + 1:hi] = np.clip(u[j, lo + 1:hi], u[j, lo], u[j, hi])
    return anchors_at, u


def _mesh_clipped_aft_bays(zs, loops, breaks, held, hints, face, counts, affected, h,
                          *, topology_events=(), frozen_rows=None, changeover_rows=(), graded=False):
    """Allocate columns between live constraints, allowing an absent line zero columns.

    Ordinary skin columns pass through each pair of station rows as quads.
    An interval between two real constraints imposes one edge demand. A
    closure column can end where the available aft face changes width.
    """
    if not affected.any():
        return [set() for _ in loops]

    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    # Build event proximity map for cap/closure separations
    cap_closure_z = [event.z for event in topology_events
                     if event.kind == "cap_closure_contact" and event.change == "separation"]
    
    def event_proximity_cost(z):
        if not cap_closure_z:
            return 1.0
        min_dist = min(abs(z - ez) for ez in cap_closure_z)
        # Gentler penalty: 1.5x within 0.1m, decaying smoothly to 1.0x at 0.25m
        if min_dist < 0.1:
            return 1.5
        elif min_dist < 0.25:
            return 1.5 - 0.5 * (min_dist - 0.1) / 0.15
        return 1.0

    nst, nseg = counts.shape
    retired: list[set[int]] = [set() for _ in loops]
    on_face = np.array([[k in f for k in range(nseg)] for f in face])
    anchors_at, u = _termination_guides(zs, loops, breaks, held, hints, counts, affected, h)
    frozen = {j: frozen_rows[z] for j, z in enumerate(zs) if frozen_rows and z in frozen_rows}
    for j, (row, columns, absent) in frozen.items():
        if [key for key, _ in row] != [key for key, _ in breaks[j]]:
            raise ValueError("aft transition changes the keys of a fixed perimeter row")
        breaks[j][:] = row
        u[j] = [value for _, value in row]
        counts[j] = columns
        anchors_at[j] = [k not in absent for k in range(len(row))]
    w = np.array([np.interp(row, lp.u, lp.w) for row, lp in zip(u, loops)])
    groups = np.zeros((nst + 1, nseg), dtype=int)
    vertices = 1
    for lo, hi in _true_intervals(affected):
        anchors_at[:, [lo, hi]] = True
        for j in range(1, nst):
            shared = np.flatnonzero(anchors_at[j - 1, lo:hi + 1] & anchors_at[j, lo:hi + 1]) + lo
            for a, b in zip(shared, shared[1:]):
                groups[j, a:b] = vertices
                vertices += 1

    arcs = []
    lower_bounds: list[tuple[int, int | None]] = []
    costs = []
    intervals = []
    regular_strips: dict[tuple[int, int], list[tuple[int, int, float]]] = {}

    def arc(start, end, minimum=0, cost=0.0):
        arcs.append((start, end))
        lower_bounds.append((minimum, None))
        costs.append(cost)
        return len(arcs) - 1

    for j, row in enumerate(breaks):
        for lo, hi in _true_intervals(affected):
            fixed = np.flatnonzero(anchors_at[j, lo:hi + 1]) + lo
            retired[j].update(k for k in range(lo + 1, hi) if not anchors_at[j, k])
            for a, b in zip(fixed, fixed[1:]):
                width = w[j, b] - w[j, a]
                if width <= 1e-12:
                    counts[j, a:b] = 0
                    continue
                start, end = groups[j, a], groups[j + 1, a]
                closure = on_face[j, a:b].any()
                if closure:
                    inlet, outlet = vertices, vertices + 1
                    vertices += 2
                    arc(start, inlet)
                    arc(outlet, end)
                    # In a grading trial, spend the column change in the shorter
                    # bay when both routes fit the fixed perimeter counts.
                    if start:
                        arc(0, inlet, cost=((zs[j] - zs[j - 1]) / h)**2 if graded else 1.0)
                    if end:
                        arc(outlet, 0, cost=((zs[j + 1] - zs[j]) / h)**2 if graded else 1.0)
                    start, end = inlet, outlet
                # A new changeover cut fits the available columns on its two
                # perimeters. Each nonzero interval keeps a chord edge.
                demand = 1 if zs[j] in changeover_rows else max(1, math.ceil(width - 1e-9))
                proximity_cost = event_proximity_cost(zs[j])
                edge = arc(start, end, demand, (1.0 + 1 / width) * proximity_cost)
                intervals.append((j, a, b, edge))
                if j in frozen:
                    n = int(counts[j, a:b].sum())
                    lower_bounds[edge] = (n, n)
                elif not closure:
                    regular_strips.setdefault((a, b), []).append((j, edge, (u[j, b] - u[j, a]) * loops[j].length))

    if not arcs:
        return retired
    ends = np.asarray(arcs, dtype=int)
    matrix = coo_matrix((np.tile([-1.0, 1.0], len(arcs)),
                         (ends.ravel(), np.repeat(np.arange(len(arcs)), 2))),
                        shape=(vertices, len(arcs))).tocsr()
    bounds = list(lower_bounds)
    for strip in regular_strips.values():
        js = [j for j, _, _ in strip]
        for window in np.split(np.arange(len(strip)), np.flatnonzero(np.diff(js) != 1) + 1):
            widths = [strip[i][2] for i in window]
            if min(widths) >= h / 40:
                continue
            limit = max(1, math.ceil(max(widths) / (1.5 * h)))
            edges = [strip[i][1] for i in window]
            if limit < max(bounds[e][0] for e in edges):
                for edge in edges:
                    bounds[edge] = min(bounds[edge][0], limit), limit
    rhs = np.zeros(vertices)
    result = linprog(costs, A_eq=matrix, b_eq=rhs, bounds=bounds, method="highs")
    if not result.success and bounds != lower_bounds:
        from implicit_geometry_kernel.provenance import emit_event
        emit_event("fallback", "mesh.shell.aft_patch", "narrow-strip count bounds conflict with shared columns",
                   solver_status=int(result.status))
        result = linprog(costs, A_eq=matrix, b_eq=rhs, bounds=lower_bounds, method="highs")
    if not result.success:
        raise ValueError(f"cannot match skin columns across a web termination: {result.message}")
    for j, a, b, edge in intervals:
        if j in frozen:
            continue
        row, lp = breaks[j], loops[j]
        n = int(round(result.x[edge]))
        span = w[j, b] - w[j, a]
        steps = np.rint(n * (w[j, a:b + 1] - w[j, a]) / span).astype(int)
        counts[j, a:b] = np.diff(steps)
        positions = w[j, a] + span * steps[1:-1] / n
        for index, value in enumerate(np.interp(positions, lp.w, lp.u), a + 1):
            row[index] = (row[index][0], float(value))
    return retired


def _relax_aft_quads(nodes, elements, loops, affected, ids, seg_start, ring_u, locked, physical_face, smooth,
                     *, on_face: bool, handoff_rows=(), include_triangles=False):
    """Relax unconstrained skin vertices along their station curves.

    The two ends of a span edge can slide to reduce its tangential component.
    Weight by slope so the more skewed quads drive the relaxation. Circumferential
    neighbours keep the row spaced, and each step stays inside their arc interval.
    At a handoff, free columns can move farther to align with the fixed perimeter.
    """
    xyz = np.asarray(nodes)
    n = len(xyz)
    prev, nxt = np.arange(n), np.arange(n)
    arc = np.zeros(n)
    free = np.zeros(n, bool)
    bounded = np.zeros(n, bool)
    rows = []
    active = np.flatnonzero(affected)
    for j, lp in enumerate(loops):
        row = np.asarray(ids[j, "loop"][:-1])
        prev[row], nxt[row] = np.roll(row, 1), np.roll(row, -1)
        arc[row] = ring_u[j][:-1] * lp.length
        if physical_face[j] == on_face:
            for k in active:
                free[row[seg_start[j][k]:seg_start[j][k + 1] + 1]] = True
        free[row[0]] = False
        bounded[row] = not physical_face[j] and j not in handoff_rows
        rows.append((lp, row, ring_curve(lp.points) if smooth else None))
    free[list(locked)] = False
    moving = np.flatnonzero(free)
    if not moving.size:
        return
    moving_elements = [e for e in elements if any(free[k] for k in e)]
    quads = np.asarray([e for e in moving_elements if len(e) == 4])
    if not len(quads):
        return
    edges = np.unique(np.vstack((quads[:, [0, 3]], quads[:, [1, 2]])), axis=0)
    a, b = edges.T
    dz = xyz[b, 2] - xyz[a, 2]
    wrap = np.zeros(n)
    for lp, row, _ in rows:
        wrap[row[-1]] = lp.length
    jacobian_before = linear_jacobian_quality(xyz, moving_elements)["scaled_jacobian"]
    original = arc[moving].copy()
    lower = np.where(bounded[moving], original - 0.25 * (original - arc[prev[moving]]), -np.inf)
    upper = np.where(bounded[moving], original + 0.25 * (arc[nxt[moving]] + wrap[moving] - original), np.inf)
    for _ in range(24):
        tangent = xyz[nxt, :2] - xyz[prev, :2]
        tangent /= np.maximum(np.linalg.norm(tangent, axis=1, keepdims=True), 1e-30)
        delta = xyz[b, :2] - xyz[a, :2]
        sa = np.einsum("ij,ij->i", delta, tangent[a])
        sb = np.einsum("ij,ij->i", delta, tangent[b])
        slope = np.maximum(abs(sa), abs(sb)) / dz
        weight = (1 + 16 * slope**2) / dz**2
        pull = np.bincount(a, weight * sa, n) - np.bincount(b, weight * sb, n)
        norm = np.bincount(a, weight, n) + np.bincount(b, weight, n)
        left = arc[moving] - arc[prev[moving]]
        right = arc[nxt[moving]] + wrap[moving] - arc[moving]
        balance = 0.5 / np.maximum(left + right, 1e-12)**2
        step = (pull[moving] + balance * (right - left)) / (norm[moving] + 2 * balance)
        updated = arc[moving] + np.clip(0.5 * step, -0.3 * left, 0.3 * right)
        arc[moving] = np.clip(updated, lower, upper)
        for lp, row, curve in rows:
            ix = row[free[row]]
            if not ix.size:
                continue
            u = arc[ix] / lp.length
            if curve is None:
                for c in (0, 1):
                    xyz[ix, c] = np.interp(u, lp.u, lp.points[:, c])
            else:
                xyz[ix, :2] = [curve.at_fraction(v)[:2] for v in u]
    quality_after = linear_jacobian_quality(xyz, moving_elements)
    jacobian_after = quality_after["scaled_jacobian"]
    
    if include_triangles:
        tri_mask = [len(e) == 3 for e in moving_elements]
        if any(tri_mask):
            tri_jacobian = jacobian_after[tri_mask]
            if tri_jacobian.min() < 0.15:
                return
    
    if (jacobian_after.min() + 1e-10 >= jacobian_before.min()
            and not np.any((jacobian_before > 0) & (jacobian_after <= 0))):
        for k in moving:
            nodes[k] = xyz[k]
        for j, (lp, row, _) in enumerate(rows):
            positions = np.flatnonzero(free[row])
            ring_u[j][positions] = arc[row[positions]] / lp.length


def _restore_closure_edge_spacing(nodes, elements, closure_quads, before, loops, ids, ring_u, locked, smooth):
    """Relieve a chord edge crushed by relaxation, within its existing patch.

    The search moves only free station nodes on their host curve. A candidate
    must lower the incident aspect maximum without worsening either the
    triangle or quad angle and scaled-Jacobian extrema.
    """
    xyz = np.asarray(nodes)
    quads = np.asarray([elements[i] for i in closure_quads], dtype=int)
    if not len(quads):
        return
    edges = np.stack((quads, np.roll(quads, -1, axis=1)), axis=-1)
    lengths = np.linalg.norm(xyz[edges[:, :, 1]] - xyz[edges[:, :, 0]], axis=-1)
    step = np.argmin(lengths, axis=1)
    pair = edges[np.arange(len(edges)), step]
    short = lengths[np.arange(len(edges)), step]
    previous = np.linalg.norm(before[pair[:, 1]] - before[pair[:, 0]], axis=1)
    along_row = xyz[pair[:, 0], 2] == xyz[pair[:, 1], 2]
    crushed = along_row & (short < 0.5 * previous) & (lengths.max(axis=1) > 100 * short)
    movable = set(pair[crushed].ravel()) - locked
    if not movable:
        return
    incident = defaultdict(list)
    for element in elements:
        for nid in movable.intersection(element):
            incident[nid].append(element)
    for j, lp in enumerate(loops):
        row = ids[j, "loop"]
        selected = [(k, nid) for k, nid in enumerate(row[1:-1], 1) if nid in incident]
        if not selected:
            continue
        curve = ring_curve(lp.points) if smooth else None
        for k, nid in selected:
            _restore_station_node(xyz, nid, incident[nid], lp, curve, ring_u[j], k)
            nodes[nid] = xyz[nid]


def _restore_station_node(xyz, nid, elements, loop, curve, arcs, k):
    """Search the open arc between the two fixed neighbouring nodes."""
    thickness = [1.0] * len(elements)
    sizes = np.fromiter((len(e) for e in elements), dtype=int)
    groups = [sizes == size for size in np.unique(sizes)]
    baseline = element_quality(xyz, elements, thickness)
    best = float(baseline["aspect"].max())
    point = xyz[nid, :2].copy()
    u = arcs[k]
    for bound in (arcs[k - 1], arcs[k + 1]):
        for fraction in (0.005, 0.01, 0.025, 0.05, 0.1, 0.2, 0.4):
            trial = u + fraction * (bound - u)
            xy = (curve.at_fraction(trial)[:2] if curve is not None
                  else np.array([np.interp(trial, loop.u, loop.points[:, c]) for c in (0, 1)]))
            xyz[nid, :2] = xy
            quality = element_quality(xyz, elements, thickness)
            aspect = float(quality["aspect"].max())
            if aspect < best and all(
                quality["scaled_jacobian"][g].min() >= baseline["scaled_jacobian"][g].min() - 1e-8
                and quality["skew"][g].max() <= baseline["skew"][g].max() + 1e-8
                for g in groups
            ):
                best, point = aspect, xy
                arcs[k] = trial
    xyz[nid, :2] = point


def _stitch_aft_patch(nodes, a, b, sa, sb, free_a, free_b, closure_a, closure_b):
    """Join the common real constraints and choose chords closest to orthogonal.

    A terminated web has no matching foot on the other row. Between the real
    anchors the path walks both rows in order. A one-row step is legal only
    on the physical closure. Bound the search by the number of triangles in
    the strip count differences, with a linear pass through matching quad rows.
    """
    anchors = [0, *(k for k in range(1, len(sa) - 1) if not (free_a[k] or free_b[k])), len(sa) - 1]
    for lo, hi in zip(anchors, anchors[1:]):
        ia, ib = sa[lo], sb[lo]
        na, nb = sa[hi] - ia, sb[hi] - ib
        band = int(np.abs(np.diff(sa[lo:hi + 1]) - np.diff(sb[lo:hi + 1])).sum())
        if not band or (na == nb and not closure_a[ia:ia + na].any() and not closure_b[ib:ib + nb].any()):
            for k in range(na):
                yield (a[ia + k], a[ia + k + 1], b[ib + k + 1], b[ib + k]), 0, (ia + k, ia + k + 1)
            continue
        pa = nodes[a[ia:ia + na + 1]]
        pb = nodes[b[ib:ib + nb + 1]]
        dz = pb[0, 2] - pa[0, 2]
        costs = {(0, 0): 0.0}
        path = {}
        for i in range(na + 1):
            for q in range(max(0, i - band), min(nb, i + band) + 1):
                if not (i or q):
                    continue
                options = []
                if i and q and (i - 1, q - 1) in costs:
                    options.append((costs[i - 1, q - 1], i - 1, q - 1))
                if i and closure_a[ia + i - 1] and (i - 1, q) in costs:
                    options.append((costs[i - 1, q] + 1, i - 1, q))
                if q and closure_b[ib + q - 1] and (i, q - 1) in costs:
                    options.append((costs[i, q - 1] + 1, i, q - 1))
                if options:
                    cost, prev_i, prev_q = min(options)
                    offset = (pa[i, :2] - pb[q, :2]) / dz
                    costs[i, q] = cost + float(offset @ offset)
                    path[i, q] = (prev_i, prev_q)
        steps: list[tuple[tuple[int, ...], int, tuple[int, int]]] = []
        i, q = na, nb
        if (i or q) and (i, q) not in path:
            raise ValueError(f"cannot stitch aft skin at z={pa[0, 2]:g} to {pb[0, 2]:g}: "
                             f"{na} and {nb} edges with no conforming closure transition")
        while i or q:
            prev_i, prev_q = path[i, q]
            u, v = ia + prev_i, ib + prev_q
            if i == prev_i:
                steps.append(((a[u], b[v + 1], b[v]), 1, (v, v + 1)))
            elif q == prev_q:
                steps.append(((a[u], a[u + 1], b[v]), 0, (u, u + 1)))
            else:
                steps.append(((a[u], a[u + 1], b[v + 1], b[v]), 0, (u, u + 1)))
            i, q = prev_i, prev_q
        yield from reversed(steps)
