"""Replace selected span bays while keeping their perimeter mesh intact."""
from __future__ import annotations

from dataclasses import replace
import math

import numpy as np

from implicit_geometry_kernel.blade.digest import geometry_digest
from implicit_geometry_kernel.blade.trailing_edge import BOND_NAME, CLOSURE_NAME
from implicit_geometry_kernel.mesh.quality.jacobian import ACCEPTABLE
from implicit_geometry_kernel.mesh.quality.metrics import element_quality

_NARROW_STRIP_SKEW = 40 / 90


def _boundary_map(base_rows, trial_rows, limits):
    """Match every skin and member row by its name and ordered node sequence."""
    mapping: dict[int, int] = {}
    reverse: dict[int, int] = {}
    for z in limits:
        before, after = base_rows[z], trial_rows[z]
        if before.keys() != after.keys():
            return None
        for name, row in before.items():
            other = after[name]
            if len(row) != len(other):
                return None
            for src, dst in zip(other, row):
                if mapping.setdefault(src, dst) != dst or reverse.setdefault(dst, src) != src:
                    return None
    return mapping


def _within(mesh, windows):
    """Select span cells in the repair windows, keeping transverse cells."""
    z0, z1 = np.asarray(mesh.z0), np.asarray(mesh.z1)
    inside = np.zeros(len(z0), dtype=bool)
    for a, b in windows:
        inside |= (z0 >= a) & (z0 < z1) & (z1 <= b)
    return inside


def _quality_improves(base, candidate, old_ids, new_ids, new_nodes, new_cells, *, changeover=False, graded=False):
    """Demand a shape improvement in each repaired bay with viable quads."""
    if not len(old_ids) or not len(new_ids):
        return False
    previous = element_quality(base.nodes, [base.elements[i] for i in old_ids], base.thickness[old_ids])
    proposed = element_quality(new_nodes, new_cells, candidate.thickness[new_ids])
    old_quads = np.fromiter((len(base.elements[i]) == 4 for i in old_ids), bool)
    new_quads = np.fromiter((len(cell) == 4 for cell in new_cells), bool)
    if not old_quads.any() or not new_quads.any():
        return False
    if changeover:
        old_parts = np.asarray([base.partition[i] for i in old_ids])
        new_parts = np.asarray([candidate.partition[i] for i in new_ids])
        old_face = previous[(old_parts == CLOSURE_NAME) & ~old_quads]
        new_face = proposed[(new_parts == CLOSURE_NAME) & ~new_quads]
        shell = proposed[new_quads & (new_parts != BOND_NAME)]
        bond = proposed[new_parts == BOND_NAME]
        return bool(len(old_face) and len(new_face) and len(shell) and len(bond)
                    and new_face["scaled_jacobian"].min() > old_face["scaled_jacobian"].min()
                    and new_face["aspect"].max() < old_face["aspect"].max()
                    and shell["scaled_jacobian"].min() >= ACCEPTABLE["quad"]["scaled_jacobian"]
                    and shell["aspect"].max() <= 50
                    and shell["skew"].max() <= 2 / 3
                    and bond["scaled_jacobian"].min() >= ACCEPTABLE["quad"]["scaled_jacobian"])
    old = previous[old_quads]
    new = proposed[new_quads]
    if graded:
        old_tri, new_tri = previous[~old_quads], proposed[~new_quads]
        if not len(old_tri) or not len(new_tri):
            return False
        # A closure improvement can change quad angles. Keep the entire bay
        # within the quality envelope before accepting the new station.
        aspect = old["aspect"].max()
        return bool(
            new_tri["scaled_jacobian"].min() > old_tri["scaled_jacobian"].min()
            and new_tri["aspect"].max() < old_tri["aspect"].max()
            and new_tri["angle_min"].min() > old_tri["angle_min"].min()
            and new["scaled_jacobian"].min() >= min(0.84, old["scaled_jacobian"].min())
            and new["skew"].max() <= max(0.36, old["skew"].max())
            and new["aspect"].max() <= 1.03 * aspect
            and (old_tri["scaled_jacobian"].min() < 0.25 or new["aspect"].max() < aspect)
        )
    return (new["aspect"].max() < old["aspect"].max()
            and new["scaled_jacobian"].min() >= min(ACCEPTABLE["quad"]["scaled_jacobian"],
                                                  old["scaled_jacobian"].min())
            and new["skew"].max() <= max(_NARROW_STRIP_SKEW, old["skew"].max()))


def _narrow_strip_skew_rows(base, candidate, base_rows, trial_rows, windows):
    """Increase the first or last pitch where a graded row shears a skin quad."""
    rows = {}
    for a, b in windows:
        limits = (a, b)
        if any(z not in trial_rows for z in limits):
            continue
        boundary = _boundary_map(base_rows, trial_rows, limits)
        if boundary is None:
            continue
        ids = [i for i in np.flatnonzero(_within(candidate, (limits,)))
               if candidate.surface[i] == "skin" and len(candidate.elements[i]) == 4]
        if not ids:
            continue
        points = candidate.nodes.copy()
        points[list(boundary)] = base.nodes[list(boundary.values())]
        quality = element_quality(points, [candidate.elements[i] for i in ids], [1.] * len(ids))
        worst = int(np.argmax(quality["skew"]))
        skew = float(quality["skew"][worst])
        if skew <= _NARROW_STRIP_SKEW:
            continue
        cell = ids[worst]
        lo, hi = candidate.z0[cell], candidate.z1[cell]
        inside = [z for z in candidate.stations if a < z < b]
        if not inside:
            continue
        # A span edge with a fixed transverse offset needs a longer pitch
        # to turn through a smaller angle. Leave space for the next row.
        scale = math.tan(math.radians(min(80, 90 * skew))) / math.tan(math.radians(35))
        if lo == a and hi == inside[0]:
            next_row = inside[1] if len(inside) > 1 else b
            trial = min(a + scale * (hi - a), (hi + next_row) / 2)
            rows[limits] = (hi, trial)
        elif hi == b and lo == inside[-1]:
            previous_row = inside[-2] if len(inside) > 1 else a
            trial = max(b - scale * (b - lo), (lo + previous_row) / 2)
            rows[limits] = (lo, trial)
    return rows


def _preserves_owners(geo, base, candidate, old_ids, new_ids, window, *, changeover, graded):
    def key(mesh, i):
        return mesh.name[i], mesh.surface[i], mesh.layers[i]

    old = {key(base, i) for i in old_ids if not (changeover and base.partition[i] == BOND_NAME)}
    new = [i for i in new_ids if not (changeover and candidate.partition[i] == BOND_NAME)]
    owners = {key(candidate, i) for i in new}
    if owners == old:
        return True
    if not graded or not old <= owners:
        return False
    # A newly sampled cut can expose a genuine cap or skin run within
    # the old bay. Verify its section properties and keep every old owner.
    verified = {}
    a, b = window
    for i in new:
        if key(candidate, i) in old:
            continue
        z = candidate.owner_z[i]
        if candidate.surface[i] != "skin" or not a < z < b:
            return False
        if z not in verified:
            graph = geo.section_at(z).shell_graph(include_solids=False)
            verified[z] = {(run.name, tuple(run.layers), tuple(run.layer_thicknesses_m),
                            run.thickness, run.eccentricity_m) for run in graph.loop}
        if (candidate.partition[i], candidate.layers[i], candidate.layer_thicknesses[i],
                candidate.thickness[i], candidate.eccentricity[i]) not in verified[z]:
            return False
    return True


def _splice_refined_bays(geo, base, candidate, base_rows, trial_rows, windows, *, changeovers=(), graded=()):
    """Keep exterior node positions, edge sequences and property records.

    The trial uses the same geometry kernel at additional section cuts. An
    incompatible perimeter or a regression in shape leaves the base mesh
    available to the caller.
    """
    old_skeleton = {line.key: line for line in base.skeleton}
    trial_skeleton = {line.key: line for line in candidate.skeleton}
    knots = {z: j for j, z in enumerate(base.stations)}
    samples = {z: j for j, z in enumerate(candidate.stations)}

    def active(lines, j):
        return {key: line.node[j] for key, line in lines.items() if line.node[j] >= 0 and not line.held[j]}

    mapping = {}
    accepted = []
    for window in windows:
        if any(z not in trial_rows for z in window):
            continue
        boundary = _boundary_map(base_rows, trial_rows, window)
        if boundary is None or any(
            active(old_skeleton, knots[z])
            != {key: boundary.get(n) for key, n in active(trial_skeleton, samples[z]).items()}
            for z in window
        ):
            continue
        old_ids = np.flatnonzero(_within(base, (window,)))
        new_ids = np.flatnonzero(_within(candidate, (window,)))
        changeover = window in changeovers
        grade = window in graded
        if not _preserves_owners(geo, base, candidate, old_ids, new_ids, window, changeover=changeover, graded=grade):
            continue
        cells = [candidate.elements[i] for i in new_ids]
        a, b = window
        if any(n not in boundary and (n >= candidate.n_source or not a < candidate.nodes[n, 2] < b)
               for cell in cells for n in cell):
            continue
        points = candidate.nodes.copy()
        points[list(boundary)] = base.nodes[list(boundary.values())]
        if _quality_improves(base, candidate, old_ids, new_ids, points, cells, changeover=changeover, graded=grade):
            accepted.append(window)
            mapping.update(boundary)
    if not accepted:
        return None
    inside = _within(base, accepted)
    selected = np.flatnonzero(_within(candidate, accepted))
    new = sorted({n for i in selected for n in candidate.elements[i] if n not in mapping})
    n_source = base.n_source + len(new)
    mapping.update((n, base.n_source + i) for i, n in enumerate(new))

    def original_id(n):
        return n if n < base.n_source else n + len(new)

    nodes = np.vstack((base.nodes[:base.n_source], candidate.nodes[new], base.nodes[base.n_source:]))
    keep = np.flatnonzero(~inside)
    cells = ([tuple(original_id(n) for n in base.elements[i]) for i in keep]
             + [tuple(mapping[n] for n in candidate.elements[i]) for i in selected])
    fields = {
        name: tuple(getattr(base, name)[i] for i in keep) + tuple(getattr(candidate, name)[i] for i in selected)
        for name in ("name", "surface", "partition", "layers", "layer_thicknesses", "owner_z",
                     "side", "z0", "z1", "constructor", "flipped")
    }
    stations = tuple(sorted(set(base.stations) | {float(candidate.nodes[n, 2]) for n in new}))
    station_index = {z: j for j, z in enumerate(stations)}
    order = sorted(range(len(cells)), key=lambda i: (fields["z0"][i] == fields["z1"][i], fields["z0"][i]))
    fields = {name: tuple(values[i] for i in order) for name, values in fields.items()}
    fields["bay"] = tuple(station_index[z] for z in fields["z0"])
    skeleton = []
    for key in dict.fromkeys((*old_skeleton, *trial_skeleton)):
        old_line, new_line = old_skeleton.get(key), trial_skeleton.get(key)
        line = old_line or new_line
        assert line is not None  # Each key comes from at least one skeleton.
        node_ids, held = [], []
        for z in stations:
            if z in knots:
                j = knots[z]
                n = old_line.node[j] if old_line else -1
                node_ids.append(original_id(n) if n >= 0 else -1)
                held.append(old_line.held[j] if old_line else False)
            else:
                j = samples[z]
                n = new_line.node[j] if new_line else -1
                node_ids.append(mapping.get(n, -1))
                held.append(new_line.held[j] if new_line else False)
        if any(n >= 0 for n in node_ids):
            skeleton.append(replace(line, node=tuple(node_ids), held=tuple(held)))
    # Preserve the source block before the transverse interior nodes.
    origins = base.node_origin[:base.n_source] + ("station",) * len(new) + base.node_origin[base.n_source:]
    return replace(base, nodes=nodes, elements=tuple(cells[i] for i in order), n_source=n_source,
                   thickness=np.concatenate((base.thickness[keep], candidate.thickness[selected])).take(order),
                   eccentricity=np.concatenate((base.eccentricity[keep], candidate.eccentricity[selected])).take(order),
                   stations=stations, node_origin=origins, skeleton=tuple(skeleton),
                   section_distance=np.zeros(len(nodes)),
                   recipe=replace(base.recipe, edge=(base.recipe.h,) * len(stations)),
                   geometry_digest=geometry_digest(geo, stations), **fields)
