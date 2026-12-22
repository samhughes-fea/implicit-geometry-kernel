"""Verify and compare embedded event-local meshes, including their edge neighbours."""

from __future__ import annotations

from collections import Counter, defaultdict

import numpy as np

from implicit_geometry_kernel.mesh.health.registry import _triangles_cross
from implicit_geometry_kernel.mesh.quality import element_quality
from implicit_geometry_kernel.mesh.shell.fields import _foot_arc
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES
from _shared.shell_event_chart import TrialBlocked, material
from _shared.shell_event_layout import det
from _shared.shell_patch_audit import edges, key


def outline(cells):
    d = Counter(e for c in cells for e in edges(c))
    return d - Counter({(b, a): v for (a, b), v in d.items()})


def cross_area(a, b, tol):
    """Intersection area of two convex polygons, for coplanar triangle checks."""
    poly = list(a)
    sense = np.sign(det(b[1] - b[0], b[2] - b[0]))
    for p, q in edges(list(b)):
        result = []
        for v, w in edges(poly):
            h, k = sense * det(q - p, v - p), sense * det(q - p, w - p)
            if h >= 0:
                result.append(v)
            if (h < 0) != (k < 0):
                result.append(v + h / (h - k) * (w - v))
        poly = result
        if not poly:
            return False
    x = np.asarray(poly) - poly[0]
    return abs(det(x, np.roll(x, -1, axis=0)).sum()) > 2 * tol**2


def crossings(nodes, cells, start, tol=1e-9):
    """Check trial facets against each other and all retained elements in 3D."""
    facets = []
    owners = []
    for i, c in enumerate(cells):
        for k in range(1, len(c) - 1):
            facets.append([c[0], c[k], c[k + 1]])
            owners.append(i)
    pts = nodes[np.asarray(facets)]
    owners = np.array(owners)
    low = pts.min(axis=1)
    high = pts.max(axis=1)
    problems = set()
    for j in np.flatnonzero(owners >= start):
        which = np.flatnonzero(
            (np.arange(len(pts)) < j)
            & (owners != owners[j])
            & (low <= high[j] + tol).all(axis=1)
            & (high >= low[j] - tol).all(axis=1)
        )
        if not len(which):
            continue
        tests = pts[which]
        tri = pts[j]
        normal = np.cross(tri[1] - tri[0], tri[2] - tri[0])
        if np.linalg.norm(normal) <= tol**2:
            continue
        normal /= np.linalg.norm(normal)
        hits = _triangles_cross(np.broadcast_to(tri, tests.shape), tests)
        coplanar = np.max(abs((tests - tri[0]) @ normal), axis=1) <= tol
        dims = [i for i in range(3) if i != np.argmax(abs(normal))]
        for k in np.flatnonzero(coplanar):
            hits[k] |= cross_area(tri[:, dims], tests[k][:, dims], tol)
        problems.update((int(owners[i]), int(owners[j])) for i in which[hits])
    return sorted(problems)


def stats(table, n):
    target = 180.0 - 360.0 / n
    angle = np.maximum(target - table["angle_min"], table["angle_max"] - target)
    return dict(
        elements=len(table),
        scaled_jacobian_min=float(table["scaled_jacobian"].min()),
        aspect_max=float(table["aspect"].max()),
        corner_skew_max_deg=float(angle.max()),
        skew_max=float(table["skew"].max()),
        volume_ratio_max=float(table["volume_ratio"].max()),
        shell_volume_m3=float(table["shell_volume"].sum()),
    )


def evaluate(
    mesh,
    section,
    old,
    uv,
    graph,
    local,
    groups,
    *,
    original_layout,
    contact=None,
    attachments=None,
    geo=None,
    audit_face=None,
):
    """Assemble actual xyz cells with the fixed exterior, reporting quality and ownership failures."""
    source = [mesh.elements[i] for i in old]
    expected = outline(source)
    oldsign = np.sign(sum(det(np.asarray(uv[a]), np.asarray(uv[b])) for a, b in edges(source[0])))
    nodes = np.zeros((max(max(local) + 1, len(mesh.nodes)), 3))
    nodes[: len(mesh.nodes)] = mesh.nodes
    for n, p in local.items():
        if n >= len(mesh.nodes):
            nodes[n] = section(float(p[0])).point(p[1])
    if contact is not None:
        nodes[contact.node] = contact.xyz
    new = []
    names = []
    gauges = []
    flips = 0
    off_owner = 0
    samples = 0

    def ownership(cells, layouts, owners, xyz):
        outside = 0
        missing = 0
        worst = 0.0
        count = 0
        reversed_facets = 0
        for cell, target in zip(cells, owners):
            chart = np.array([layouts[n] for n in cell])
            pts = xyz[list(cell)]
            for k in range(1, len(cell) - 1):
                tri = pts[[0, k, k + 1]]
                z, q = chart[[0, k, k + 1]].mean(axis=0)
                s = section(float(z))
                tangent = s.point(min(1, q + 1e-5)) - s.point(max(0, q - 1e-5))
                oriented = np.cross([0.0, 0.0, 1.0], tangent)
                reversed_facets += oldsign * np.dot(oriented, np.cross(tri[1] - tri[0], tri[2] - tri[0])) <= 0
                for p in [tri.mean(axis=0), *((tri + tri.mean(axis=0)) / 2)]:
                    s = section(float(p[2]))
                    distances = [(_foot_arc(r.points, p[:2])[0], material(r)[0]) for r in s.runs]
                    count += 1
                    matches = [d for d, m in distances if m == target]
                    if not matches:
                        missing += 1
                        outside += 1
                        continue
                    gap = min(matches)
                    outside += gap > min(d for d, _ in distances) + DEFAULT_TOLERANCES.coincident
                    worst = max(worst, gap)
        return dict(
            samples=count,
            wrong_owner=int(outside),
            absent_owner=missing,
            max_owner_distance_m=worst,
            reversed_facets=int(reversed_facets),
        )

    for j, cells in enumerate(groups):
        for c in cells:
            p = np.array([original_layout[n] for n in c])
            if oldsign * np.sum(det(p, np.roll(p, -1, axis=0))) < 0:
                c = tuple(reversed(c))
            new.append(c)
            p = np.array([local[n] for n in c])
            v = np.roll(p, -1, axis=0) - p
            if np.min(oldsign * det(v, np.roll(v, -1, axis=0))) <= 0:
                flips += 1
            centre = p.mean(axis=0)
            z, q = centre
            sampled_run, _ = section(float(z)).run(q)
            # Use the intended owner's real gauge even if this placement crossed an interface.
            target = graph.owners[j]
            host = next(
                (r for r in section(float(z)).runs if material(r) == target and r.name == sampled_run.name),
                None,
            )
            if host is None:
                host = next((r for r in section(float(z)).runs if material(r) == target), None)
            names.append(host.name if host is not None else target[0])
            if host is None:
                raise TrialBlocked("Face owner is absent at its mapped cell centre")
            gauges.append(host.thickness)
            for z, q in [centre, *((p + centre) / 2)]:
                actual, _ = section(float(z)).run(q)
                samples += 1
                off_owner += material(actual) != target
    skin_expected = expected
    if contact is not None:
        skin_expected = outline([contact.split(c) for c in source])
    if outline(new) != skin_expected:
        raise TrialBlocked("Oriented exterior node sequence changed")
    edge_uses = Counter(key(a, b) for c in new for a, b in edges(c))
    if any(v != (1 if (a, b) in skin_expected or (b, a) in skin_expected else 2) for (a, b), v in edge_uses.items()):
        raise TrialBlocked("Nonmanifold edge in the assembled layout")
    skin_cells = new.copy()
    skin_names = names.copy()
    attached_checks = {}
    roles = ["aft skin"] * len(new)
    if contact is not None:
        from _shared.shell_web_contact import attachment_probes

        for i, replacement in attachments.items():
            if outline(replacement) != outline([contact.split(mesh.elements[i])]):
                raise TrialBlocked("Incident face changed its oriented exterior")
            for c in replacement:
                new.append(c)
                gauges.append(mesh.thickness[i])
                names.append(mesh.partition[i])
                roles.append(mesh.surface[i])
        # Each of the three original sheets must own both halves of the same edge.
        incidence = Counter(key(a, b) for c in new for a, b in edges(c))
        if incidence[contact.edge] or any(incidence[key(n, contact.node)] != 3 for n in contact.edge):
            raise TrialBlocked("The three sheets disagree on split-edge incidence")
        attached_checks = attachment_probes(geo, mesh, nodes, attachments)
    all_old = list(old) + list(attachments or ())
    oldset = set(all_old)
    keep = [i for i in range(len(mesh.elements)) if i not in oldset]
    retained = [mesh.elements[i] for i in keep]
    cells = retained + new
    hits = crossings(nodes, cells, len(keep))
    # Measure the complete assembly, including any attached webs and exterior cells.
    q = element_quality(nodes, cells, np.r_[mesh.thickness[keep], gauges])
    ext = {key(a, b) for a, b in expected}
    if attachments:
        ext.update(key(a, b) for i in attachments for a, b in edges(mesh.elements[i]))
        ext.discard(contact.edge)
    halo = [i for i, c in enumerate(retained) if any(key(a, b) in ext for a, b in edges(c))]
    before = defaultdict(list)
    after = defaultdict(list)
    for i in all_old:
        region = mesh.surface[i] if attachments and i in attachments else "cavity"
        before[region, mesh.partition[i], len(mesh.elements[i])].append(i)
    for k, c in enumerate(new):
        after["cavity" if roles[k] == "aft skin" else roles[k], names[k], len(c)].append(len(keep) + k)
    for k in halo:
        i = keep[k]
        group = ("neighbour", mesh.name[i], len(mesh.elements[i]))
        before[group].append(i)
        after[group].append(k)
    records = []
    for group in sorted(before.keys() | after.keys()):
        region, name, n = group
        a = stats(mesh.element_quality[before[group]], n) if before[group] else None
        b = stats(q[after[group]], n) if after[group] else None
        v0 = a["shell_volume_m3"] if a else 0
        v1 = b["shell_volume_m3"] if b else 0
        records.append(
            dict(
                region=region,
                patch=name,
                corners=n,
                before=a,
                after=b,
                volume_change_m3=v1 - v0,
                volume_change_pct=100 * (v1 - v0) / v0 if v0 else None,
            )
        )

    def by_shape(table, ids, cells):
        return {str(n): stats(table[g], n) for n in (3, 4) if (g := [i for i in ids if len(cells[i]) == n])}

    probes = ownership(skin_cells, local, [name.split(":")[0] for name in skin_names], nodes)
    original_probes = ownership(source, uv, [mesh.partition[i].split(":")[0] for i in old], mesh.nodes)
    contact_results = {}
    original_contact = {}
    if contact is not None:
        original_cells = [mesh.elements[i] for i in all_old]
        original_hits = crossings(mesh.nodes, retained + original_cells, len(keep))
        if audit_face is not None:
            owner = graph.owners[audit_face][0]
            original_ids = {len(keep) + j for j, i in enumerate(old) if mesh.partition[i].split(":")[0] == owner}
            original_contact["original_crossings_3d"] = sum(
                a in original_ids or b in original_ids for a, b in original_hits
            )
        labels = [mesh.surface[i] for i in keep] + roles
        original_labels = labels[: len(keep)] + ["aft skin"] * len(old) + [mesh.surface[i] for i in attachments]

        def by_surface(pairs, tags):
            return dict(Counter(" / ".join(sorted((tags[a], tags[b]))) for a, b in pairs))

        def hit_intervals(pairs, conn):
            return [
                dict(
                    elements=[a, b],
                    z_m=[
                        max(min(nodes[list(conn[i]), 2]) for i in (a, b)),
                        min(max(nodes[list(conn[i]), 2]) for i in (a, b)),
                    ],
                )
                for a, b in pairs
            ]

        def worst_cells(indices, table, conn, xyz):
            output = {}
            for group, ids in indices.items():
                if not ids:
                    continue
                row = min(ids, key=lambda i: table["scaled_jacobian"][i])
                output[" / ".join(map(str, group))] = dict(
                    nodes=list(conn[row]),
                    xyz_m=xyz[list(conn[row])].tolist(),
                    scaled_jacobian=float(table["scaled_jacobian"][row]),
                )
            return output

        contact_results = dict(
            crossing_intervals_m=hit_intervals(hits, cells),
            worst_patch_cells=dict(
                before=worst_cells(before, mesh.element_quality, mesh.elements, mesh.nodes),
                after=worst_cells(after, q, cells, nodes),
            ),
            split_edge_sheet_count=3,
            incident_face_probes=attached_checks,
            original_crossings_3d=len(original_hits),
            original_crossings_by_surface=by_surface(original_hits, original_labels),
            crossings_by_surface=by_surface(hits, labels),
        )
    if audit_face is not None:
        start = sum(len(g) for g in groups[:audit_face])
        stop = start + len(groups[audit_face])
        indices = list(range(len(keep) + start, len(keep) + stop))
        original = [i for i in old if mesh.partition[i].split(":")[0] == graph.owners[audit_face][0]]

        def face_quality(coords, conn, table, ids):
            selected = [conn[i] for i in ids]
            lengths = [np.linalg.norm(coords[a] - coords[b]) for c in selected for a, b in edges(c)]
            return dict(
                by_shape=by_shape(table, ids, conn),
                min_edge_m=float(min(lengths)) if lengths else None,
                angle_min_deg=float(table["angle_min"][ids].min()) if ids else None,
                angle_max_deg=float(table["angle_max"][ids].max()) if ids else None,
            )

        patch_names = [mesh.partition[i] for i in keep] + names
        for hit, (a, b) in zip(contact_results.get("crossing_intervals_m", []), hits):
            hit["patches"] = [patch_names[a], patch_names[b]]
        contact_results["face"] = dict(
            **original_contact,
            original_physical_probes=ownership(
                [mesh.elements[i] for i in original], uv, [graph.owners[audit_face][0]] * len(original), mesh.nodes
            ),
            original=face_quality(mesh.nodes, mesh.elements, mesh.element_quality, original),
            candidate=face_quality(nodes, cells, q, indices),
            crossings_3d=sum(a in indices or b in indices for a, b in hits),
            physical_probes=ownership(
                skin_cells[start:stop], local, [graph.owners[audit_face][0]] * (stop - start), nodes
            ),
        )
    return dict(
        **contact_results,
        boundary_edges=len(expected),
        halo_cells=len(halo),
        folded_chart_cells=flips,
        original_physical_probes=original_probes,
        physical_probes=probes,
        crossings_3d=len(hits),
        wrong_owner_samples=int(off_owner),
        owner_samples=samples,
        before=by_shape(mesh.element_quality, all_old, mesh.elements),
        after=by_shape(q, range(len(keep), len(cells)), cells),
        patches=records,
    ), skin_cells
