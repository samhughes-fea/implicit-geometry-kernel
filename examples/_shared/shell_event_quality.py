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


def evaluate(mesh, section, old, uv, graph, local, groups, *, original_layout):
    """Assemble actual xyz cells with the fixed exterior, reporting quality and ownership failures."""
    source = [mesh.elements[i] for i in old]
    expected = outline(source)
    oldsign = np.sign(sum(det(np.asarray(uv[a]), np.asarray(uv[b])) for a, b in edges(source[0])))
    nodes = np.zeros((max(max(local) + 1, len(mesh.nodes)), 3))
    nodes[: len(mesh.nodes)] = mesh.nodes
    for n, p in local.items():
        if n >= len(mesh.nodes):
            nodes[n] = section(float(p[0])).point(p[1])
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
    if outline(new) != expected:
        raise TrialBlocked("Oriented exterior node sequence changed")
    edge_uses = Counter(key(a, b) for c in new for a, b in edges(c))
    if any(v != (1 if (a, b) in expected or (b, a) in expected else 2) for (a, b), v in edge_uses.items()):
        raise TrialBlocked("Nonmanifold edge in the assembled layout")
    oldset = set(old)
    keep = [i for i in range(len(mesh.elements)) if i not in oldset]
    retained = [mesh.elements[i] for i in keep]
    cells = retained + new
    hits = crossings(nodes, cells, len(keep))
    # Measure the complete assembly, including any attached webs and exterior cells.
    q = element_quality(nodes, cells, np.r_[mesh.thickness[keep], gauges])
    ext = {key(a, b) for a, b in expected}
    halo = [i for i, c in enumerate(retained) if any(key(a, b) in ext for a, b in edges(c))]
    before = defaultdict(list)
    after = defaultdict(list)
    for i in old:
        before["cavity", mesh.partition[i], len(mesh.elements[i])].append(i)
    for k, c in enumerate(new):
        after["cavity", names[k], len(c)].append(len(keep) + k)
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

    probes = ownership(new, local, [name.split(":")[0] for name in names], nodes)
    original_probes = ownership(source, uv, [mesh.partition[i].split(":")[0] for i in old], mesh.nodes)
    return dict(
        boundary_edges=len(expected),
        halo_cells=len(halo),
        folded_chart_cells=flips,
        original_physical_probes=original_probes,
        physical_probes=probes,
        crossings_3d=len(hits),
        wrong_owner_samples=int(off_owner),
        owner_samples=samples,
        before=by_shape(mesh.element_quality, old, mesh.elements),
        after=by_shape(q, range(len(keep), len(cells)), cells),
        patches=records,
    ), new
