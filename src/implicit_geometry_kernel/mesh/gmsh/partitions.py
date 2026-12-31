"""Gmsh mesh of the partition mesher's own partitions, for a like-for-like benchmark (plan L9).

:func:`mesh_partitions` hands Gmsh exactly the patches the native (t, z)
partition mesher (:func:`~implicit_geometry_kernel.mesh.shell.partition_mesh`)
meshes, and lets Gmsh place the nodes inside them:

* every station ring of the skin loop and every web or stringer row is split at
  the native mesh's skeleton lines (web feet, partition boundaries, band edges,
  the ring start, web lines and free edges), so the two meshes have the same
  partitions, the same junctions and the same span stations;
* each piece of a station row is a spline through the native station nodes, and
  each span bay of a piece is a ruled surface between its two station curves,
  as the native mesh is ruled between stations;
* rib and tip-closure faces are the plane faces bounded by the station ring,
  split by the webs, where the native mesh has them.

Gmsh meshes skin and web patches with recombined quads and rib and tip faces
with triangles, at the same target edge ``h``. The result is a
:class:`~implicit_geometry_kernel.mesh.ShellMesh` whose elements carry the
partition, surface, thickness and layers of the nearest native element of the
same surface in the same bay, so the kernel's own quality table, exports and
checks run on both meshes. It is a benchmark, never the production mesh
(decision 0019).
"""

from __future__ import annotations

from dataclasses import replace
from typing import Sequence

import numpy as np

from implicit_geometry_kernel.geos import signed_area

#: Skeleton line kinds that lie on the skin loop.
_RING_KINDS = ("ring_start", "junction", "partition_boundary", "band")


def _station_index(nodes: np.ndarray, stations: Sequence[float]) -> np.ndarray:
    """Station index of each node, or -1 for a node off every station (none in a partition mesh)."""
    z = np.asarray(nodes, float)[:, 2]
    zs = np.asarray(stations, float)
    k = np.clip(np.searchsorted(zs, z), 0, len(zs) - 1)
    k0 = np.clip(k - 1, 0, len(zs) - 1)
    best = np.where(np.abs(zs[k0] - z) < np.abs(zs[k] - z), k0, k)
    tol = 1e-9 * max(1.0, float(np.max(np.abs(zs))))
    return np.where(np.abs(zs[best] - z) <= tol, best, -1)


def _station_edges(mesh, st: np.ndarray, keep) -> dict:
    """``{station: {node: set(neighbours)}}`` of element edges lying on a station, for elements ``keep(i)``."""
    out: dict = {}
    for i, conn in enumerate(mesh.elements):
        if not keep(i):
            continue
        for a, b in zip(conn, conn[1:] + conn[:1]):
            if a != b and st[a] >= 0 and st[a] == st[b]:
                adj = out.setdefault(int(st[a]), {})
                adj.setdefault(a, set()).add(b)
                adj.setdefault(b, set()).add(a)
    return out


def _walk(adj: dict, start: int, second: int | None = None) -> list[int]:
    """Nodes of a path or cycle from ``start``, first step to ``second`` if given."""
    out = [start]
    prev, cur = None, start
    nxt = second
    while True:
        if nxt is None:
            options = sorted(n for n in adj.get(cur, ()) if n != prev)
            if not options:
                return out
            nxt = options[0]
        if nxt == start:
            return out + [start]
        out.append(nxt)
        prev, cur, nxt = cur, nxt, None
        if len(out) > len(adj) + 1:
            raise ValueError("station row is not a simple path or cycle")




def _split(row: list[int], marks: set[int]) -> list[tuple[int, ...]]:
    """Pieces of ``row`` between consecutive marked nodes (both ends included)."""
    cuts = [k for k, n in enumerate(row) if n in marks or k in (0, len(row) - 1)]
    cuts = sorted(set(cuts))
    return [tuple(row[a:b + 1]) for a, b in zip(cuts, cuts[1:]) if b > a]


def station_rows(mesh) -> dict:
    """The native partition mesh's station rows, split at its skeleton lines.

    Returns ``{("loop", j) or (member, j): [piece, ...]}``, each piece a tuple of
    node ids along the row between two skeleton lines. The loop ring runs
    anticlockwise in the section plane from the ring start; a web or stringer
    row runs from its end 0 to its end 1. Raises ``ValueError`` for a mesh with
    no skeleton (one not from the partition mesher).
    """
    if not mesh.skeleton:
        raise ValueError("the mesh has no skeleton lines: mesh it with the partition mesher")
    nodes = np.asarray(mesh.nodes, float)
    st = _station_index(nodes, mesh.stations)
    surface = mesh.surface
    rows: dict = {}
    marks_ring: dict = {}
    marks_member: dict = {}
    ends: dict = {}
    for line in mesh.skeleton:
        for j, n in enumerate(line.node):
            if n < 0:
                continue
            if line.kind in _RING_KINDS:
                marks_ring.setdefault(j, set()).add(int(n))
            if line.kind in ("junction", "free_edge", "web_line"):
                marks_member.setdefault((line.member, j), set()).add(int(n))
            if line.kind in ("junction", "free_edge"):
                ends[(line.member, j, int(line.key[2]))] = int(n)
    starts = {j: int(n) for line in mesh.skeleton if line.kind == "ring_start" for j, n in enumerate(line.node)}
    ring = _station_edges(mesh, st, lambda i: surface[i] == "skin")
    for j, adj in ring.items():
        start = starts[j]
        cyc = _walk(adj, start)
        if signed_area(np.ascontiguousarray(nodes[cyc[:-1], :2], float)) < 0.0:
            cyc = cyc[::-1]
        rows[("loop", j)] = _split(cyc, marks_ring.get(j, set()) | {start})
    members = sorted({mesh.name[i] for i in range(len(mesh.elements)) if surface[i] in ("web", "stringer", "trailing_edge_bond")})
    for name in members:
        adj_by_j = _station_edges(mesh, st, lambda i, name=name: mesh.name[i] == name)
        for j, adj in adj_by_j.items():
            first = ends.get((name, j, 0))
            if first is None or first not in adj:
                first = min(n for n, nb in adj.items() if len(nb) == 1)
            rows[(name, j)] = _split(_walk(adj, first), marks_member.get((name, j), set()))
    return rows


def _bay_patches(mesh, rows: dict) -> list[tuple[str, str, int, int, tuple, tuple]]:
    """``(surface, member, piece index, bay, piece at j, piece at j + 1)`` for every patch the native mesh fills."""
    present = {(mesh.name[i] if mesh.surface[i] in ("web", "stringer", "trailing_edge_bond") else "loop", int(mesh.bay[i]))
               for i in range(len(mesh.elements)) if mesh.surface[i] in ("skin", "web", "stringer", "trailing_edge_bond")}
    kind = {mesh.name[i]: mesh.surface[i] for i in range(len(mesh.elements))}
    out: list[tuple[str, str, int, int, tuple, tuple]] = []
    for member, j in sorted(present, key=lambda mj: (mj[1], mj[0])):
        a, b = rows.get((member, j)), rows.get((member, j + 1))
        if a is None or b is None:
            continue
        if len(a) != len(b):
            raise ValueError(f"{member} has {len(a)} pieces at station {j} and {len(b)} at {j + 1}")
        surf = "skin" if member == "loop" else kind[member]
        out.extend((surf, member, k, j, pa, pb) for k, (pa, pb) in enumerate(zip(a, b)))
    return out


def _cap_stations(mesh) -> dict:
    """``{station: (surface, ...)}`` of the rib and tip-closure faces in the native mesh."""
    out: dict = {}
    for i, s in enumerate(mesh.surface):
        if s in ("rib", "tip_closure"):
            out.setdefault(int(mesh.bay[i]), set()).add(s)
    return {j: tuple(sorted(v)) for j, v in out.items()}


def _nearest_rows(native_c: np.ndarray, cand: dict, key, c: np.ndarray) -> int:
    idx = cand[key]
    d = np.linalg.norm(native_c[idx] - c, axis=1)
    return int(idx[int(np.argmin(d))])


def mesh_partitions(geo, *, h: float, zs: Sequence[float] | None = None, native=None,
                    algorithm: int = 8, recombine: bool = True, per_bay: bool = False,
                    glue_tol: float = 1e-3, options: dict | None = None,
                    recombination: int | None = None):
    """Mesh the partition mesher's partitions with Gmsh (benchmark only, decision 0019).

    Parameters
    ----------
    geo:
        The blade.
    h:
        Target element edge in metres, as given to the native mesher.
    zs:
        Span stations, as for :func:`~implicit_geometry_kernel.mesh.shell.partition_mesh`.
    native:
        A mesh from the partition mesher to take the partitions from; built
        with ``h`` and ``zs`` when omitted.
    algorithm:
        Gmsh 2D algorithm (``Mesh.Algorithm``); 8 is Frontal-Delaunay for quads.
    recombine:
        Recombine skin and web triangles into quads. Rib and tip faces stay
        triangles, as in the native mesh.
    recombination:
        ``Mesh.RecombinationAlgorithm``. Default 3 (Blossom full-quad), which
        had the best worst-element Jacobian of Gmsh's four on the benchmark
        blade; 1 (Blossom) with ``per_bay``, whose narrow bays full-quad
        cannot always split.
    glue_tol:
        Gluing tolerance as a fraction of ``h`` (``Geometry.ToleranceBoolean``):
        neighbouring lofts meet on the same mesh-line points but their edges
        agree only to interpolation accuracy.
    options:
        Extra Gmsh options (``{"Mesh.MeshSizeFromCurvature": 12}``), set last.
    per_bay:
        ``False`` (default): each partition piece between two rib (or tip, or
        member end) stations is one smooth loft through its station curves, so
        Gmsh places its own nodes along the span. ``True``: every span bay is
        its own ruled face, so the native stations are fixed node rows.

    Returns
    -------
    ShellMesh
        Gmsh's nodes and elements; each element takes the name, surface,
        partition, thickness, eccentricity and layers of the nearest native
        element of the same surface in the same bay (or rib station).
        ``constructor`` is ``"gmsh"`` on every element, so
        :meth:`~implicit_geometry_kernel.mesh.ShellMesh.provenance` reports
        ``mesher="gmsh"``. Requires the ``gmsh`` package (extra ``[mesh]``).
    """
    import gmsh

    from implicit_geometry_kernel.mesh.quality.metrics import _measure
    from implicit_geometry_kernel.mesh.quality import quality_rollup
    from implicit_geometry_kernel.mesh.shell.orient import _oriented
    from implicit_geometry_kernel.mesh.shell.partition_mesh import partition_mesh
    from implicit_geometry_kernel.mesh.shell.spanwise import _le_te_points
    from implicit_geometry_kernel.mesh.shell.types import MeshRecipe, ShellMesh

    if not float(h) > 0.0:
        raise ValueError("element size h must be positive")
    if native is None:
        native = partition_mesh(geo, h=float(h), zs=zs)
    rows = station_rows(native)
    patches = _bay_patches(native, rows)
    caps = _cap_stations(native)
    xyz = np.asarray(native.nodes, float)
    z_list = [float(z) for z in native.stations]

    gmsh.initialize()
    try:
        gmsh.option.restoreDefaults()  # options outlive finalize: start clean
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("partitions")
        # Neighbouring lofts interpolate the same mesh-line points; glue their
        # shared edges within a micrometre-scale tolerance so no slivers form.
        gmsh.option.setNumber("Geometry.ToleranceBoolean", float(glue_tol) * float(h))
        occ = gmsh.model.occ
        points: dict = {}
        curves: dict = {}

        def point(n: int) -> int:
            if n not in points:
                p = xyz[n]
                points[n] = occ.addPoint(float(p[0]), float(p[1]), float(p[2]))
            return points[n]

        def curve(piece: tuple) -> int:
            key = piece if piece[0] <= piece[-1] else piece[::-1]
            if key not in curves:
                tags = [point(n) for n in key]
                curves[key] = occ.addLine(*tags) if len(tags) == 2 else occ.addSpline(tags)
            return curves[key]

        # A patch group is one piece of one member over the bays between two
        # break stations (a rib or tip face, or where the member starts or
        # stops). Gmsh meshes each group as one face, so its nodes
        # are free along the span: only the native partitions and the faces
        # that end them are fixed.
        breaks = set(caps) | {0, len(z_list) - 1}
        groups: dict = {}  # group -> (surface, first bay, [piece at each station])
        for surf, member, k, j, pa, pb in patches:
            g = groups.get((member, k, "open"))
            if g is not None and g[2] == j and j not in breaks and per_bay is False:
                g[3].append(pb)
                g[2] = j + 1
                continue
            if g is not None:
                groups[(member, k, g[1])] = groups.pop((member, k, "open"))
            groups[(member, k, "open")] = [surf, j, j + 1, [pa, pb]]
        inputs: list[tuple[int, int]] = []
        meta: list[tuple[str, int]] = []  # (surface, first bay or station)
        for surf, j0, _j1, pieces in groups.values():
            wires = [occ.addWire([curve(p)]) for p in pieces]
            # Two sections make a ruled bay, as the native mesh; more make one
            # smooth loft through every station, which Gmsh meshes as one face.
            out = occ.addThruSections(wires, makeSolid=False, makeRuled=len(wires) == 2)
            for dim, tag in out:
                if dim == 2:
                    inputs.append((2, tag))
                    meta.append((surf, j0))
        for j, kinds in caps.items():
            ring = rows.get(("loop", j))
            if not ring:
                continue
            loop = occ.addCurveLoop([curve(p) for p in ring])
            for surf in kinds:
                face = occ.addPlaneSurface([loop])
                inputs.append((2, face))
                meta.append((surf, j))
        occ.synchronize()
        # Glue the patches into one conforming surface and split the rib faces
        # by the web patches that end on them.
        _, children = occ.fragment(inputs, [])
        occ.synchronize()
        label: dict = {}
        for k, kids in enumerate(children):
            for dim, tag in kids:
                if dim == 2 and tag not in label:
                    label[tag] = meta[k]
        gmsh.option.setNumber("Mesh.MeshSizeMin", float(h))
        gmsh.option.setNumber("Mesh.MeshSizeMax", float(h))
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.Algorithm", int(algorithm))
        gmsh.option.setNumber("Mesh.RecombinationAlgorithm", (1 if per_bay else 3) if recombination is None else int(recombination))
        for key, value in (options or {}).items():
            if isinstance(value, str):
                gmsh.option.setString(key, value)
            else:
                gmsh.option.setNumber(key, float(value))
        if recombine:
            for tag, (surf, _j) in label.items():
                if surf in ("skin", "web", "stringer", "trailing_edge_bond"):
                    gmsh.model.mesh.setRecombine(2, tag)

        gmsh.model.mesh.generate(2)
        tags, coords, _ = gmsh.model.mesh.getNodes()
        g_xyz = np.asarray(coords, float).reshape(-1, 3)
        index = {int(t): k for k, t in enumerate(tags)}
        elems: list[tuple[int, ...]] = []
        where: list[tuple[str, int]] = []
        for tag, info in sorted(label.items()):
            types, _, conns = gmsh.model.mesh.getElements(2, tag)
            for etype, conn in zip(types, conns):
                n_corner = {2: 3, 3: 4}.get(int(etype))
                if n_corner is None:
                    raise ValueError(f"unexpected Gmsh element type {int(etype)}")
                for row in np.asarray(conn, int).reshape(-1, n_corner):
                    elems.append(tuple(index[int(n)] for n in row))
                    where.append(info)
    finally:
        gmsh.option.restoreDefaults()
        gmsh.finalize()

    # Keep only the nodes the elements use, in first-use order.
    used: dict = {}
    for e in elems:
        for n in e:
            used.setdefault(n, len(used))
    pts = g_xyz[list(used)]
    elements = [tuple(used[n] for n in e) for e in elems]

    # Each Gmsh element takes the data of the nearest native element of the same
    # surface in the same bay (skin and webs) or at the same station (ribs, tip).
    native_c = np.array([xyz[list(e)].mean(axis=0) for e in native.elements])
    cand: dict = {}
    for i, s in enumerate(native.surface):
        cand.setdefault((s, int(native.bay[i])), []).append(i)
    cand = {k: np.asarray(v) for k, v in cand.items()}
    zs_arr = np.asarray(z_list, float)
    src = []
    for e, (surf, j) in zip(elements, where):
        c = pts[list(e)].mean(axis=0)
        if surf in ("skin", "web", "stringer", "trailing_edge_bond"):
            j = int(np.clip(np.searchsorted(zs_arr, c[2]) - 1, 0, len(z_list) - 2))
            if (surf, j) not in cand:  # a member absent from this bay in the native mesh
                j = min((jj for (s2, jj) in cand if s2 == surf), key=lambda jj: abs(jj - j))
        src.append(_nearest_rows(native_c, cand, (surf, j), c))
    surfaces = [native.surface[i] for i in src]
    _le, te_pts, _c = _le_te_points(geo, z_list)
    te_at = {z: np.asarray(te, float) for z, te in zip(z_list, te_pts)}
    elements, flipped = _oriented(pts, elements, surfaces, z_list, te_at)
    thickness = np.array([native.thickness[i] for i in src], float)
    mesh = ShellMesh(
        nodes=pts,
        elements=tuple(tuple(int(n) for n in e) for e in elements),
        name=tuple(native.name[i] for i in src),
        surface=tuple(surfaces),
        partition=tuple(native.partition[i] for i in src),
        thickness=thickness,
        eccentricity=np.array([native.eccentricity[i] for i in src], float),
        layers=tuple(native.layers[i] for i in src),
        layer_thicknesses=tuple(native.layer_thicknesses[i] for i in src),
        stations=tuple(z_list),
        n_source=len(pts),
        bay=tuple(int(native.bay[i]) for i in src),
        z0=tuple(native.z0[i] for i in src),
        z1=tuple(native.z1[i] for i in src),
        owner_z=tuple(native.owner_z[i] for i in src) if native.owner_z else (),
        side=tuple(native.side[i] for i in src) if native.side else (),
        wall_z=tuple(native.wall_z[i] for i in src) if native.wall_z else (),
        constructor=tuple("gmsh" for _ in src),
        flipped=tuple(int(f) for f in flipped),
        recipe=MeshRecipe(tip_h_over_c=None, h=float(h), h_over_c=None, n_span=None, region_h=(),
                          refine=(), edge=tuple(float(h) for _ in z_list)),
        geometry_digest=native.geometry_digest,
    )
    table, jmax = _measure(pts, mesh.elements, thickness, with_ratio=False)
    from implicit_geometry_kernel.provenance import collect_provenance

    record = collect_provenance("shell_mesh", inputs_digest=native.geometry_digest or None,
                                details={"benchmark": "gmsh", "gmsh_version": getattr(gmsh, "__version__", None),
                                         "native_digest": native.digest()})
    return replace(mesh, element_quality=table, quality=quality_rollup(mesh.partition, table, jmax), build=record)


__all__ = ["mesh_partitions", "station_rows"]
