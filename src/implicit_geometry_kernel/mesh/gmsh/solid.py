"""Gmsh meshes of the section's solid regions, to benchmark the kernel's solid meshes (plan L10).

The reference for the kernel's own solid meshes (decision 0050 rule 12). Both functions
start from the exact solid regions of a cut
(:func:`~implicit_geometry_kernel.blade.solid_regions`, decision 0032), not from any
mesh, and share no code with :func:`~implicit_geometry_kernel.mesh.section_solid_mesh`
or :func:`~implicit_geometry_kernel.mesh.layered_solid_mesh`:

* :func:`section_solid_mesh` hands Gmsh the polygons of one section. OpenCascade glues
  them into one plane partition (``fragment``) and Gmsh fills it with triangles.
* :func:`span_solid_mesh` joins the partitions of two or more stations, arc by arc,
  into ruled volumes and Gmsh fills them with tetrahedra.

A curve of the section is a chord polyline in the regions and stays one here, so every
vertex of a region is a node, and the mesh's area is the polygons' to round-off.

These are benchmarks, never a production mesh (decisions 0019, 0032 and 0049).
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.mesh.solid import SectionSolidMesh
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

#: Region kinds left out by ``regions="walls"``, as in ``mesh.section_solid_mesh``.
_FILL_KINDS = ("core",)
#: Gmsh's node order of a 10-node tetrahedron swaps its last two mid-side nodes; ours is VTK's.
_TET10 = (0, 1, 2, 3, 4, 5, 6, 7, 9, 8)

#: OpenCascade cannot build an edge shorter than its confusion distance, 0.1 micrometre.
_TOL = DEFAULT_TOLERANCES.coincident_at(100.0)

#: A face's place: region name, kind, layer key and position of the layer in its stack.
_Place = tuple[str, str, str, int]


@dataclass(frozen=True)
class SpanSolidMesh:
    """A tetrahedral mesh of a stretch of blade between stations (benchmark only).

    Attributes
    ----------
    z:
        The stations, increasing, metres.
    nodes:
        ``(N, 3)`` blade coordinates, metres.
    elements:
        ``(E, 4)`` or ``(E, 10)`` node indices, corners first (VTK order).
    region, region_kind, layer:
        Per element, its region, the region's kind and the layer key, named as on
        :class:`~implicit_geometry_kernel.mesh.SectionSolidMesh`; ``layer`` is ``""``
        where a region has several layers that its polygons do not separate.
    build:
        The build's provenance record.
    """

    z: np.ndarray
    nodes: np.ndarray
    elements: np.ndarray
    region: tuple[str, ...]
    region_kind: tuple[str, ...]
    layer: tuple[str, ...]
    build: Any = None

    @property
    def n_nodes(self) -> int:
        """Number of nodes."""
        return int(len(self.nodes))

    @property
    def n_elements(self) -> int:
        """Number of elements."""
        return int(len(self.elements))

    def volumes(self) -> np.ndarray:
        """``(E,)`` each element's volume, m³ (its edges are straight)."""
        X = self.nodes[self.elements[:, :4]]
        return np.linalg.det(X[:, 1:] - X[:, :1]) / 6.0

    def region_volumes(self) -> dict[str, float]:
        """Volume of each region, m³."""
        out: dict[str, float] = {}
        for name, v in zip(self.region, self.volumes()):
            out[name] = out.get(name, 0.0) + float(v)
        return out


@contextmanager
def _session(name: str) -> Iterator[Any]:
    """A Gmsh session on a model of its own; a session the caller has open is left as it was."""
    import gmsh

    own = not gmsh.isInitialized()
    if own:
        gmsh.initialize(["gmsh", "-v", "0"])
    current = "" if own else gmsh.model.getCurrent()
    gmsh.model.add(name)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)  # mid-side nodes stay on the straight edges
        for key in ("FromPoints", "FromCurvature", "ExtendFromBoundary"):
            gmsh.option.setNumber(f"Mesh.MeshSize{key}", 0)
        yield gmsh
    finally:
        gmsh.model.remove()
        gmsh.option.restoreDefaults()
        if own:
            gmsh.finalize()
        else:
            gmsh.model.setCurrent(current)


def _places(regions: Sequence[Any]) -> list[tuple[_Place, Any]]:
    """Each region's polygons with the place their material has: the whole region, then its partial layers."""
    out: list[tuple[_Place, Any]] = []
    for r in regions:
        partial = {key for key, _ in r.partials}
        rest = [k for k in r.layers if k not in partial]
        key = rest[0] if len(rest) == 1 and r.kind not in _FILL_KINDS else ""
        out.append(((r.name, r.kind, key, r.layers.index(key) if key else -1), r.polygon))
        out.extend(((r.name, r.kind, k, r.layers.index(k)), poly) for k, poly in r.partials)
    return out


def _fragment(gmsh: Any, regions: Sequence[Any], tol: float) -> dict[int, _Place]:
    """Add the regions to the OpenCascade model as one conforming plane partition: ``{face: place}``."""
    occ = gmsh.model.occ
    gmsh.option.setNumber("Geometry.ToleranceBoolean", tol)
    cells: dict[tuple[int, int], list[tuple[float, float, int]]] = {}
    lines: dict[tuple[int, int], int] = {}

    def point(x: float, y: float) -> int:
        i, j = int(np.floor(x / tol)), int(np.floor(y / tol))
        for cell in ((i + a, j + b) for a in (-1, 0, 1) for b in (-1, 0, 1)):
            for px, py, tag in cells.get(cell, ()):
                if np.hypot(px - x, py - y) <= tol:
                    return tag
        tag = occ.addPoint(x, y, 0.0)
        cells.setdefault((i, j), []).append((x, y, tag))
        return tag

    def loop(coords: Any) -> int:
        tags: list[int] = []
        for x, y in np.asarray(coords, float)[:, :2]:
            tag = point(float(x), float(y))
            if not tags or tags[-1] != tag:
                tags.append(tag)
        curves = []
        for a, b in zip(tags, tags[1:]):
            edge = (min(a, b), max(a, b))
            if edge not in lines:
                lines[edge] = occ.addLine(*edge)
            curves.append(lines[edge])
        return occ.addCurveLoop(curves)

    faces: list[tuple[int, int]] = []
    places: list[_Place] = []
    for place, polygon in _places(regions):
        for part in getattr(polygon, "geoms", None) or (polygon,):
            faces.append((2, occ.addPlaneSurface([loop(part.exterior.coords), *(loop(h.coords) for h in part.interiors)])))
            places.append(place)
    _, children = occ.fragment(faces, [])
    occ.synchronize()
    # A layer present over part of its region comes after the region, so its place wins.
    return {tag: place for place, kids in zip(places, children) for dim, tag in kids if dim == 2}


def _sizes(gmsh: Any, dim: int, walls: Sequence[int], h: float, wall_size: float) -> None:
    """Target edge ``wall_size`` in the wall entities and on their boundary, ``h`` elsewhere."""
    gmsh.option.setNumber("Mesh.MeshSizeMax", h)
    if wall_size >= h or not walls:
        return
    fld = gmsh.model.mesh.field
    tag = fld.add("Constant")
    fld.setNumber(tag, "VIn", wall_size)
    fld.setNumber(tag, "VOut", h)
    fld.setNumbers(tag, "SurfacesList" if dim == 2 else "VolumesList", list(walls))
    fld.setAsBackgroundMesh(tag)


def _collect(gmsh: Any, dim: int, places: dict[int, _Place], n: int) -> tuple[np.ndarray, np.ndarray, list[_Place]]:
    """Nodes, ``(E, n)`` elements and each element's place, for the entities in ``places``."""
    tags, coords, _ = gmsh.model.mesh.getNodes()
    index = np.zeros(int(np.max(tags)) + 1, int)
    index[np.asarray(tags, int)] = np.arange(len(tags))
    blocks: list[np.ndarray] = []
    where: list[_Place] = []
    for tag, place in sorted(places.items()):
        _, _, conns = gmsh.model.mesh.getElements(dim, tag)
        for conn in conns:
            block = index[np.asarray(conn, int)].reshape(-1, n)
            blocks.append(block)
            where.extend([place] * len(block))
    if not blocks:
        raise RuntimeError("Gmsh made no elements")
    elements = np.vstack(blocks)
    used, inverse = np.unique(elements, return_inverse=True)
    return np.asarray(coords, float).reshape(-1, 3)[used], inverse.reshape(elements.shape), where


def _checked(h: float, wall_size: float | None, order: int, regions: str) -> tuple[float, float]:
    if not float(h) > 0.0 or (wall_size is not None and not float(wall_size) > 0.0):
        raise ValueError("element sizes must be positive")
    if order not in (1, 2):
        raise ValueError(f"order must be 1 or 2, got {order!r}")
    if regions not in ("all", "walls"):
        raise ValueError(f"regions must be 'all' or 'walls', got {regions!r}")
    return float(h), float(h) if wall_size is None else float(wall_size)


def _regions_of(cut: Any, regions: str) -> list[Any]:
    from implicit_geometry_kernel.blade import solid_regions

    return [r for r in solid_regions(cut) if r.area > 0.0 and (regions == "all" or r.kind not in _FILL_KINDS)]


def _record(gmsh: Any, product: str, digest: str | None, **details: Any) -> Any:
    from implicit_geometry_kernel.provenance import collect_provenance

    return collect_provenance(product, inputs_digest=digest, details={
        "benchmark": "gmsh", "gmsh_version": getattr(gmsh, "__version__", None), **details})


def section_solid_mesh(cut: Any, h: float, *, wall_size: float | None = None, order: int = 1,
                       regions: str = "all", algorithm: int = 6, tol: float = _TOL) -> SectionSolidMesh:
    """Mesh a cut's solid regions with Gmsh triangles (benchmark only, decision 0032).

    Parameters
    ----------
    cut:
        A :class:`~implicit_geometry_kernel.blade.SectionCut`.
    h:
        Target element edge, metres. An edge is never longer than the chord of the region
        polygon it lies on.
    wall_size:
        Target edge in the walls (every region but the cores); ``h`` when omitted.
    order:
        1 for ``T3``, 2 for ``T6`` with straight edges.
    regions:
        ``"all"`` or ``"walls"``, as for the kernel's
        :func:`~implicit_geometry_kernel.mesh.section_solid_mesh`.
    algorithm:
        Gmsh 2D algorithm (``Mesh.Algorithm``); 6 is Frontal-Delaunay.
    tol:
        Vertices closer than this (metres) are one; at least OpenCascade's own 0.1 micrometre.

    Returns
    -------
    SectionSolidMesh
        Regions, kinds and layer keys as on the kernel's mesh, so the two compare region
        by region. ``layer`` is ``""`` and ``stack_position`` -1 where a region has several
        layers that its polygons do not separate. Gmsh knows no wall coordinates, so the
        frames are NaN and the node records empty. Requires the ``gmsh`` package (extra
        ``[mesh]``).
    """
    size, wall = _checked(h, wall_size, order, regions)
    solids = _regions_of(cut, regions)
    with _session("section_solid") as gmsh:
        places = _fragment(gmsh, solids, float(tol))
        _sizes(gmsh, 2, [f for f, p in places.items() if p[1] not in _FILL_KINDS], size, wall)
        gmsh.option.setNumber("Mesh.Algorithm", int(algorithm))
        gmsh.model.mesh.generate(2)
        if order == 2:
            gmsh.model.mesh.setOrder(2)
        nodes, elements, where = _collect(gmsh, 2, places, 3 * order)
        record = _record(gmsh, "section_solid_mesh", None, h=size, wall_size=wall, regions=regions,
                         algorithm=int(algorithm))
    xy = nodes[:, :2]
    p, q, r = (xy[elements[:, i]] for i in range(3))
    flip = (q[:, 0] - p[:, 0]) * (r[:, 1] - p[:, 1]) - (q[:, 1] - p[:, 1]) * (r[:, 0] - p[:, 0]) < 0.0
    elements[flip] = elements[flip][:, [0, 2, 1] if order == 1 else [0, 2, 1, 5, 4, 3]]
    n, blank = len(elements), np.full((len(elements), 2), np.nan)
    return SectionSolidMesh(
        z=float(cut.z), plane="z", order=int(order), nodes=xy, elements=tuple(elements), kinds=(f"T{3 * order}",) * n,
        region=tuple(w[0] for w in where), region_kind=tuple(w[1] for w in where), layer=tuple(w[2] for w in where),
        stack_position=np.array([w[3] for w in where], int), sublayer=np.zeros(n, int), tangent=blank,
        normal=blank.copy(), node_host=("",) * len(xy), node_a=np.full(len(xy), np.nan),
        node_n=np.full(len(xy), np.nan), row=np.full(n, -1), build=record,
        element_run=("",) * n, element_t=np.full(n, np.nan), e1=np.full((n, 3), np.nan), e3=np.full((n, 3), np.nan))


# --------------------------------------------------------------------------- span
@dataclass(frozen=True)
class _Partition:
    """One station's plane partition as a graph: faces bounded by arcs between junctions."""

    arcs: dict[Any, np.ndarray]             # arc key -> (n, 2) polyline
    ends: dict[Any, tuple[Any, Any]]        # arc key -> its junctions' keys
    junctions: dict[Any, np.ndarray]        # junction key -> point
    faces: dict[Any, tuple[_Place, tuple]]  # face key -> place, arc keys (in the order of ``arcs``)


def _numbered(items: dict[Any, list[tuple[Any, np.ndarray]]]) -> dict[Any, tuple[Any, np.ndarray]]:
    """``{id: (key, point)}``: items that share a name are told apart by a number, left to right."""
    out = {}
    for name, members in items.items():
        for k, (ident, p) in enumerate(sorted(members, key=lambda m: (float(m[1][0]), float(m[1][1])))):
            out[ident] = ((name, k), p)
    return out


def _partition(gmsh: Any, solids: Sequence[Any], tol: float) -> _Partition:
    """The regions' plane partition, its arcs and junctions named by the faces that meet there."""
    model = gmsh.model
    places = _fragment(gmsh, solids, tol)
    middle = {f: np.asarray(model.occ.getCenterOfMass(2, f)[:2], float) for f in places}
    by_place: dict[Any, list] = {}
    for f, place in places.items():
        by_place.setdefault(place, []).append((f, middle[f]))
    face_key = {f: key for f, (key, _) in _numbered(by_place).items()}
    point = {t: np.asarray(model.getValue(0, t, []), float)[:2] for _, t in model.getEntities(0)}
    beside: dict[int, frozenset] = {}
    at: dict[int, list[int]] = {}
    ends: dict[int, tuple[int, int]] = {}
    for _, c in model.getEntities(1):
        up, down = model.getAdjacencies(1, c)
        beside[c] = frozenset(face_key[int(f)] for f in up)
        ends[c] = (int(down[0]), int(down[-1]))
        for v in ends[c]:
            at.setdefault(v, []).append(c)
    loose = [v for v, cs in at.items() if len(cs) != 2 or beside[cs[0]] != beside[cs[1]]]
    # the outside counts as a face, so a junction on the boundary differs from one inside
    names: dict[Any, list] = {}
    for v in loose:
        names.setdefault(frozenset((f, len(beside[c]) == 1) for c in at[v] for f in beside[c]), []).append((v, point[v]))
    junction = {v: key for v, (key, _) in _numbered(names).items()}
    chains: list[tuple[int, int, np.ndarray]] = []  # first and last vertex, polyline
    alike: dict[Any, list] = {}                     # (faces beside, junctions) -> chains
    seen: set[int] = set()
    for v in loose:
        for c in at[v]:
            if c in seen:
                continue
            path, here, edge = [v], v, c
            while True:
                seen.add(edge)
                a, b = ends[edge]
                here = b if here == a else a
                path.append(here)
                if here in junction:
                    break
                edge = next(e for e in at[here] if e != edge)
            xy = np.array([point[p] for p in path])
            name = (beside[c], frozenset((junction[v], junction[here])))
            alike.setdefault(name, []).append((len(chains), xy[len(xy) // 2]))
            chains.append((v, here, xy))
    if len(seen) != len(beside):
        raise ValueError("a region boundary meets no other region: it cannot be joined along the span")
    arcs, arc_ends = {}, {}
    for n, (key, _) in _numbered(alike).items():
        first, last, arcs[key] = chains[n]
        arc_ends[key] = (junction[first], junction[last])
    faces = {key: (places[f], tuple(k for k in arcs if key in k[0][0])) for f, key in face_key.items()}
    return _Partition(arcs, arc_ends, {junction[v]: point[v] for v in loose}, faces)


def _same_topology(stations: Sequence[_Partition], zs: np.ndarray) -> None:
    first = stations[0]
    for z, s in zip(zs[1:], stations[1:]):
        for what in ("faces", "junctions", "arcs"):
            a, b = set(getattr(first, what)), set(getattr(s, what))
            if a != b:
                raise ValueError(f"the sections at z = {zs[0]:g} and {z:g} have different {what} "
                                 f"({len(a)} and {len(b)}): their regions cannot be joined")


def _common_parameters(lines: Sequence[np.ndarray], gap: float) -> tuple[np.ndarray, list[np.ndarray]]:
    """The polylines at one set of arc fractions, the vertices of all of them less those within ``gap`` of another."""
    fractions, length = [], 0.0
    for x in lines:
        s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1))])
        length = max(length, float(s[-1]))
        fractions.append(s / s[-1])
    keep = [0.0]
    for t in np.unique(np.concatenate(fractions)):
        if (t - keep[-1]) * length > gap and (1.0 - t) * length > gap:
            keep.append(float(t))
    ts = np.array([*keep, 1.0])
    return ts, [np.column_stack([np.interp(ts, f, x[:, i]) for i in range(2)]) for f, x in zip(fractions, lines)]


def span_solid_mesh(geo: Any, zs: Sequence[float], h: float, *, wall_size: float | None = None, order: int = 1,
                    regions: str = "all", tol: float = _TOL) -> SpanSolidMesh:
    """Mesh the solid regions between stations with Gmsh tetrahedra (benchmark only, decision 0032).

    Between two stations each region is the ruled solid through its two polygons. The
    partition of every station is cut into arcs between the points where regions meet;
    an arc and its image at the next station span one ruled face, shared by the regions
    on both its sides, so the solid is conforming whatever the polygons' vertex counts.

    Parameters
    ----------
    geo:
        The :class:`~implicit_geometry_kernel.blade.BladeGeometry`.
    zs:
        Two or more increasing stations, metres. More stations follow a blade that is not
        ruled between the first and the last.
    h:
        Target element edge, metres.
    wall_size:
        Target edge in the walls (every region but the cores); ``h`` when omitted.
    order:
        1 for 4-node, 2 for 10-node tetrahedra with straight edges.
    regions:
        ``"all"`` or ``"walls"``, as for :func:`section_solid_mesh`.
    tol:
        Vertices of one section closer than this (metres) are one; at least 0.1 micrometre.

    Returns
    -------
    SpanSolidMesh

    Raises
    ------
    ValueError
        Bad options, or stations whose regions do not meet in the same way (a web, cap or
        layer starts or stops between them).
    """
    size, wall = _checked(h, wall_size, order, regions)
    z = np.asarray(zs, float)
    if z.ndim != 1 or len(z) < 2 or not np.all(np.diff(z) > 0.0):
        raise ValueError("zs must be two or more increasing stations")
    stations = []
    for zk in z:
        with _session("station") as gmsh:
            stations.append(_partition(gmsh, _regions_of(geo.section_at(float(zk)), regions), float(tol)))
    _same_topology(stations, z)
    with _session("span_solid") as gmsh:
        places = _ruled_volumes(gmsh.model.geo, stations, z, gap=DEFAULT_TOLERANCES.fidelity * wall)
        gmsh.model.geo.synchronize()
        _sizes(gmsh, 3, [v for v, p in places.items() if p[1] not in _FILL_KINDS], size, wall)
        gmsh.model.mesh.generate(3)
        if order == 2:
            gmsh.model.mesh.setOrder(2)
        nodes, elements, where = _collect(gmsh, 3, places, 4 if order == 1 else 10)
        from implicit_geometry_kernel.blade import geometry_digest

        record = _record(gmsh, "span_solid_mesh", geometry_digest(geo, [float(v) for v in z]), h=size, wall_size=wall,
                         regions=regions)
    if order == 2:
        elements = elements[:, list(_TET10)]
    return SpanSolidMesh(z, nodes, elements, tuple(w[0] for w in where), tuple(w[1] for w in where),
                         tuple(w[2] for w in where), record)


def _ruled_volumes(g: Any, stations: Sequence[_Partition], z: np.ndarray, gap: float) -> dict[int, _Place]:
    """Build the bays' volumes in Gmsh's own geometry kernel: ``{volume: place}``."""
    joints = [{key: g.addPoint(float(p[0]), float(p[1]), float(zk)) for key, p in s.junctions.items()}
              for s, zk in zip(stations, z)]
    span = [{key: g.addLine(lo[key], hi[key]) for key in lo} for lo, hi in zip(joints, joints[1:])]
    rows: dict[Any, list[list[int]]] = {}    # arc -> per station, its curves
    walls: dict[Any, list[list[int]]] = {}   # arc -> per bay, its ruled faces
    for key, (start, end) in stations[0].ends.items():
        lines = [s.arcs[key] if s.ends[key][0] == start else s.arcs[key][::-1] for s in stations]
        if start == end:  # a closed arc: run every station's the same way round
            lines = [x if _turn(x) * _turn(lines[0]) > 0.0 else x[::-1] for x in lines]
        _, placed = _common_parameters(lines, gap)
        points = [[joints[k][start], *(g.addPoint(float(x), float(y), float(z[k])) for x, y in xy[1:-1]), joints[k][end]]
                  for k, xy in enumerate(placed)]
        rows[key] = [[g.addLine(a, b) for a, b in zip(p, p[1:])] for p in points]
        walls[key] = []
        for k in range(len(z) - 1):
            up = [span[k][start], *(g.addLine(a, b) for a, b in zip(points[k][1:-1], points[k + 1][1:-1])), span[k][end]]
            walls[key].append([
                g.addSurfaceFilling([g.addCurveLoop([rows[key][k][i], up[i + 1], -rows[key][k + 1][i], -up[i]])])
                for i in range(len(rows[key][k]))])
    places: dict[int, _Place] = {}
    for key, (place, arcs) in stations[0].faces.items():
        lids = [g.addPlaneSurface(g.addCurveLoops([c for a in arcs for c in rows[a][k]])) for k in range(len(z))]
        for k in range(len(z) - 1):
            shell = g.addSurfaceLoop([lids[k], lids[k + 1], *(f for a in arcs for f in walls[a][k])])
            places[g.addVolume([shell])] = place
    return places


def _turn(xy: np.ndarray) -> float:
    x, y = xy[:, 0], xy[:, 1]
    return float(np.sum(x[:-1] * y[1:] - x[1:] * y[:-1]))


__all__ = ["SpanSolidMesh", "section_solid_mesh", "span_solid_mesh"]
