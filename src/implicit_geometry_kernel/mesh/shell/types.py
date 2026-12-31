"""The shell mesh record types: :class:`ShellMesh` and :class:`MeshRecipe`.

Kept apart from the meshers so that each mesher (``shell_mesh``,
``partition_mesh``) imports the types without importing the other.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, ClassVar

import numpy as np

from implicit_geometry_kernel.mesh.quality import QUALITY_DTYPE, MeshRunQuality
from implicit_geometry_kernel.mesh.tables import CORNER_DTYPE, EDGE_DTYPE


@dataclass(frozen=True)
class MeshRecipe:
    """The controls that built a shell mesh, and the edge they resolved.

    ``tip_h_over_c`` is the fraction in force (the default or a caller's
    ``h_over_c``). It is ``None`` when the mesh was sized by ``h`` alone or by
    a station count. ``edge`` is that target length at each station, and empty
    in count mode. ``h_over_c`` records only a fraction the caller passed.
    ``junction_refine`` is the partition mesher's junction refinement ratio,
    ``None`` when off. ``section_curve`` is ``"spline"`` when the partition
    mesher put station nodes on smooth section curves, else ``"polyline"``.
    """

    tip_h_over_c: float | None
    h: float | None
    h_over_c: float | None
    n_span: int | None
    region_h: tuple[tuple[str, float], ...]
    refine: tuple[tuple[float, float, float], ...]
    edge: tuple[float, ...]
    junction_refine: float | None = None
    section_curve: str = "polyline"


#: Kinds of :class:`SkeletonLine` (decision 0015). ``ring_start`` is the skin
#: loop's seam; ``web_line`` is a mesh line across a web (a band edge on it).
SKELETON_LINE_KINDS = ("junction", "partition_boundary", "band", "free_edge", "ring_start", "web_line")


@dataclass(frozen=True)
class SkeletonLine:
    """One tagged skeleton line of a shell mesh, with its node at each station (decision 0015).

    A skeleton line is a mesh line along the span where partitions or members
    meet: a web foot on the skin, a partition boundary, a sub-partition band
    edge, a free member edge, or the skin loop's seam. Its node at each
    station is shared by every element that meets there, so consumers find a
    junction or a boundary by its node ids, not by matching coordinates.

    Attributes
    ----------
    key:
        Stable identity along the span, as the mesher keys the line:
        ``("junction", web, end)``, ``("partition_boundary", ((kind_a, kind_b),
        foot_line), n)``, ``("band", name, edge)``, ``("free_edge", member,
        end)``, ``("ring_start",)`` or ``("web_line", web, key)``.
    kind:
        One of :data:`SKELETON_LINE_KINDS`.
    member:
        The web or stringer of a ``junction``, ``free_edge`` or ``web_line``,
        the band of a ``band`` line, else ``""``.
    node:
        Node id at each of :attr:`ShellMesh.stations`; ``-1`` where the line
        has no node (its member is absent there).
    held:
        True at stations where the line's feature is absent and the line is
        held between its neighbours (decision 0018). A held line is still a
        mesh line; it carries no junction or boundary there.
    offset:
        Metres along the member from the feature's own place to the node at each
        station: a layer edge or partition boundary closer than a tenth of the
        element size to another line stands on that line (R9.27, R9.36). 0 where
        it did not move or is absent; empty from meshers that move no line.
    """

    key: tuple
    kind: str
    member: str
    node: tuple[int, ...]
    held: tuple[bool, ...]
    offset: tuple[float, ...] = ()

    @property
    def terminates(self) -> bool:
        """True when the feature starts or stops inside the meshed span (held or absent at some station)."""
        return any(self.held) or any(n < 0 for n in self.node)


@dataclass(frozen=True)
class ShellMesh:
    """Nodes and elements of the blade shell, with per-element shell data.

    ``elements[i]`` lists node indices (3 for a rib or tip triangle, 4 for a quad)
    in loop order. The per-element tuples share that index. Normals (right-hand
    rule on that order) point out of the section on the skin, towards the
    trailing edge on webs, and along +z on ribs and the tip closure; a cap
    stack's mid-plane lies ``eccentricity`` inside the skin, along -normal.

    ``nodes`` are in the kernel's Cartesian order (``FRAME``, ``"xyz"``; R1.11,
    decision 0025), B in swapped order (``FIELD_FRAMES``, plan CR14).
    """

    FRAME: ClassVar[str] = "xyz"
    FIELD_FRAMES: ClassVar[dict] = {
        "nodes": ("xyz", "point", "m"), "thickness": (None, "scalar", "m"), "eccentricity": (None, "scalar", "m"),
        "element_quality": (None, "scalar", "1"), "section_distance": (None, "scalar", "m"),
        "edges": (None, "scalar", "index"), "corners": (None, "scalar", "index"), "node_arc": (None, "scalar", "m"),
    }

    nodes: np.ndarray
    elements: tuple[tuple[int, ...], ...]
    name: tuple[str, ...]
    """Mesh region: a skin region (``cap_su``, ``bay_pr_0``, …), a web, a rib cell or the tip closure."""
    surface: tuple[str, ...]
    """``skin``, ``web``, ``rib`` or ``tip_closure``."""
    partition: tuple[str, ...]
    """The cut's partition the element lies on (``spar_cap_suction_surface``, a rib name, …)."""
    thickness: np.ndarray
    """Gauge of the node surface in metres. On the skin it is the skin's own, a cap left out
    (the nodes are the skin mid-surface, half of it inside the outer mould line); on webs, ribs
    and the tip closure it is the wall's. A stack's total is ``sum(layer_thicknesses[i])``."""
    eccentricity: np.ndarray
    """Cap eccentricity of the partition (``ShellRun.eccentricity_m``, m): half the cap stack; 0 off the caps.

    Derived from the stack, not independent (decision 0036): the stack's mid-plane is at
    ``n = -eccentricity``; ``mesh.layer_intervals`` gives each layer's ``(n0, n1)``."""
    layers: tuple[tuple[str, ...], ...]
    layer_thicknesses: tuple[tuple[float, ...], ...]
    stations: tuple[float, ...] = field(default=())
    quality: tuple[MeshRunQuality, ...] = field(default=())
    """Per-partition rollup of :attr:`element_quality`."""
    recipe: MeshRecipe | None = None
    """The size controls and the resolved edge at each station."""
    element_quality: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=QUALITY_DTYPE))
    """One quality row per element: aspect, skew, angles, Jacobian, area, shell volume, volume ratio, warp."""
    n_source: int = 0
    """Skin and web nodes occupy ``nodes[:n_source]``. Interior rib and tip nodes follow."""
    bay: tuple[int, ...] = ()
    """Span bay index of each element. Ribs and the tip use the station index."""
    z0: tuple[float, ...] = ()
    z1: tuple[float, ...] = ()
    owner_z: tuple[float, ...] = ()
    """Span station (m) whose section names the element's partition. The bay root for a
    quad; the station itself for a rib or tip triangle. The element's wall is read at
    :attr:`wall_z`.
    Empty from the ruled-strip mesher, which is removed in 0.9.9."""
    constructor: tuple[str, ...] = ()
    """How the element was built: ``ruled``, ``midspan_split``, ``step_patch``, ``transition``, ``fan``, ``interior``."""
    n0: tuple[int, ...] = ()
    """Node count of the region on the root side of the bay. Zero on a rib or the tip."""
    n1: tuple[int, ...] = ()
    flipped: tuple[int, ...] = ()
    """1 when orientation reversed the element's loop."""
    node_origin: tuple[str, ...] = ()
    """Per node: ``station``, ``span_mid``, ``centroid``, ``station_as_midpoint``, or ``interior``."""
    section_distance: np.ndarray = field(default_factory=lambda: np.empty(0))
    """Distance of each node from the section at its span. Station samples are zero."""
    valence: tuple[int, ...] = ()
    edges: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=EDGE_DTYPE))
    """One :data:`~implicit_geometry_kernel.mesh.tables.EDGE_DTYPE` row per undirected pair."""
    loops: tuple = ()
    counts: tuple = ()
    station_log: tuple = ()
    strips: tuple = ()
    near_miss: tuple = ()
    junctions: tuple = ()
    valence_defects: tuple[int, ...] = ()
    edge_sagitta: dict = field(default_factory=dict)
    corners: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=CORNER_DTYPE))
    """One :data:`~implicit_geometry_kernel.mesh.tables.CORNER_DTYPE` row per element corner. Not recomputed on export."""
    diagonal_min: tuple[float, ...] = ()
    """Shortest distance between non-adjacent nodes of each element, metres. A collapsed fan is a tiny diagonal."""
    skeleton: tuple[SkeletonLine, ...] = ()
    """Tagged skeleton lines with their node ids (partition mesher only; empty from the ruled-strip mesher)."""
    geometry_digest: str = ""
    """SHA-256 of the blade geometry at :attr:`stations` (:func:`~implicit_geometry_kernel.blade.digest.geometry_digest`); empty if unknown."""
    side: tuple[str, ...] = ()
    """The skin side of each element, ``suction_surface`` or ``pressure_surface`` on
    the skin and ``""`` on webs, ribs and the tip closure. Empty from the ruled-strip mesher."""
    node_host: tuple[str, ...] = ()
    """Per node, the host its parameters live on (decisions 0038 and 0055). That is
    ``"loop"`` for a node on the skin loop, the member's name for a node on a web or on
    the trailing-edge bond only, and ``"face"`` for a node inside a rib or the tip
    closure (see ``node_face``). Filled by :func:`~implicit_geometry_kernel.mesh.shell_mesh`."""
    node_arc: np.ndarray = field(default_factory=lambda: np.empty(0))
    """Per node, its arc position in metres on ``node_host`` at its station. That is the loop
    coordinate of ``ShellGraph.arc_intervals`` (decision 0037) or the distance along
    the member; NaN for a node inside a face. With the node's ``z`` this is the parameter
    point the node is the geometry at."""
    partition_shares: tuple[tuple[tuple[str, float], ...], ...] = ()
    """Per element, ``((partition, share), ...)``: the partitions the element covers and its
    share of area on each, its own first (R9.42). An element beside a strip narrower than a
    tenth of the local edge covers the strip, and carries its wall and layers at that share.
    Empty where every element is wholly on its own partition."""
    layer_angles: tuple[tuple[float, ...], ...] = ()
    """Per element, aligned with ``layers``: each layer's fibre angle in radians,
    counter-clockwise about the element normal from ``e1`` of its laminate frame E
    (``mesh.shell.frames.element_axes``), in
    ``(-pi/2, pi/2]``. Set by :func:`~implicit_geometry_kernel.mesh.apply_layer_extents`
    from the extents' fibre rules (decision 0051); NaN for a layer with no rule. Empty
    when no rule was given: the kernel then reports no angles."""
    blocks: Any = None
    """A ``mesh.shell.BlockGraph`` on a mesh of the partition mesher, None on a mesh
    built another way. It is the mesh's topology as decided and checked before any
    node was placed (decision 0052): every member's mesh lines, where each stands at
    each station and the column count of each segment there. Line keys are those of
    ``skeleton``."""
    build: Any = field(default=None, compare=False, repr=False)
    """The :class:`~implicit_geometry_kernel.provenance.Provenance` made when the mesh was
    built (see :meth:`provenance_record`); ``None`` until then for a hand-made mesh."""
    node_face: dict = field(default_factory=dict, compare=False, repr=False)
    """Per node inside a rib or the tip closure (host ``"face"``): ``(ring, weights)``, the
    node ids of the face's boundary and one weight each, summing to one, with
    ``nodes[k] = weights @ nodes[ring]`` (mean value coordinates, decision 0055;
    :func:`~implicit_geometry_kernel.mesh.face_coordinates`). Empty until
    :func:`~implicit_geometry_kernel.mesh.shell_mesh` fills it."""
    wall_z: tuple[float, ...] = ()
    """Span position (m) of the section that gives the element its ``thickness``,
    ``eccentricity``, ``layers`` and ``layer_thicknesses``: one section per element (BG-067),
    half-way along its bay (BG-340). It is the owning station (:attr:`owner_z`) where the
    section half-way does not have the element's partition, and the station itself for a rib
    or tip triangle. Empty on a mesh that was not built by the partition mesher."""

    @property
    def quads(self) -> tuple[int, ...]:
        return tuple(i for i, e in enumerate(self.elements) if len(e) == 4)

    @property
    def triangles(self) -> tuple[int, ...]:
        return tuple(i for i, e in enumerate(self.elements) if len(e) == 3)

    @property
    def polygons(self) -> tuple[int, ...]:
        return tuple(i for i, e in enumerate(self.elements) if len(e) > 4)

    def pentagon_rows(self, element: int, *, tol: float = 1e-9) -> tuple[tuple[int, ...], tuple[int, ...]] | None:
        """The two rows of a five-sided skin or web element: ``(wide, narrow)`` node ids.

        With ``transitions="pentagon"`` a column count changes by one between
        two stations in one five-sided element: three nodes on one station
        (``wide``) and two on the other (``narrow``), both given in the same
        direction along their rows, so ``wide[0]``-``narrow[0]`` and
        ``wide[2]``-``narrow[1]`` are the element's two edges across the bay.
        The element's own nodes run round it the way its surface's quads do
        (one normal per surface), from any of the five.

        Parameters
        ----------
        element : int
            Index of the element in ``elements``.
        tol : float, optional
            Largest difference in span position, in metres, between two nodes
            of one row.

        Returns
        -------
        tuple of tuple of int, or None
            ``(wide, narrow)``: the three node ids on one station and the two
            on the other. ``None`` for any other element, and for five nodes
            that are not such rows.
        """
        e = tuple(int(k) for k in self.elements[element])
        if len(e) != 5 or self.surface[element] not in ("skin", "web"):
            return None
        z = [float(np.asarray(self.nodes[k], float)[2]) for k in e]
        for start in range(5):
            wide, narrow = [(start + k) % 5 for k in range(3)], [(start + 4) % 5, (start + 3) % 5]
            if (max(z[k] for k in wide) - min(z[k] for k in wide) <= tol and abs(z[narrow[0]] - z[narrow[1]]) <= tol
                    and abs(z[wide[0]] - z[narrow[0]]) > tol):
                return tuple(e[k] for k in wide), tuple(e[k] for k in narrow)
        return None

    def station_nodes(self, index: int, *, tol: float = 1e-9) -> np.ndarray:
        """Sorted ids of the nodes on station ``stations[index]`` (``0`` is the root, ``-1`` the tip).

        Every node within ``tol`` (m) of the station's ``z``: the skin and web
        rings and the interior nodes of a rib or tip closure there.

        Parameters
        ----------
        index : int
            Station index into ``stations``.
        tol : float, optional
            Distance in metres from the station's ``z`` (default 1e-9).

        Returns
        -------
        numpy.ndarray
            Node ids, sorted.
        """
        if not self.stations:
            raise ValueError("the mesh has no stations")
        z = float(self.stations[index])
        return np.flatnonzero(np.abs(np.asarray(self.nodes, float)[:, 2] - z) <= tol)

    def edge_use(self) -> dict[tuple[int, int], int]:
        """How many elements use each edge (2 on a smooth sheet, more at a junction).

        Returns
        -------
        dict
            Edge ``(i, j)``, ``i < j``, to its element count.
        """
        out: dict[tuple[int, int], int] = {}
        for e in self.elements:
            for a, b in zip(e, e[1:] + e[:1]):
                if a == b:
                    continue
                key = (a, b) if a < b else (b, a)
                out[key] = out.get(key, 0) + 1
        return out

    def digest(self) -> str:
        """SHA-256 of the mesh content: nodes, connectivity, surfaces, partitions, thickness, eccentricity.

        Coordinates and properties are rounded to 12 decimals (metres) before
        hashing, so noise in the last bits changes the digest only when a value
        sits on a rounding boundary. Two meshes with the same digest are the
        same mesh for a solver.

        Returns
        -------
        str
            Hex digest.
        """
        import hashlib

        h = hashlib.sha256()

        def floats(a) -> None:
            arr = np.round(np.asarray(a, dtype=np.float64), 12) + 0.0  # +0.0 folds -0.0
            h.update(np.ascontiguousarray(arr, dtype="<f8").tobytes())

        def strings(values) -> None:
            h.update("\x1f".join(str(v) for v in values).encode("utf-8"))
            h.update(b"\x1e")

        floats(self.nodes)
        h.update(np.asarray([len(e) for e in self.elements], dtype="<i8").tobytes())
        h.update(np.asarray([i for e in self.elements for i in e], dtype="<i8").tobytes())
        strings(self.surface)
        strings(self.partition)
        floats(self.thickness)
        floats(self.eccentricity)
        return h.hexdigest()

    @property
    def mesher(self) -> str:
        """The mesher that built the skin and web elements.

        ``"partition"`` for the (t, z) partition mesher, ``"gmsh"`` for the Gmsh
        benchmark mesh, ``"mixed"`` when both appear, and ``"unknown"`` when the mesh
        has no skin or web elements or does not record how they were built.
        """
        sheet = {c for c, s in zip(self.constructor, self.surface) if s in ("skin", "web")}
        known = sheet & {"partition", "gmsh"}
        if len(known) == 1 and sheet <= known:
            return next(iter(known))
        return "mixed" if len(known) > 1 else "unknown"

    def provenance_record(self) -> Any:
        """The :class:`~implicit_geometry_kernel.provenance.Provenance` of this mesh.

        :func:`~implicit_geometry_kernel.mesh.shell_mesh` makes it while it builds the
        mesh (so its events and environment are the build's). A mesh made another way
        gets one on first call, kept for later calls. ``details`` always reflects this
        mesh's size controls, counts and digest; ``inputs_digest`` is the geometry digest.

        Returns
        -------
        implicit_geometry_kernel.provenance.Provenance
            The mesh's build record.
        """
        from implicit_geometry_kernel.provenance import collect_provenance

        record = self.build
        if record is None:
            record = collect_provenance("shell_mesh", inputs_digest=self.geometry_digest or None)
            object.__setattr__(self, "build", record)
        recipe = self.recipe
        details = {
            "mesher": self.mesher,
            "h": None if recipe is None else recipe.h,
            "h_over_c": None if recipe is None else recipe.h_over_c,
            "n_span": None if recipe is None else recipe.n_span,
            "junction_refine": None if recipe is None else recipe.junction_refine,
            "section_curve": "polyline" if recipe is None else recipe.section_curve,
            "stations": [float(z) for z in self.stations],
            "n_nodes": int(len(self.nodes)),
            "n_elements": int(len(self.elements)),
            "digest": self.digest(),
            "geometry_digest": self.geometry_digest or None,
        }
        return record.with_details(**details)

    def provenance(self) -> dict:
        """What built this mesh, as one JSON-ready dict (decision 0047).

        The :meth:`provenance_record` as a dict (kernel version and git commit,
        dependency versions with GEOS, platform, tolerance set, ``IGK_*``
        settings, events, time), with the mesh facts of its ``details`` also at the
        top level as before 0.9.15: ``mesher`` (see :attr:`mesher`), size controls,
        ``stations``, counts, ``digest`` (:meth:`digest`) and ``geometry_digest``,
        which identifies the blade input at the mesh stations (``None`` when the mesh
        was built without it).

        Returns
        -------
        dict
            JSON-ready record.
        """
        record = self.provenance_record()
        out = record.to_dict()
        out.update(out["details"])
        return out


__all__ = ["MeshRecipe", "SKELETON_LINE_KINDS", "ShellMesh", "SkeletonLine"]
