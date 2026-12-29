"""The section-plane solid mesh of a cut or jet (decision 0049, BG-106).

:func:`section_solid_mesh` meshes the material of one section on the regions that
tile it (decision 0042), with every layer interface and region boundary a mesh line,
so the mesh conforms with no ties:

- **Skin loop.** The loop partitions (skins, caps merged into their skin, trailing-edge
  closures) are one layered band around the section. Columns stand on stations of the
  loop's mid-line coordinate ``a`` (decision 0037): each column runs from the outer
  mould line, ``n = +g / 2`` with ``g`` the run's gauge, inward through the layers of
  its partition, outermost first (decision 0036). Where two runs meet at a corner the
  column is the mitre of their normals. A layer whose constructive polygon covers only
  part of its run (a spar cap that ends at a web face) is present between its end faces,
  and each end face is a column: the column runs along the face itself.
- **Webs.** Each web is a straight layered band between the loop's inner faces. Its row
  lines (layer interfaces and rows) meet the inner face at stations of the loop, so the
  web's end nodes are loop nodes; a loop node on a web face (a cap's end face against
  the web) is a node of the web's face.
- **Trailing-edge wedge.** Where the section is thinner than two loop stacks, each
  side's column ends on the medial axis of the outer mould line and the two sides share
  their medial nodes: a station on one side is paired with the station on the other
  whose column passes through the same medial point. Rows are scaled to fit. At the
  trailing-edge corner the column has no length, so the elements next to it are
  triangles.
- **Cells.** Region material that is neither loop nor web (sandwich cores filling a
  cell) is filled with triangles conforming to the loop and web nodes around it.

Elements are linear (``Q4``, ``T3``) or quadratic (``Q8``, ``T6``); a quadratic
element's mid-side nodes lie on the true curves of the wall (the loop's mid-line cubic
and its offsets). Every element carries keys, not stacks: its region (the shell-graph
partition), kind, layer key and stack position, plus the wall tangent and normal. Every
node carries its parameters through the wall (decision 0038): the host (``"loop"``, a
web name, or a fill region), the arc coordinate ``a`` and the offset ``n``.

Geometry only: no material, ply angle or stiffness (decision 0001). The API is
provisional (U5) until the first consumers have switched.
"""

from __future__ import annotations

import dataclasses

from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, ClassVar, cast

import numpy as np

from implicit_geometry_kernel.blade.patch import _spline_second
from implicit_geometry_kernel.blade.skeleton import run_t
from implicit_geometry_kernel.mesh.solid.bends import TightBend, tight_bends
from implicit_geometry_kernel.mesh.solid.blunt import BaseFace, base_corners, base_face, wedge_on_base
from implicit_geometry_kernel.mesh.solid.chords import chord_area, mean_thickness
from implicit_geometry_kernel.mesh.solid.closure import (
    FacingColumns, cut_to, interface_columns, leaving_depth, rows_between, tail_events, true_depth,
)

from implicit_geometry_kernel.geos import orientations, point_in_ring
from implicit_geometry_kernel.mesh.solid.face_feet import FaceFoot, corner_lines, foot_on_face, foot_point, share_of, split_inner
from implicit_geometry_kernel.mesh.solid.fans import Fan
from implicit_geometry_kernel.mesh.solid.overlaps import check_overlaps
from implicit_geometry_kernel.provenance import emit_event
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL

# Tolerances (the kernel's tolerance model, ``tolerance.py``). Lengths along and through
# the walls compare to the element size ``h``: stations, feet and faces closer than
# ``_MERGE * h`` are one; a point within ``_ON_FACE * h`` of a face is on it.
_MERGE = _TOL.fidelity
_ON_FACE = 0.01 * _TOL.fidelity
_COINCIDENT = _TOL.coincident
_SOLVE = _TOL.solve
# Round-off guards: sums of a few metre-scale numbers, sums of layer thicknesses, and
# the floor under a divisor.
#: A cap's end face within this fraction of the wall gauge of a run end is that run
#: end's column: the constructive polygons are chord polylines, so a cap that ends on
#: a partition boundary lands a few percent of the gauge from it. Each move is a
#: provenance event with its margin (decision 0050 rule 8).
_FACE_SNAP = 0.05
#: Share of a run's gauge by which its curve may bow off the straight edge between two points of the
#: outline, so also how far the wall's outer face may stand off the outline. It must stay below the
#: quarter of a gauge from which ``_wedge`` reads the outline as another wall. It need not tell a
#: smooth edge from an overshoot: an edge kept straight is the outline itself, which is within its
#: own sagitta of the true curve (R14, Definition 1).
_BOW = 0.15
#: Turn of the mid-line at a point inside a run from which the point is a corner with a column of its own.
_CORNER_TURN = np.pi / 6.0
#: How far from the loop's corner, and how high, a blunt base of a trailing-edge wedge can be, in wall stacks:
#: from two stacks up the hollow reaches the base, which is then a wall of its own (blunt.base_face).
_BASE_REACH = 4.0
#: How far a wall region's meshed area may be from the region's own once the slivers under its
#: edges are taken off (R14 Section 3.4): this share of it, or this share of the square of its
#: mean thickness (a node a little off a mitre or a web's foot moves an area of that order).
_REGION_AREA = 1.0 / 640.0
_REGION_CORNER = 1.0 / 32.0
#: The share for a core. The section cuts its cores along plumb lines where a web leans (BG-205),
#: and the mesh along the web, so a core can differ by the wedge between the two.
_CORE_AREA = 0.2
#: A cell belongs to the core that holds most of the area of this many of its largest triangles.
_CORE_VOTES = 64
#: Angle between the medial disc's two contact radii from which the two walls lie face to face
#: (180 degrees in a slab, 90 at a square corner).
_FACING = 2.0 * np.pi / 3.0
_SUM_ROUNDOFF = 4096.0 * float(np.finfo(float).eps)
_ROUNDOFF = 8.0 * float(np.finfo(float).eps)
_TINY = float(np.finfo(float).tiny)

__all__ = ["SectionSolidMesh", "section_solid_mesh"]

#: Element kinds by order: (quadrilateral, triangle).
_KINDS = {1: ("Q4", "T3"), 2: ("Q8", "T6")}


@dataclass(frozen=True)
class SectionSolidMesh:
    """A conforming 2D mesh of one section's solid material (decision 0049).

    Attributes
    ----------
    z:
        Span position of the section, metres.
    plane:
        ``"z"`` (blade ``(x, y)`` at ``z``) or ``"normal"`` (the jet's normal-plane
        coordinates).
    order:
        1 (``Q4``/``T3``) or 2 (``Q8``/``T6``, mid-side nodes on the true curves).
    nodes:
        ``(N, 2)`` node coordinates in the plane, metres.
    elements:
        Per element, its node indices: corners counter-clockwise, then (order 2) the
        mid-side nodes of edges ``0-1, 1-2, ...``.
    kinds:
        Per element, ``"Q4"``, ``"Q8"``, ``"T3"`` or ``"T6"``.
    region:
        Per element, the region it belongs to: the shell-graph partition (a loop
        partition or a web) or a fill region (a core); the names of
        ``SectionCut.solid_regions()``.
    region_kind:
        Per element, that region's kind (``skin``, ``cap``, ``web``, ``core``, ...).
    layer:
        Per element, the layer key of the material it is in (a key of the partition's
        stack, or ``split``'s sub-layer through it), never a laminate.
    stack_position:
        Per element, the index of its layer in the partition's stack, innermost first;
        -1 for a fill region.
    sublayer:
        Per element, the index of its sub-layer when the layer was split
        (``split``), innermost first; 0 otherwise.
    tangent, normal:
        ``(E, 2)`` the wall direction at the element (along ``a`` on the loop, along
        the web on a web) and the stacking direction ``n`` (out of the section on the
        loop; the web's left normal on a web). NaN in a fill region.
    node_host:
        Per node, ``"loop"``, a web's name, or the fill region's name.
    row:
        Per element, its row within its layer (or sub-layer), from the outer mould line
        inward on the loop and from the web's left face on a web; -1 in a fill region.
    build:
        The build's provenance record (see :meth:`provenance_record`).
    element_run, element_t:
        Per element, the shell-graph run its wall belongs to (a loop partition, a web or
        the trailing-edge bond) and the run's parameter ``t`` at the element's centroid:
        the ``(name, t)`` of ``BladeField.reference_frame``. ``""`` and NaN in a fill region.
    e1, e3:
        ``(E, 3)`` each wall element's frame E in ``xyz`` (decisions 0044, 0046, 0050
        rule 6): ``e3`` the field's wall normal and ``e1`` the reference-axis tangent
        projected onto the wall, so on a twisted, tapered or bent blade ``e1`` leaves the
        section plane (the fibre tilt). Read from the blade field when the mesh is built
        from a jet or given ``field``; NaN otherwise and in a fill region. :attr:`basis`
        is the full frame; the 2D ``tangent`` and ``normal`` are its in-plane traces.
    node_run, node_t, node_stack, node_entry, node_fraction, node_scale:
        Each wall node's place on the field (decision 0050 rules 3 and 10): its run and
        the run's parameter ``t``, its stack (an index into :attr:`stacks`), the entry of
        that stack it lies in and its fraction through it, and the depth scale of its
        column (1, or less in the trailing-edge wedge). With them a node is a function
        of the field: on the loop the outer mould line point less the depth of the
        layers above it, on a web the web's mid-line plus its offset. ``""``, NaN and -1
        in a fill region.
    stacks:
        The stacks the nodes refer to, each a tuple of ``(layer key, share)`` entries in
        node order (outermost first on the loop, left face first on a web); ``share`` is
        the entry's part of its layer key's thickness (1, or a ``split`` proportion).
    outward:
        +1 where the loop's outward normal is the left normal of its runs, -1 where it
        is the right.
    feet:
        The loop nodes whose column is a web's foot, each ``(node, web, t, stack, entry,
        fraction)``: the web row line the column stands on, recorded as a web node is.
        Such a column slides along the loop with the web's face.
    outline:
        The nodes on the outer mould line past the corner of a medial trailing edge, each
        ``(node, s)``. The field carries no run there, so the record is the node's place on
        the blade's closed outline (``BladeGeometry.oml_polyline``): ``s`` is the index of
        the outline's point before it plus the fraction to the next.
    node_ident:
        Per node, its name by its place in the mesh's topology, not by coordinates: a
        loop node ``("loop", column name, depth index)``, a web node ``("web", web,
        line, column name)``, a wall element's mid-side node ``("mid", end, end)``;
        ``None`` for a fill region's own nodes. Two meshes of one topology at two
        stations give the same node the same name (the layered solid joins by it).
    wall_stacks, element_stack:
        With ``extents``: the stacks the wall elements stand in, each a tuple of ``(layer
        key, thickness in metres)`` innermost first (from the first face on a web), and per
        element the index of its own; -1 in a fill region. A layer is whole here, whatever
        ``split``; where its thickness varies along the wall it is the one at the middle of
        the element. Empty without ``extents``.
    extents:
        The extents the mesh was built with.
    node_edge:
        With ``extents``: the nodes on an extent's edge, each ``(node, index in
        extents, 0 or 1 for the start or the end of its window)``: the node follows the edge
        along the span.
    node_a, node_n:
        ``(N,)`` each node's arc coordinate and offset through the wall: on the loop the
        shared mid-line coordinate ``a`` (``ShellGraph.arc_intervals``) and ``n`` from
        the mid-line along the outward normal; on a web the distance along the web from
        its first point and the offset along its left normal. NaN inside a fill region.
    """

    z: float
    plane: str
    order: int
    nodes: np.ndarray
    elements: tuple[np.ndarray, ...]
    kinds: tuple[str, ...]
    region: tuple[str, ...]
    region_kind: tuple[str, ...]
    layer: tuple[str, ...]
    stack_position: np.ndarray
    sublayer: np.ndarray
    tangent: np.ndarray
    normal: np.ndarray
    node_host: tuple[str, ...]
    node_a: np.ndarray
    node_n: np.ndarray
    row: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    build: Any = None
    element_run: tuple[str, ...] = ()
    element_t: np.ndarray = field(default_factory=lambda: np.zeros(0))
    e1: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))
    e3: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))
    node_run: tuple[str, ...] = ()
    node_t: np.ndarray = field(default_factory=lambda: np.zeros(0))
    node_stack: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    node_entry: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    node_fraction: np.ndarray = field(default_factory=lambda: np.zeros(0))
    node_scale: np.ndarray = field(default_factory=lambda: np.zeros(0))
    stacks: tuple[tuple[tuple[str, float], ...], ...] = ()
    outward: float = 1.0
    feet: tuple[tuple[int, str, float, int, int, float], ...] = ()
    node_ident: tuple[Any, ...] = ()
    wall_stacks: tuple[tuple[tuple[str, float], ...], ...] = ()
    element_stack: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    extents: tuple[Any, ...] = ()
    node_edge: tuple[tuple[int, int, int], ...] = ()
    outline: tuple[tuple[int, float], ...] = ()

    #: Frames of the array fields (plan CR14, decision 0050 rule 6). Node coordinates and
    #: the 2D ``tangent`` and ``normal`` are in the mesh's own plane (blade ``x, y`` on a
    #: ``"z"`` mesh, the jet's plane axes on a ``"normal"`` one); ``e1`` and ``e3`` are 3D,
    #: in ``xyz`` on every plane.
    FIELD_FRAMES: ClassVar[dict] = {
        "nodes": (None, "parametric", "m"), "elements": (None, "scalar", "index"), "tangent": (None, "parametric", "1"),
        "normal": (None, "parametric", "1"),
        "stack_position": (None, "scalar", "index"), "sublayer": (None, "scalar", "index"), "row": (None, "scalar", "index"),
        "node_a": (None, "scalar", "m"), "node_n": (None, "scalar", "m"), "element_t": (None, "scalar", "1"),
        "e1": ("xyz", "vector", "1"), "e3": ("xyz", "vector", "1"),
        "node_t": (None, "scalar", "1"), "node_stack": (None, "scalar", "index"), "node_entry": (None, "scalar", "index"),
        "node_fraction": (None, "scalar", "1"), "node_scale": (None, "scalar", "1"),
        "element_stack": (None, "scalar", "index"),
    }
    FIELD_ATLAS: ClassVar[dict] = {"E": "basis"}

    @property
    def basis(self) -> np.ndarray:
        """Each element's wall frame E, ``(E, 3, 3)``, rows ``e1``, ``e3 × e1``, ``e3`` in ``xyz``; NaN where unset."""
        e1, e3 = np.asarray(self.e1, float), np.asarray(self.e3, float)
        if len(e1) != self.n_elements:
            return np.full((self.n_elements, 3, 3), np.nan)
        return np.stack([e1, np.cross(e3, e1), e3], axis=1)

    def fibre_directions(self, angle: Any) -> np.ndarray:
        """``(E, 3)`` unit fibre directions in ``xyz`` at ply ``angle`` radians from ``e1`` about ``e3``.

        The angle is the ply book's (decision 0046): one value or one per element.
        """
        b = self.basis
        a = np.broadcast_to(np.asarray(angle, float), (self.n_elements,))
        return np.cos(a)[:, None] * b[:, 0] + np.sin(a)[:, None] * b[:, 1]

    def provenance_record(self) -> Any:
        """The :class:`~implicit_geometry_kernel.provenance.Provenance` of this mesh (decision 0047).

        :func:`section_solid_mesh` makes it while it builds the mesh, with the events of
        the build (a clamp the mesher applied) and the digest of the section's shell
        graph as its inputs digest. A mesh made another way gets one on first call.
        """
        if self.build is None:
            from implicit_geometry_kernel.provenance import collect_provenance

            object.__setattr__(self, "build", collect_provenance("section_solid_mesh"))
        return self.build.with_details(order=self.order, plane=self.plane, n_nodes=self.n_nodes,
                                       n_elements=self.n_elements)

    def provenance(self) -> dict:
        """:meth:`provenance_record` as a plain dict, its details merged in."""
        out = self.provenance_record().to_dict()
        out.update(out["details"])
        return out

    @property
    def n_nodes(self) -> int:
        """Number of nodes."""
        return int(len(self.nodes))

    @property
    def n_elements(self) -> int:
        """Number of elements."""
        return len(self.elements)

    # ----------------------------------------------------------------- rates
    def node_positions(self, blade_field: Any, z: float | None = None) -> np.ndarray:
        """``(N, 2)`` each wall node placed on ``blade_field`` at ``z`` by its record; NaN at a fill node.

        A loop node is ``O(t) - depth · N``: ``O`` the outer mould line point (the run's
        mid-line plus half its gauge along the outward normal ``N``), and ``depth`` the
        column scale times the thicknesses of the stack entries above the node plus its
        fraction of its own entry. A web node is the web's mid-line point plus its offset
        along the left normal, measured from the left face the same way. A node of
        :attr:`outline` is that place on the outline of the field's blade. On this mesh's
        own field and ``z`` it differs from :attr:`nodes` only by the field's fidelity to
        the cut. Defined for a ``"z"`` mesh.
        """
        if self.plane != "z":
            raise NotImplementedError("node records are read on the z plane (decision 0050 rule 1 is open)")
        if len(self.node_run) != self.n_nodes:
            raise ValueError("this mesh carries no node records")
        zz = float(self.z if z is None else z)
        thick = _key_thicknesses(blade_field, zz)
        out = self._place(blade_field, zz, thick, self.node_run, self._node_t_at(blade_field, zz), self.node_stack,
                          self.node_entry, self.node_fraction, self.node_scale)
        if self.outline:
            P = np.asarray(blade_field.geo.oml_polyline(zz), float)[:, :2]
            for k, s in self.outline:
                i = min(int(s), len(P) - 2)
                out[k] = P[i] + (s - i) * (P[i + 1] - P[i])
        return out

    def _node_t_at(self, blade_field: Any, z: float) -> np.ndarray:
        """:attr:`node_t`, with the nodes on an extent's edge moved as the edge moves from this mesh's ``z``."""
        if not self.node_edge:
            return self.node_t
        from implicit_geometry_kernel.blade import resolve_insets

        from implicit_geometry_kernel.mesh.solid.wall_extents import on_partitions, window_on

        out = np.array(self.node_t, float)
        for q, sign in ((float(self.z), -1.0), (float(z), 1.0)):
            resolved = resolve_insets(self.extents, blade_field.geo, (q,))
            on = on_partitions(resolved, blade_field.geo, q)
            for node, k, end in self.node_edge:
                for e, a, b in on(self.node_run[node]):
                    if e.name == self.extents[k].name:
                        out[node] += sign * window_on(e, q, a, b)[end]
        return out

    def _feet_positions(self, blade_field: Any, z: float) -> np.ndarray:
        """``(len(feet), 2)`` the point of each foot's web row line, at its web ``t``."""
        if not self.feet:
            return np.zeros((0, 2))
        thick = _key_thicknesses(blade_field, float(z))
        f = list(zip(*self.feet))
        return self._place(blade_field, float(z), thick, tuple(f[1]), np.asarray(f[2], float), np.asarray(f[3], int),
                           np.asarray(f[4], int), np.asarray(f[5], float), np.ones(len(self.feet)))

    def _foot_directions(self, blade_field: Any = None) -> tuple[np.ndarray, np.ndarray]:
        """Each foot's loop tangent and web left normal, unit: from the field, or from the elements."""
        n = len(self.feet)
        Tl, M = np.zeros((n, 2)), np.zeros((n, 2))
        if blade_field is not None:
            for q, (node, web, t, *_rest) in enumerate(self.feet):
                Tw = np.asarray(blade_field._tangents(web, float(t), self.z)[1], float)[:2]
                M[q] = np.array([-Tw[1], Tw[0]]) / float(np.linalg.norm(Tw))
                T = np.asarray(blade_field._tangents(self.node_run[node], float(self.node_t[node]), self.z)[1],
                               float)[:2]
                Tl[q] = T / float(np.linalg.norm(T))
            return Tl, M
        webs = {f[1] for f in self.feet}
        loop_t: dict[int, np.ndarray] = {}
        web_m: dict[tuple[int, str], np.ndarray] = {}
        for el, reg, kind, tan, nrm in zip(self.elements, self.region, self.region_kind, self.tangent, self.normal):
            for k in el:
                if reg in webs:
                    web_m.setdefault((int(k), reg), nrm)
                elif kind != "core":
                    loop_t.setdefault(int(k), tan)
        for q, (node, web, *_rest) in enumerate(self.feet):
            Tl[q] = loop_t.get(int(node), np.full(2, np.nan))
            M[q] = web_m.get((int(node), web), np.full(2, np.nan))
        return Tl, M

    def _slide(self, directions: tuple[np.ndarray, np.ndarray], wall: np.ndarray, feet: np.ndarray) -> np.ndarray:
        """``wall`` rates with each foot column slid along the loop to keep it on its web line."""
        out = np.array(wall, float)
        Tl, M = directions
        for q, (node, *_rest) in enumerate(self.feet):
            c = float(Tl[q] @ M[q])
            if np.isfinite(c) and abs(c) > _SOLVE:
                out[node] = wall[node] + float((feet[q] - wall[node]) @ M[q]) / c * Tl[q]
        return out

    def _place(self, blade_field: Any, zz: float, thick: dict, node_run: Sequence[str], node_t: np.ndarray,
               node_stack: np.ndarray, node_entry: np.ndarray, node_fraction: np.ndarray,
               node_scale: np.ndarray) -> np.ndarray:
        out = np.full((len(node_run), 2), np.nan)
        runs = np.asarray(node_run, dtype=object)
        if self.extents:
            from implicit_geometry_kernel.mesh.solid.wall_extents import extent_thickness

            own = extent_thickness(self.extents, blade_field.geo, zz)
        loop_names = set(thick.get("__loop__", ()))
        for name in sorted(set(node_run) - {""}):
            sel = np.flatnonzero(runs == name)
            t = node_t[sel]
            P = np.asarray(blade_field.point(name, t, zz), float)[:, :2]
            T = np.array([np.asarray(blade_field._tangents(name, float(ti), zz)[1], float)[:2] for ti in t])
            T /= np.linalg.norm(T, axis=1)[:, None]
            left = np.column_stack([-T[:, 1], T[:, 0]])
            keys = thick[name]
            depth = np.empty(len(sel))
            total = np.empty(len(sel))
            for i, k in enumerate(sel):
                stack = self.stacks[int(node_stack[k])]
                if self.extents:
                    th = [share * own(name, key, float(t[i]), keys.get(key, 0.0)) for key, share in stack]
                else:
                    th = [share * keys.get(key, 0.0) for key, share in stack]
                j = int(node_entry[k])
                depth[i] = float(sum(th[:j])) + float(node_fraction[k]) * th[j]
                total[i] = float(sum(th))
            if name in loop_names:
                N = self.outward * left
                g = float(blade_field.gauge(name, zz))
                out[sel] = P + (0.5 * g - node_scale[sel] * depth)[:, None] * N
            else:
                out[sel] = P + (depth - 0.5 * total)[:, None] * left
        return out

    def node_velocities(self, derivative: Any) -> np.ndarray:
        """``(N, 2)`` ``dX/dp`` of every node for a blade parameter (decision 0045, 0050 rule 10).

        ``derivative`` is the :class:`~implicit_geometry_kernel.blade.field.FieldDerivative`
        of the blade field (``BladeField.derivative(name)``). Each wall node is read from
        the field at its fixed record (run, ``t``, stack entry and fraction) on the
        derivative's two neighbouring fields, so the mesh topology is fixed and no mesh is
        rebuilt; a fill node takes the discrete harmonic extension of the wall's velocities.
        """
        h2 = 2.0 * float(derivative.step)
        wall = (self.node_positions(derivative.plus) - self.node_positions(derivative.minus)) / h2
        feet = (self._feet_positions(derivative.plus, self.z) - self._feet_positions(derivative.minus, self.z)) / h2
        return _extend(self, self._slide(self._foot_directions(derivative.base), wall, feet))

    def span_rates(self, blade_field: Any, step: float | None = None) -> tuple[np.ndarray, np.ndarray]:
        """``(dX/dz, d2X/dz2)``, each ``(N, 2)``: the nodes' first and second span rates (BG-105).

        Each wall node is read from the field at its fixed record at ``z - h``, ``z`` and
        ``z + h`` (``h`` defaults to ``Tolerances.gap``, the field's step for its own
        rates); fill nodes take the harmonic extension. The field is linear in its
        gauges between station cuts, so the second rate is that of its run curves.
        """
        h = float(step) if step is not None else float(blade_field.tolerances.gap) * max(1.0, abs(self.z))
        lo, mid, hi = (self.node_positions(blade_field, self.z + d) for d in (-h, 0.0, h))
        flo, fmid, fhi = (self._feet_positions(blade_field, self.z + d) for d in (-h, 0.0, h))
        dirs = self._foot_directions(blade_field)
        first = self._slide(dirs, (hi - lo) / (2.0 * h), (fhi - flo) / (2.0 * h))
        second = self._slide(dirs, (hi - 2.0 * mid + lo) / (h * h), (fhi - 2.0 * fmid + flo) / (h * h))
        return _extend(self, first), _extend(self, second)

    def thickness_velocities(self, key: str, sublayer: int | None = None) -> np.ndarray:
        """``(N, 2)`` ``dX/dt`` of every node for the thickness ``t`` of layer ``key`` (decision 0036).

        Exact for the node records: on the loop the outer mould line stays and the nodes
        below the layer move in along the outward normal (by their fraction inside it); on
        a web the web's faces move apart about its mid-line. The nodes of :attr:`outline`
        stay. Fill nodes take the harmonic extension. Needs the frames' 2D normals, so it is read from the ``normal`` field at each
        node's element.

        With ``sublayer`` (an index of ``split``'s sub-layers of ``key``, as the elements'
        :attr:`sublayer`), ``t`` is that sub-layer's own thickness, the others' staying: a
        consumer's ply through one wall key. Over a layer's sub-layers, the velocities
        weighted by their shares add up to the layer's.
        """
        if len(self.node_run) != self.n_nodes:
            raise ValueError("this mesh carries no node records")
        if sublayer is not None and int(sublayer) < 0:
            raise ValueError(f"sublayer must be a sub-layer index of {key!r}, got {sublayer!r}")
        normal = np.full((self.n_nodes, 2), np.nan)
        for el, n in zip(self.elements, self.normal):
            for k in el:
                if np.isnan(normal[int(k)]).any():
                    normal[int(k)] = n

        def weights(stack_i: int, on_loop: bool) -> list[float]:
            """Each entry's ``d thickness / dt``: its share of the layer, or 1 for the one sub-layer."""
            stack = self.stacks[stack_i]
            if sublayer is None:
                return [share if kk == key else 0.0 for kk, share in stack]
            of_key = [i for i, (kk, _) in enumerate(stack) if kk == key]
            if of_key and int(sublayer) >= len(of_key):
                raise ValueError(f"layer {key!r} has {len(of_key)} sub-layer(s) here, not {int(sublayer) + 1}")
            # entries run outermost first on the loop and along the normal on a web;
            # sub-layers count innermost first on the loop and along the normal on a web
            target = (of_key[len(of_key) - 1 - int(sublayer)] if on_loop else of_key[int(sublayer)]) if of_key else -1
            return [1.0 if i == target else 0.0 for i in range(len(stack))]

        def rate(stack_i: int, j: int, f: float, on_loop: bool) -> float:
            w = weights(stack_i, on_loop)
            return float(sum(w[:j]) + w[j] * f)

        def total(stack_i: int, on_loop: bool) -> float:
            return float(sum(weights(stack_i, on_loop)))

        out = np.full((self.n_nodes, 2), np.nan)
        for k in range(self.n_nodes):
            if not self.node_run[k]:
                continue
            on_loop = self.node_host[k] == "loop"
            sid = int(self.node_stack[k])
            r = rate(sid, int(self.node_entry[k]), float(self.node_fraction[k]), on_loop)
            if on_loop:
                out[k] = -self.node_scale[k] * r * normal[k]
            else:
                out[k] = (r - 0.5 * total(sid, False)) * normal[k]
        for k, _s in self.outline:
            out[k] = 0.0
        dirs = self._foot_directions()
        feet = np.array([(rate(sid, j, f, False) - 0.5 * total(sid, False)) * dirs[1][q]
                         for q, (_n, _w, _t, sid, j, f) in enumerate(self.feet)]).reshape(-1, 2)
        return _extend(self, self._slide(dirs, out, feet))

    def element_areas(self) -> np.ndarray:
        """``(E,)`` each element's area in m², by Gauss quadrature on its isoparametric map."""
        return np.array([_area(self.nodes[np.asarray(el)], k) for el, k in zip(self.elements, self.kinds)])

    def min_jacobians(self) -> np.ndarray:
        """``(E,)`` each element's smallest Jacobian determinant over its corners and Gauss points."""
        return np.array([_min_jacobian(self.nodes[np.asarray(el)], k) for el, k in zip(self.elements, self.kinds)])

    def region_areas(self) -> dict[str, float]:
        """Area of each region's elements, m²."""
        out: dict[str, float] = {}
        for r, a in zip(self.region, self.element_areas()):
            out[r] = out.get(r, 0.0) + float(a)
        return out

    def properties(self) -> tuple[float, tuple[float, float], float, float, float]:
        """Area, centroid ``(cx, cy)`` and centroidal ``Ixx, Iyy, Ixy`` of the mesh, by quadrature."""
        raw = np.zeros(6)
        for el, k in zip(self.elements, self.kinds):
            raw += _raw_moments(self.nodes[np.asarray(el)], k)
        a = float(raw[0])
        cx, cy = raw[1] / a, raw[2] / a
        return (a, (float(cx), float(cy)), float(raw[4] - a * cy * cy), float(raw[3] - a * cx * cx),
                float(raw[5] - a * cx * cy))


# ----------------------------------------------------------------------------- shape functions
def _shape(kind: str, xi: float, eta: float) -> tuple[np.ndarray, np.ndarray]:
    """Shape functions and their ``(xi, eta)`` derivatives (geometry map only)."""
    if kind == "Q4":
        s = np.array([(-1, -1), (1, -1), (1, 1), (-1, 1)], float)
        N = 0.25 * (1 + s[:, 0] * xi) * (1 + s[:, 1] * eta)
        dN = np.column_stack([0.25 * s[:, 0] * (1 + s[:, 1] * eta), 0.25 * s[:, 1] * (1 + s[:, 0] * xi)])
        return N, dN
    if kind == "Q8":
        s = np.array([(-1, -1), (1, -1), (1, 1), (-1, 1)], float)
        N = np.zeros(8)
        dN = np.zeros((8, 2))
        for i, (a, b) in enumerate(s):
            N[i] = 0.25 * (1 + a * xi) * (1 + b * eta) * (a * xi + b * eta - 1)
            dN[i, 0] = 0.25 * a * (1 + b * eta) * (2 * a * xi + b * eta)
            dN[i, 1] = 0.25 * b * (1 + a * xi) * (a * xi + 2 * b * eta)
        for i, (a, b) in enumerate([(0, -1), (1, 0), (0, 1), (-1, 0)]):
            if a == 0:
                N[4 + i] = 0.5 * (1 - xi * xi) * (1 + b * eta)
                dN[4 + i] = (-xi * (1 + b * eta), 0.5 * b * (1 - xi * xi))
            else:
                N[4 + i] = 0.5 * (1 + a * xi) * (1 - eta * eta)
                dN[4 + i] = (0.5 * a * (1 - eta * eta), -eta * (1 + a * xi))
        return N, dN
    L = np.array([1.0 - xi - eta, xi, eta])
    dL = np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]])
    if kind == "T3":
        return L, dL
    N = np.concatenate([L * (2 * L - 1), [4 * L[0] * L[1], 4 * L[1] * L[2], 4 * L[2] * L[0]]])
    dN = np.vstack([(4 * L[:, None] - 1) * dL,
                    4 * (L[0] * dL[1] + L[1] * dL[0]), 4 * (L[1] * dL[2] + L[2] * dL[1]),
                    4 * (L[2] * dL[0] + L[0] * dL[2])])
    return N, dN


def _gauss(kind: str) -> list[tuple[float, float, float]]:
    if kind in ("Q4", "Q8"):
        g = np.sqrt(3.0 / 5.0)
        p, w = [-g, 0.0, g], [5 / 9, 8 / 9, 5 / 9]
        return [(p[i], p[j], w[i] * w[j]) for i in range(3) for j in range(3)]
    # 6-point rule, exact to degree 4
    a, b = 0.445948490915965, 0.091576213509771
    wa, wb = 0.223381589678011 / 2, 0.109951743655322 / 2
    return [(a, a, wa), (1 - 2 * a, a, wa), (a, 1 - 2 * a, wa), (b, b, wb), (1 - 2 * b, b, wb), (b, 1 - 2 * b, wb)]


def _raw_moments(X: np.ndarray, kind: str) -> np.ndarray:
    """``[A, Sx, Sy, Ixx0, Iyy0, Ixy0]`` about the origin: ``∫1, ∫x, ∫y, ∫x², ∫y², ∫xy``."""
    out = np.zeros(6)
    for xi, eta, w in _gauss(kind):
        N, dN = _shape(kind, xi, eta)
        J = dN.T @ X
        dA = w * float(np.linalg.det(J))
        x, y = N @ X
        out += dA * np.array([1.0, x, y, x * x, y * y, x * y])
    return out


def _area(X: np.ndarray, kind: str) -> float:
    return float(_raw_moments(X, kind)[0])


def _min_jacobian(X: np.ndarray, kind: str) -> float:
    pts = [(xi, eta) for xi, eta, _ in _gauss(kind)]
    pts += [(-1, -1), (1, -1), (1, 1), (-1, 1)] if kind[0] == "Q" else [(0, 0), (1, 0), (0, 1)]
    return float(min(np.linalg.det(_shape(kind, xi, eta)[1].T @ X) for xi, eta in pts))


# ----------------------------------------------------------------------------- the loop
def _spline(t: np.ndarray, y: np.ndarray, m: np.ndarray, tq: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Value and ``t`` derivative of the cubics through ``(t, y)`` with second derivatives ``m[edge, end]``."""
    n = len(t)
    k = np.clip(np.searchsorted(t, tq, side="right") - 1, 0, n - 2)
    h = (t[k + 1] - t[k])[:, None]
    a = ((t[k + 1] - tq)[:, None]) / h
    b = ((tq - t[k])[:, None]) / h
    v = a * y[k] + b * y[k + 1] + ((a**3 - a) * m[k, 0] + (b**3 - b) * m[k, 1]) * h * h / 6.0
    d1 = (y[k + 1] - y[k]) / h + (-(3 * a * a - 1) * m[k, 0] + (3 * b * b - 1) * m[k, 1]) * h / 6.0
    return v, d1


def _edge_curvatures(t: np.ndarray, y: np.ndarray, bow: float | np.ndarray, corners: Sequence[int] = ()) -> tuple[np.ndarray, list[int]]:
    """Second derivatives ``(edge, end, 2)`` of the cubic spline through ``(t, y)``, and the points it breaks at.

    A spline through points that crowd round a corner beside a long straight edge
    overshoots the edge. An edge the curve would leave by more than ``bow`` is kept
    straight, and the points on either side of it get splines of their own, until no
    curved edge bows more than that (``bow`` may be given for each edge). ``corners`` are points
    inside the run where the curve breaks whatever it would do.
    """
    n = len(t)
    m = np.zeros((n - 1, 2, y.shape[1]))
    bow = np.broadcast_to(np.asarray(bow, float), (n - 1,))
    straight = np.zeros(n - 1, bool)
    at = [0, *corners, n - 1]
    todo = list(zip(at, at[1:]))
    while todo:
        i, j = todo.pop()
        if j - i < 2:
            continue
        mm = _spline_second(t[i:j + 1], y[i:j + 1])
        h = np.diff(t[i:j + 1])
        off = np.linalg.norm(mm[:-1] + mm[1:], axis=1) * h * h / 16.0
        k = int(np.argmax(off / bow[i:j]))
        if off[k] <= bow[i + k]:
            m[i:j, 0], m[i:j, 1] = mm[:-1], mm[1:]
            continue
        straight[i + k] = True
        todo += [(i, i + k), (i + k + 1, j)]
    curved = np.any(m != 0.0, axis=(1, 2))
    ends = [k for k in range(1, n - 1) if straight[k - 1] or straight[k] or k in corners]
    return np.where(curved[:, None, None], m, 0.0), ends


def _without_stubs(t: np.ndarray, y: np.ndarray, short: float) -> np.ndarray:
    """The points ``y``, the one next to an end moved onto the edge after it where the first edge is a stub.

    A cut can put a run's end within ``short`` of a point of the outline. The edge between
    them has a direction of its own that no length of the wall follows, and it would turn
    the column at the run's end with it.
    """
    y = np.array(y, float)
    for end, near, far in ((0, 1, 2), (-1, -2, -3)):
        if len(t) < 4:
            break
        a, b = y[near] - y[end], y[far] - y[near]
        la, lb = float(np.linalg.norm(a)), float(np.linalg.norm(b))
        if 0.0 < la <= short and la < lb and float(a @ b) <= np.cos(_CORNER_TURN) * la * lb:
            y[near] = y[end] + (t[near] - t[end]) / (t[far] - t[end]) * (y[far] - y[end])
    return y


class _Loop:
    """The skin loop's mid-line as one curve in ``a`` (decision 0037), with gauges and stacks."""

    def __init__(self, graph: Any) -> None:
        # ``a`` is the shell graph's own arc coordinate (decision 0037, rule 4 of 0050): the
        # loop runs in the order of ``ShellGraph.arc_intervals``, each in its point order.
        by_name = {r.name: r for r in graph.loop if len(r.points) >= 2}
        if not by_name:
            raise ValueError("the section has no skin loop")
        intervals = graph.arc_intervals()
        names = sorted(by_name, key=lambda n: intervals[n][0])
        runs = [by_name[n] for n in names]
        self.runs = runs
        self.pts = [np.asarray(r.points, float)[:, :2] for r in runs]
        for (p, q), n in zip(zip(self.pts, self.pts[1:] + self.pts[:1]), names):
            gap = float(np.linalg.norm(p[-1] - q[0]))
            if gap > _TOL.gap:
                raise ValueError(f"the loop's arc coordinate has a gap of {gap:.3g} m after run {n!r} (decision 0037)")
        lengths = np.array([float(np.linalg.norm(np.diff(p, axis=0), axis=1).sum()) for p in self.pts])
        self.a0 = np.concatenate([[0.0], np.cumsum(lengths)[:-1]])
        self.a1 = np.cumsum(lengths)
        self.length = float(self.a1[-1])
        self.tt = [run_t(p) for p in self.pts]
        self.gauge = np.array([float(r.thickness) for r in runs])
        # a line of no gauge has no wall to put out of place
        bows = [_BOW * g if g > 0.0 else np.inf for g in self.gauge]
        self._curve = [_without_stubs(t, p, bow) if np.isfinite(bow) else p for t, p, bow in zip(self.tt, self.pts, bows)]
        # a skin that ends with a blunt base's mid-line, or half of it, ends with a short edge that
        # the curve would round off with the corner before it (BG-251)
        bonds = [np.asarray(b.points, float)[:, :2] for b in graph.branches if b.kind == "trailing_edge_bond"]
        bases = [base_corners(self._curve, k, bonds, bow, _CORNER_TURN, _TOL.gap) for k, bow in enumerate(bows)]
        #: the loop runs along the trailing edge's base: a closure, a pinched skin's end, or the two halves a bond parts it in
        self.on_base = any(bases) or any(r.kind == "trailing_edge_closure" for r in runs)
        self.tol = _SUM_ROUNDOFF * max(1.0, self.length)
        self._corners: tuple[Any, Any, list[float]] | None = None
        self._fit(bows, bases)
        samples = np.vstack([self.at(np.linspace(a, b, 64, endpoint=False))[0] for a, b in zip(self.a0, self.a1)])
        x, y = samples[:, 0], samples[:, 1]
        self.ccw = 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)) > 0.0
        #: the run ends in a bend tighter than the wall is thick (BG-249)
        self.bends: list[TightBend] = []
        #: the columns that meet on one inner corner where the layers given are deeper than a bend (BG-249)
        self.fans: list[Fan] = []
        self.bends = tight_bends(self, _CORNER_TURN)
        if self.bends:
            # beside a tight bend a run is a crowd of points and a long edge, and the curve's bow over
            # the edge puts the wall off by two thirds of it: at most the share of an area allowed
            self._fit([self._bow_by_bends(k, bow) for k, bow in enumerate(bows)], bases)
            self.bends = []
            self.bends = tight_bends(self, _CORNER_TURN)
        self._dense_a = np.linspace(0.0, self.length, 4096, endpoint=False)
        self._dense = self.at(self._dense_a)[0]
        self.tol = _COINCIDENT * max(1.0, float(np.abs(samples).max()))

    def run_index(self, a: float, side: int = 0) -> int:
        """The run holding ``a``; at a run end, ``side`` -1 takes the run before it, +1 the one after."""
        a = float(a) % self.length
        k = int(np.clip(np.searchsorted(self.a0, a, side="right") - 1, 0, len(self.runs) - 1))
        if side < 0 and abs(a - self.a0[k]) <= self.tol:
            k = (k - 1) % len(self.runs)
        elif side > 0 and abs(a - self.a1[k]) <= self.tol and abs(a) > self.tol:
            k = (k + 1) % len(self.runs)
        return k

    def at(self, a: Any, side: int = 0) -> tuple[np.ndarray, np.ndarray]:
        """Mid-line points and unit tangents (along increasing ``a``) at ``a``."""
        aa = np.atleast_1d(np.asarray(a, float))
        P = np.empty((aa.size, 2))
        T = np.empty((aa.size, 2))
        am = aa % self.length
        ks = np.clip(np.searchsorted(self.a0, am, side="right") - 1, 0, len(self.runs) - 1)
        if side:
            ks = np.array([self.run_index(ai, side) for ai in aa], int)
        for k in np.unique(ks):
            sel = ks == k
            ai = am[sel]
            ai = np.where((ai < self.a0[k] - self.tol) & (k == len(self.runs) - 1), ai + self.length, ai)
            # and the other way round the loop's start: a position a round-off short of the loop's
            # length, read on the first run (the side after a run end), is that run's start (BG-248)
            ai = np.where((ai > self.a1[k] + self.tol) & (k == 0), ai - self.length, ai)
            if side:
                ai = ai + side * 2.0 * self.tol * np.array([self._at_break(x) for x in ai], float)
            t = np.clip((ai - self.a0[k]) / (self.a1[k] - self.a0[k]), 0.0, 1.0)
            v, d1 = _spline(self.tt[k], self._curve[k], self._m[k], t)
            P[sel] = v
            T[sel] = d1 / np.maximum(np.linalg.norm(d1, axis=1), _TINY)[:, None]
        return P, T

    def outward(self, T: np.ndarray) -> np.ndarray:
        """Outward unit normals of tangents ``T``."""
        T = np.atleast_2d(T)
        right = np.column_stack([T[:, 1], -T[:, 0]])
        return right if self.ccw else -right

    def _at_break(self, a: float) -> bool:
        return bool(self.breaks.size) and bool(np.min(np.abs(self.breaks - float(a) % self.length)) <= self.tol)

    def turn(self, a: float) -> float:
        """The angle the mid-line turns by at ``a``."""
        T0, T1 = self.at(a, -1)[1][0], self.at(a, +1)[1][0]
        return float(np.arccos(np.clip(T0 @ T1, -1.0, 1.0)))

    def corners(self) -> list[float]:
        """The run ends, and the points inside a run where the mid-line turns sharply, outside the tight bends."""
        # kept until the breaks or the bends are set again (#708)
        if self._corners is None or self._corners[0] is not self.breaks or self._corners[1] is not self.bends:
            self._corners = (self.breaks, self.bends, [float(a) for a in self.a0] + [
                float(a) for a in self.breaks if self.turn(a) >= _CORNER_TURN and not self.in_bend(float(a))])
        return list(self._corners[2])

    def in_bend(self, a: float) -> bool:
        """Whether ``a`` is in a bend tighter than the wall is thick, where its normal does not reach the inner face."""
        L = self.length
        return any(-b.back < (a - b.a + 0.5 * L) % L - 0.5 * L < b.ahead for b in self.bends)

    def _bow_by_bends(self, k: int, bow: float) -> float | np.ndarray:
        """The bow allowed to each edge of run ``k``: less within a wall of a tight bend at one of its ends."""
        ends = self.a0[[k, (k + 1) % len(self.runs)]]
        s = (self.a1[k] - self.a0[k]) * self.tt[k]
        g = float(self.gauge[k])
        near = [reach for end, reach in zip(ends, (s[:-1], s[-1] - s[1:])) if any(b.a == end for b in self.bends)]
        return np.where(np.min(near, axis=0) < g, 1.5 * _REGION_AREA * g, bow) if near else bow

    def _fit(self, bows: Sequence[float | np.ndarray], bases: Sequence[Sequence[int]]) -> None:
        """The runs' curves, none of which leaves an edge of its outline by more than its ``bows``."""
        fits = [_edge_curvatures(t, p, bow, base) for t, p, bow, base in zip(self.tt, self._curve, bows, bases)]
        self._m = [m for m, _ in fits]
        #: arc coordinates inside a run where its curve breaks (the ends of an edge kept straight)
        self.breaks = np.array([a + t[q] * (b - a) for a, b, t, (_, ends) in zip(self.a0, self.a1, self.tt, fits)
                                for q in ends], float)

    def bend_at(self, a: float) -> TightBend | None:
        """The tight bend whose run end ``a`` is, if any."""
        return next((b for b in self.bends if abs((b.a - float(a) + 0.5 * self.length) % self.length - 0.5 * self.length)
                     <= self.tol), None)

    def is_corner(self, a: float) -> bool:
        """True where ``a`` is a run end or a break of a run's curve."""
        a = float(a) % self.length
        if self._at_break(a):
            return True
        d = np.abs(np.concatenate([self.a0, [self.length]]) - a)
        return bool(d.min() <= self.tol)

    def column(self, a: float, side: int = 0) -> tuple[np.ndarray, np.ndarray, float]:
        """``(mid point, outward ray, c)`` of the column at ``a``: on a run end the mitre of the two normals.

        A point at offset ``n`` from the mid-line along the normal of either run is at
        ``mid + n / c * ray`` on the column. ``side`` -1 or +1 takes the normal of the run
        before or after a run end instead of the mitre.
        """
        fan = next((f for f in self.fans if f.holds(float(a), self.length, self.tol)), None)
        if fan is not None:
            return fan.column(*self._own_column(a), self.gauge_at(a))
        return self._own_column(a, side)

    def _own_column(self, a: float, side: int = 0) -> tuple[np.ndarray, np.ndarray, float]:
        """The column at ``a`` from the mid-line alone (:meth:`column`)."""
        if side and self.is_corner(a):
            P, T = self.at(a, side)
            return P[0], self.outward(T)[0], 1.0
        bend = self.bend_at(a)
        if bend is not None and bend.column is not None:
            return bend.column
        if self.is_corner(a):
            P, T0 = self.at(a, -1)
            _, T1 = self.at(a, +1)
            n0, n1 = self.outward(T0)[0], self.outward(T1)[0]
            b = n0 + n1
            if np.linalg.norm(b) <= _SUM_ROUNDOFF:
                b = T0[0] - T1[0]
            b = b / np.linalg.norm(b)
            return P[0], b, max(float(b @ n0), _SOLVE)
        P, T = self.at(a)
        return P[0], self.outward(T)[0], 1.0

    def gauge_at(self, a: float, side: int = 0) -> float:
        """The gauge ``g`` at ``a`` (the mean of the two runs at a run end, or ``side``'s run)."""
        if side and self.is_corner(a):
            return float(self.gauge[self.run_index(a, side)])
        if self.is_corner(a):
            return 0.5 * float(self.gauge[self.run_index(a, -1)] + self.gauge[self.run_index(a, +1)])
        return float(self.gauge[self.run_index(a)])

    def locate(self, p: np.ndarray, window: tuple[float, float] | None = None) -> tuple[float, float]:
        """``(a, n)`` of point ``p``: the foot of its normal on the mid-line and its offset."""
        a, n = self.locate_many(np.atleast_2d(np.asarray(p, float)[:2]), window)
        return float(a[0]), float(n[0])

    def locate_many(self, p: np.ndarray, window: tuple[float, float] | None = None) -> tuple[np.ndarray, np.ndarray]:
        """``(a, n)`` of each point of ``p`` (``(m, 2)``), within the arc window if one is given."""
        p = np.asarray(p, float)[:, :2]
        d = np.linalg.norm(self._dense[None, :, :] - p[:, None, :], axis=2)
        if window is not None:
            lo, hi = window
            span = (self._dense_a - lo) % self.length
            d = np.where((span <= (hi - lo) % self.length + _SUM_ROUNDOFF)[None, :], d, np.inf)
        a = self._dense_a[np.argmin(d, axis=1)]
        step = self.length / len(self._dense_a)
        lo_a, hi_a = a - step, a + step
        for _ in range(48):
            m = 0.5 * (lo_a + hi_a)
            P, T = self.at(m % self.length)
            ahead = np.einsum("ij,ij->i", p - P, T) > 0.0
            lo_a = np.where(ahead, m, lo_a)
            hi_a = np.where(ahead, hi_a, m)
        a = (0.5 * (lo_a + hi_a)) % self.length
        P, T = self.at(a)
        return a, np.einsum("ij,ij->i", p - P, self.outward(T))


# ----------------------------------------------------------------------------- geometry helpers
def _parts(geom: Any) -> list[Any]:
    if geom is None or getattr(geom, "is_empty", True):
        return []
    return [g for g in (getattr(geom, "geoms", None) or (geom,)) if not g.is_empty]


def _rings(geom: Any) -> list[np.ndarray]:
    out = []
    for p in _parts(geom):
        out.append(np.asarray(p.exterior.coords, float)[:, :2])
        out.extend(np.asarray(h.coords, float)[:, :2] for h in p.interiors)
    return out


def _segments(rings: Sequence[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    A = np.vstack([r[:-1] for r in rings if len(r) > 1])
    B = np.vstack([r[1:] for r in rings if len(r) > 1])
    return A, B


def _side(o: np.ndarray, q: np.ndarray, P: np.ndarray) -> np.ndarray:
    """Exact signs of the turn ``o -> q -> P[i]`` (``geos.orientations``, decision 0048)."""
    return orientations(o[None, :2], q[None, :2], P[:, :2]).astype(float)


def _boundary_rings(edges: Sequence[tuple[int, int]], X: np.ndarray) -> list[list[int]]:
    """The closed rings of the directed ``edges`` between nodes ``X``, each round one void on its right.

    Where two voids touch at a node, several edges leave it. The one that bounds the same
    void is the first met on turning counter-clockwise from the edge just walked, so each
    void keeps a ring of its own.
    """
    left: dict[int, list[int]] = {}
    for a, b in edges:
        left.setdefault(a, []).append(b)

    def turn(a: int, b: int, c: int) -> float:
        back, d = X[a] - X[b], X[c] - X[b]
        angle = np.arctan2(back[0] * d[1] - back[1] * d[0], float(back @ d)) % (2.0 * np.pi)
        return float(angle) or 2.0 * np.pi

    rings = []
    for first in edges:
        if first[1] not in left[first[0]]:
            continue                       # already walked
        ring = [first[0]]
        a, b = first
        while True:
            # the first edge stays among the choices, and coming back to it closes the ring
            ahead = left.get(b, [])
            if not ahead:
                break                      # the edges do not close here
            c = ahead[int(np.argmin([turn(a, b, c) for c in ahead]))]
            if (b, c) == first:
                rings.append(ring)
                break
            ahead.remove(c)
            ring.append(b)
            a, b = b, c
        left[first[0]].remove(first[1])
    return rings


def _circular_runs(flags: np.ndarray) -> list[list[int]]:
    """The runs of ``True`` of a ring of flags, in order, each as its indices."""
    n = len(flags)
    if flags.all():
        return [list(range(n))]
    first = int(np.flatnonzero(~flags)[0])
    runs: list[list[int]] = []
    for q in range(first, first + n):
        if flags[q % n]:
            if not flags[(q - 1) % n]:
                runs.append([])
            runs[-1].append(q % n)
    return runs


def _ray_hits(o: np.ndarray, d: np.ndarray, A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Sorted distances along ``o + s d`` (``s > 0``) where the ray crosses segments ``A-B``.

    Whether the ray's line separates a segment's ends is decided exactly; the distance
    is a construction (first order in the round-off of the segment's end points).
    """
    q = o + d
    sa, sb = _side(o, q, A), _side(o, q, B)
    E = B - A
    den = d[0] * (-E[:, 1]) - d[1] * (-E[:, 0])
    ok = (sa * sb <= 0) & (den != 0.0)
    r = A - o
    s = np.where(ok, (r[:, 0] * (-E[:, 1]) - r[:, 1] * (-E[:, 0])) / np.where(ok, den, 1.0), -1.0)
    return np.sort(s[ok & (s > 0.0)])


def _medial_depth(o: np.ndarray, d: np.ndarray, A: np.ndarray, B: np.ndarray, gap: float,
                  enough: float = np.inf, own: np.ndarray | None = None) -> float:
    """Distance along ``d`` from ``o`` (on the outer ring) to the medial axis of the ring (A, B).

    The point where the distance to the far side (edges facing the ray) equals the
    distance travelled; found by bisection on ``[0, gap]``. A caller that only asks whether
    the depth reaches ``enough`` gets ``enough`` back when it does, from one evaluation:
    the discs that touch the ring at ``o`` are nested, so where the disc of radius
    ``enough`` meets no far edge no smaller one does. ``own`` marks the edges that can be the
    start's own side; without it any edge near the start is taken for one.
    """
    E = B - A
    L2 = np.maximum(np.einsum("ij,ij->i", E, E), _TINY)

    def f(t: float) -> float:
        X = o + t * d
        u = np.clip(np.einsum("ij,ij->i", X - A, E) / L2, 0.0, 1.0)
        dist = np.linalg.norm(A + u[:, None] * E - X, axis=1)
        # the edges through the start point are at distance t along the ray: skip
        # those within reach of the start
        near = np.linalg.norm(A + u[:, None] * E - o, axis=1) <= 0.999 * t
        if own is not None:
            near &= own
        return float(np.min(np.where(near, np.inf, dist), initial=np.inf)) - t

    if enough < gap and f(enough) > 0.0:
        return enough
    lo, hi = 0.0, float(gap)
    for _ in range(60):
        m = 0.5 * (lo + hi)
        if f(m) > 0.0:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


def _straight(ring: np.ndarray) -> np.ndarray:
    """A closed ring without the vertices that lie on the straight line through their
    neighbours (an overlay can leave one on a cap's end face, splitting the face in two).

    A vertex goes when its offset from the chord of its neighbours is within the
    coincidence tolerance of that chord's length, and it lies between them.
    """
    pts = list(np.asarray(ring, float)[:-1] if np.allclose(ring[0], ring[-1]) else np.asarray(ring, float))
    changed = True
    while changed and len(pts) > 3:
        changed = False
        for k in range(len(pts)):
            p, q, r = pts[k - 1], pts[k], pts[(k + 1) % len(pts)]
            c = r - p
            L = float(np.linalg.norm(c))
            off = abs(float(c[0] * (q - p)[1] - c[1] * (q - p)[0])) / max(L, _TINY)
            t = float((q - p) @ c) / max(L * L, _TINY)
            if off <= _COINCIDENT * max(L, 1.0) and 0.0 < t < 1.0:
                del pts[k]
                changed = True
                break
    out = np.asarray(pts)
    return np.vstack([out, out[:1]])


def _in_geom(geom: Any, p: np.ndarray) -> bool:
    for part in _parts(geom):
        if point_in_ring(np.asarray(part.exterior.coords, float)[:, :2], p) and not any(
                point_in_ring(np.asarray(h.coords, float)[:, :2], p) for h in part.interiors):
            return True
    return False


# ----------------------------------------------------------------------------- the stack
def _overlap(a_lo: float, a_hi: float, lo: float, hi: float, L: float) -> float:
    """Length of ``[a_lo, a_hi]`` (no wrap) inside the arc range ``lo`` to ``hi`` round a loop of length ``L``."""
    span = (hi - lo) % L
    start = (a_lo - lo) % L
    width = a_hi - a_lo
    return max(0.0, min(start + width, span) - start) if start <= span else max(0.0, start + width - L)


@dataclass
class _Layer:
    key: str
    thickness: float
    position: int          # index in the partition stack, innermost first
    sublayer: int
    partial: tuple[float, float] | None = None   # a-range where present (a cap between its faces)


@dataclass
class _Face:
    """A partial layer's end face: a column that runs along the face below ``depth``."""

    a: float
    depth: float           # depth of the face's outer corner from the OML
    outer: np.ndarray      # outer corner (on the face above it)
    inner: np.ndarray      # inner corner
    a_inner: float = 0.0   # the inner corner's arc coordinate: a slanted face spans [a, a_inner]
    cut: bool = False      # a column between two parts of one layer that touch: no end of the material


def _split_layers(keys: Sequence[str], thicknesses: Sequence[float], split: Mapping[str, Sequence[float]] | None
                  ) -> list[_Layer]:
    """A run's stack, innermost first, each layer split into ``split[key]`` sub-layers."""
    out: list[_Layer] = []
    for pos, (k, t) in enumerate(zip(keys, thicknesses)):
        parts = list((split or {}).get(k, ()) or [1.0])
        total = float(sum(parts))
        if total <= 0.0 or any(p < 0.0 for p in parts):
            raise ValueError(f"split[{k!r}] must be non-negative thicknesses with a positive sum")
        for j, p in enumerate(parts):
            out.append(_Layer(k, float(t) * float(p) / total, pos, j))
    return out


def _row_lines(lists: Sequence[np.ndarray]) -> np.ndarray:
    """The row lines of a column that two stacks share: each depth as often as the stack
    that repeats it most (a repeat is a sub-layer of no thickness), in order."""
    count: dict[float, int] = {}
    for d in lists:
        values, n = np.unique(d, return_counts=True)
        for v, c in zip(values, n):
            count[float(v)] = max(count.get(float(v), 0), int(c))
    return np.asarray([v for v in sorted(count) for _ in range(count[v])], float)


# ----------------------------------------------------------------------------- the mesher
def _check_elements(mesh: SectionSolidMesh) -> None:
    """Refuse a mesh with an element inside out at a Gauss point (BG-220) or folded at a corner (BG-249)."""
    worst: tuple[float, int] | None = None
    count = 0
    for q, (el, kind) in enumerate(zip(mesh.elements, mesh.kinds)):
        jac = _min_jacobian(mesh.nodes[np.asarray(el)], kind)
        if jac <= 0.0:
            count += 1
            if worst is None or jac < worst[0]:
                worst = (jac, q)
    if worst is not None:
        c = mesh.nodes[np.asarray(mesh.elements[worst[1]])].mean(axis=0)
        raise ValueError(f"{count} elements of the section solid mesh are inside out at a corner or a Gauss point; the worst is a "
                         f"{mesh.kinds[worst[1]]} of region {mesh.region[worst[1]]!r} at ({c[0]:.6g}, {c[1]:.6g}), Jacobian {worst[0]:.3e}. "
                         "Beside a bend tighter than the wall is thick, use elements no finer than the wall (BG-249)")


def section_solid_mesh(
    source: Any,
    *,
    element_size: float | None = None,
    rows_per_layer: int = 1,
    order: int = 2,
    split: Mapping[str, Sequence[float]] | None = None,
    regions: str = "all",
    field: Any = None,
    columns: Sequence[float] | None = None,
    web_columns: Mapping[str, Sequence[float]] | None = None,
    extents: Sequence[Any] | None = None,
) -> SectionSolidMesh:
    """The conforming solid mesh of a section's material (decision 0049; provisional, U5).

    Parameters
    ----------
    source:
        A :class:`~implicit_geometry_kernel.blade.SectionCut` (``BladeGeometry.section_at``)
        or a :class:`~implicit_geometry_kernel.blade.SectionJet` (``blade.probe``); a
        normal-plane jet is meshed on its own runs, the points where the plane meets the
        field's runs, with the layers stacked along the in-plane normals (decision 0050
        rule 1). The cores and the trailing-edge bond, which the field carries no run
        for, are placed as ``SectionJet.regions()`` places them: along the axis tangent
        onto the plane.
    element_size:
        Element length along the walls, metres (default 1 % of the chord).
    rows_per_layer:
        Element rows through each layer (each sub-layer when ``split``).
    order:
        1 for ``Q4``/``T3``, 2 for ``Q8``/``T6`` with mid-side nodes on the true curves.
    split:
        Optional ``{layer key: thicknesses}``: split that layer into sub-layers in these
        proportions, innermost first (a consumer's plies through one wall key). Sub-layer
        boundaries are mesh lines; elements keep the layer key and carry the sub-layer index.
    regions:
        ``"all"`` meshes every region; ``"walls"`` leaves the fill regions (cores) out,
        so cells stay hollow.
    field:
        The :class:`~implicit_geometry_kernel.blade.BladeField` (or the blade) the cut
        belongs to, for the elements' 3D frames ``e1``, ``e3``. A jet brings its own
        field; without one the frames are NaN.
    columns:
        Optional loop positions ``a`` (``ShellGraph.arc_intervals``, metres) to put the
        loop's columns on, such as a shell mesh's ring nodes at this station (decision
        0049, the layered solid). The mesher adds the columns it needs of its own (run
        ends, cap end faces, web faces) and fills no further columns; a position inside
        a web's foot, between its two faces, is left out (the web's band ends there).
    web_columns:
        Optional ``{web name: distances along the web from its first point}`` (metres),
        such as a shell mesh's web nodes: the web band's element columns, with those
        the mesher needs of its own (cap end faces on the web's faces); positions
        outside the band (inside the skin wall) are left out.
    extents:
        Optional :class:`~implicit_geometry_kernel.structure.LayerExtent` layers, as
        ``SectionJet.layer_assignment`` takes them, for walls whose layers end part-way
        (R14 Section 3.7). Where an extent reaches a wall, the wall's stack there is the
        extents' alone, as the reports of decision 0036 build it: a skin's or cap's ends on
        the outer mould line, a web's is centred. Every edge of an extent is a mesh line,
        whatever its ``mesh_lines``, and its elements end on a face there. Where none
        reaches, the wall keeps its own layers. A web still cuts a cap: the extents that
        lie inside the skin on a cap's run end on the cap's end faces. ``split`` then also
        splits the extents' layer keys.

    Returns
    -------
    SectionSolidMesh

    Raises
    ------
    ValueError
        Bad options, or a section the mesher cannot place a layer or web in; ``extents``
        that overlap themselves, that give a web another thickness than the gap its cap
        faces leave, or that turn a wall element inside out.
    NotImplementedError
        The section has a region kind the mesher does not cover yet (trailing-edge
        bonds, inserts), or a curved web.
    """
    if order not in _KINDS:
        raise ValueError(f"order must be 1 or 2, got {order!r}")
    if int(rows_per_layer) < 1:
        raise ValueError("rows_per_layer must be at least 1")
    if regions not in ("all", "walls"):
        raise ValueError(f"regions must be 'all' or 'walls', got {regions!r}")
    cut = getattr(source, "cut", source)
    jet = source if cut is not source else None
    from dataclasses import replace

    from implicit_geometry_kernel.blade.digest import geometry_digest
    from implicit_geometry_kernel.provenance import capture_events, collect_provenance

    on_plane = jet is not None and getattr(jet, "plane", "z") != "z"
    with capture_events() as events:
        # on the normal plane the mesher reads the jet: the field's runs where the plane
        # meets them, not the z cut projected onto it (decision 0050 rule 1)
        on = _JetCut(jet) if on_plane else cut
        if extents is None:
            mesher = _Mesher(on, element_size, int(rows_per_layer), int(order), split, regions, columns=columns,
                             web_columns=web_columns)
        else:
            if columns is not None or web_columns is not None:
                raise ValueError("extents cannot be given with prescribed columns or web_columns")
            from implicit_geometry_kernel.mesh.solid.web_extents import _ExtentMesher

            mesher = _ExtentMesher(on, element_size, int(rows_per_layer), int(order), split, regions,
                                   extents=extents)
        mesh = mesher.build()
        # a section mesh that lacks a region is refused, not returned (BG-197)
        mesher._check_regions(mesh.region_areas(), areas_hold=extents is None)
        _check_elements(mesh)
        mesher._check_layers(mesh)
        check_overlaps(mesh, mesher.merge)
    if on_plane:
        mesh = replace(mesh, plane=str(getattr(jet, "plane", "normal")))
    record = collect_provenance(
        "section_solid_mesh", inputs_digest=geometry_digest(_OneCut(cut), [float(cut.z)]), events=events,
        details={"element_size": element_size, "rows_per_layer": int(rows_per_layer), "split": dict(split or {}),
                 "regions": regions, "columns": None if columns is None else len(columns),
                 "extents": None if extents is None else [str(e.name) for e in extents]})
    mesh = replace(mesh, build=record)
    fld = getattr(jet, "_field", None) if jet is not None else None
    if fld is None and field is not None:
        from implicit_geometry_kernel.blade.field import BladeField

        fld = field if isinstance(field, BladeField) else BladeField(field)
    if fld is not None:
        mesh = _with_frames(mesh, fld)
    return mesh


def _key_thicknesses(fld: Any, z: float) -> dict[str, Any]:
    """``{run: {layer key: thickness}}`` of the field's cut at ``z``, and ``"__loop__"``: the loop's run names."""
    graph = fld.cut(float(z)).shell_graph()
    out: dict[str, Any] = {}
    for r in (*graph.loop, *graph.webs, *graph.branches):
        keys = tuple(r.layers)
        th = tuple(getattr(r, "layer_thicknesses_m", ()) or ())
        if len(th) != len(keys):
            th = tuple([float(r.thickness) / max(len(keys), 1)] * len(keys))
        out[r.name] = dict(zip(keys, (float(x) for x in th)))
    out["__loop__"] = tuple(r.name for r in graph.loop)
    return out


def _extend(mesh: SectionSolidMesh, wall: np.ndarray) -> np.ndarray:
    """Values on every node from values on the wall nodes (the rows that are not NaN).

    Fill corners: the discrete harmonic extension over the corner edges; fill mid-side
    nodes: the mean of their edge's corners.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    out = np.array(wall, float)
    known = ~np.isnan(out).any(axis=1)
    if known.all():
        return out
    edges: set[tuple[int, int]] = set()
    mids: dict[int, tuple[int, int]] = {}
    for el, kind in zip(mesh.elements, mesh.kinds):
        nc = 4 if kind[0] == "Q" else 3
        for i in range(nc):
            a, b = int(el[i]), int(el[(i + 1) % nc])
            edges.add((min(a, b), max(a, b)))
            if len(el) > nc:
                mids[int(el[nc + i])] = (a, b)
    free = [k for k in np.flatnonzero(~known) if int(k) not in mids]
    if free:
        idx = {int(k): i for i, k in enumerate(free)}
        rows: list[int] = []
        cols: list[int] = []
        vals: list[float] = []
        rhs = np.zeros((len(free), out.shape[1]))
        deg = np.zeros(len(free))
        for a, b in edges:
            for p, q in ((a, b), (b, a)):
                if p in idx:
                    deg[idx[p]] += 1.0
                    if q in idx:
                        rows.append(idx[p])
                        cols.append(idx[q])
                        vals.append(-1.0)
                    elif known[q]:
                        rhs[idx[p]] += out[q]
        rows += list(range(len(free)))
        cols += list(range(len(free)))
        vals += list(deg)
        A = coo_matrix((vals, (rows, cols)), shape=(len(free), len(free))).tocsr()
        out[free] = np.asarray(spsolve(A, rhs)).reshape(len(free), -1)
    for k, (a, b) in mids.items():
        if not known[k]:
            out[k] = 0.5 * (out[a] + out[b])
    return out


def _with_frames(mesh: SectionSolidMesh, fld: Any) -> SectionSolidMesh:
    """``mesh`` with each wall element's frame E read from the field at its run and ``t``."""
    from dataclasses import replace

    e1 = np.full((mesh.n_elements, 3), np.nan)
    e3 = np.full((mesh.n_elements, 3), np.nan)
    names = np.asarray(mesh.element_run, dtype=object)
    known = set(fld.run_names(mesh.z))
    for name in sorted(set(mesh.element_run) - {""}):
        if name not in known:
            continue
        sel = np.flatnonzero(names == name)
        frame = fld.reference_frame(name, mesh.element_t[sel], mesh.z)
        e1[sel], e3[sel] = frame[:, 0], frame[:, 2]
    return replace(mesh, e1=e1, e3=e3)


class _OneCut:
    """A cut as a one-station blade for ``blade.digest.geometry_digest``."""

    def __init__(self, cut: Any) -> None:
        self._cut = cut

    def section_at(self, z: float) -> Any:
        return self._cut


class _JetCut:
    """A section jet on its own plane, as the mesher reads a cut (decision 0050 rule 1).

    The shell graph is the cut's with every loop and web run moved to the jet's run of
    that name: the points where the plane meets the field's run, in plane coordinates.
    A run the field does not carry (the trailing-edge bond, a core's outline) and the
    solid regions are placed as the jet places them (``SectionJet.regions``): along
    the axis tangent onto the plane. Gauges and layer keys are the cut's.
    """

    def __init__(self, jet: Any) -> None:
        self.jet = jet
        self.z = float(jet.z)
        self.chord = float(jet.cut.chord)
        self._graph: Any = None
        line = getattr(jet.cut, "_outline", None)
        self._outline = None if line is None else np.asarray(jet._plane_xy(line), float)[:, :2]

    def _moved(self, run: Any) -> Any:
        pts = np.asarray(run.points, float)
        if len(pts) < 2:
            return run
        on_jet = self.jet.runs.get(run.name)
        if on_jet is None:
            return dataclasses.replace(run, points=self.jet._plane_xy(pts))
        from implicit_geometry_kernel.blade.skeleton import run_t

        # the jet drops repeated points; each of the run's own points is the jet's at its t
        t = run_t(pts)
        xy = np.column_stack([np.interp(t, on_jet.t, on_jet.points[:, k]) for k in (0, 1)])
        return dataclasses.replace(run, points=xy)

    def shell_graph(self) -> Any:
        if self._graph is None:
            g = self.jet.cut.shell_graph()
            self._graph = dataclasses.replace(
                g, loop=tuple(self._moved(r) for r in g.loop), webs=tuple(self._moved(r) for r in g.webs),
                branches=tuple(self._moved(r) for r in g.branches), solids=tuple(self._moved(r) for r in g.solids))
        return self._graph

    def jet_regions(self) -> tuple[Any, ...]:
        from implicit_geometry_kernel.blade.solid_regions import _mapped_regions, solid_regions

        return _mapped_regions(solid_regions(self.jet.cut), self.jet._plane_xy)


def _circular_sorted(values: Sequence[float], L: float) -> list[float]:
    """Positions on a loop of length ``L`` in order, starting after the widest gap (a foot across ``a = 0``)."""
    v = sorted(float(x) % L for x in values)
    if len(v) < 2:
        return v
    gaps = [(v[(i + 1) % len(v)] - v[i]) % L for i in range(len(v))]
    k = int(np.argmax(gaps))
    return v[k + 1:] + v[:k + 1]


class _Mesher:
    #: columns the trailing-edge wedge adds outside its paired part
    _open_columns: Sequence[float] = ()

    def __init__(self, cut: Any, element_size: float | None, rows: int, order: int,
                 split: Mapping[str, Sequence[float]] | None, regions: str,
                 columns: Sequence[float] | None = None,
                 web_columns: Mapping[str, Sequence[float]] | None = None,
                 column_names: Sequence[Any] | None = None, split_webs: Sequence[str] = (),
                 merge_plan: Sequence[Sequence[Any]] | None = None,
                 hit_plan: Mapping[str, Sequence[tuple[int, Any]]] | None = None,
                 ghost_faces: Mapping[tuple[str, int, int], tuple[float, float]] | None = None,
                 ghost_parts: Mapping[str, Sequence[tuple[Any, Any]]] | None = None,
                 part_cuts: Sequence[tuple[str, int, float]] = (),
                 web_junctions: Sequence[tuple[str, int]] = (),
                 web_column_ids: Mapping[str, Sequence[int]] | None = None) -> None:
        from implicit_geometry_kernel.blade.solid_regions import solid_regions

        #: per web, the number that names each of its prescribed columns (its place in
        #: ``web_columns`` by default): the layered solid numbers a web's columns along
        #: the span, where a station may not have them all
        self.web_column_ids = {k: [int(q) for q in v] for k, v in (web_column_ids or {}).items()}

        #: web ends (web, end) whose junction with the loop is a row line of the web here
        #: though the loop has no run end there: another station of the layered solid has
        #: one (the web is the last of a cap there), and a web has one count of row lines
        self.web_junctions = {(str(w), int(e)) for w, e in web_junctions}

        #: per layer key, parts of the layer that this section does not have and another
        #: station of the layered solid does, each as the names of the two given columns
        #: it lies between: the layer's rows are lines of the mesh there with no thickness
        #: (they have closed onto the next line out), so every station has the same lines
        self.ghost_parts = {k: [tuple(v) for v in vs] for k, vs in (ghost_parts or {}).items()}
        #: per layer key, the parts (indices in ``partial``) that are such parts
        self.ghost_zero: dict[str, list[int]] = {}
        #: a given column's name -> the (layer key, part, end) of the ghost part it bounds
        self._ghost_ends: dict[Any, tuple[str, int, int]] = {}

        #: end faces of partial layers (layer key, part, end) stood at another arc
        #: coordinate than the section's own, with a slant (inner corner's arc coordinate less the outer's): the layered solid's, where the layer is wider
        #: on the other side of a station it steps at. The layer's rows run on to there as
        #: lines of the mesh; whether they are the layer's material is the caller's to say
        self.ghost_faces = {k: (float(v[0]), float(v[1])) for k, v in (ghost_faces or {}).items()}
        #: per layer key with a face moved so, the arc range the layer's rows were added over
        self.ghost_ranges: dict[str, list[tuple[float, float]]] = {}

        #: groups of column sources (by name, see ``_sources``) that are one column: the
        #: layered solid's plan, so every station of a blade merges the same columns
        self.merge_plan = None if merge_plan is None else [tuple(g) for g in merge_plan]
        #: per web, the loop nodes (outer line 0 or 1, node name) that lie on its outer
        #: lines at some station of a blade: they are the web's nodes at every station
        self.hit_plan = {k: set(v) for k, v in (hit_plan or {}).items()}
        #: the loop nodes found on each web's outer lines at this section
        self.web_hits_found: dict[str, list[tuple[int, Any]]] = {}
        #: per web, each row line that a loop node put there (its rank along the web) and those nodes' names
        self.web_hit_names: dict[str, dict[int, set]] = {}
        #: per web, the names of the loop nodes its lines end on, at its first and its last end
        self.web_foot_names: dict[str, tuple[list, list]] = {}
        #: per web and row line a loop node put there, that node's name on the web's first face (0) and its last (1)
        self.web_hit_sides: dict[str, dict[int, dict[int, Any]]] = {}
        #: per web, its row lines across the thickness in order, counting the ones that are
        #: one line here (a sub-layer of no thickness): each line's name by what put it
        #: there, the sub-layer line the junction is on (or ``None``), and per line the
        #: place in the count of the line it is meshed as
        self.web_lines: dict[str, tuple[tuple, int | None, np.ndarray]] = {}

        self.cut = cut
        self.rows = rows
        self.order = order
        self.split = split
        self.fill = regions == "all"
        self.columns = None if columns is None else [float(a) for a in columns]
        #: a trailing-edge wedge of more than one layer closes layer by layer (R14 Section 3.3), which
        #: ``_wedge`` finds; with prescribed columns, which cannot stand where the layers end, every
        #: layer is pressed to fit
        self.by_layer = False
        self._web_names: dict[int, tuple[str, list[Any], list[int]]] = {}
        self.given_names = None if column_names is None else list(column_names)
        self.split_webs = set(split_webs)
        self.web_columns = None if web_columns is None else {k: [float(x) for x in v] for k, v in web_columns.items()}
        self.h = float(element_size) if element_size else 0.01 * float(cut.chord)
        if self.h <= 0.0:
            raise ValueError("element_size must be positive")
        self.graph = cut.shell_graph()
        unsupported = [r.name for r in self.graph.branches if len(r.points) >= 2 and r.kind != "trailing_edge_bond"]
        if unsupported:
            raise NotImplementedError(f"section_solid_mesh does not mesh branches yet: {unsupported}")
        self.loop = _Loop(self.graph)
        # columns closer than this are one column, and take one name (``_column_names``
        # matches at the same distance). With prescribed columns too: a merge that comes
        # and goes between two stations changes the section's topology along the span,
        # which the layered solid refuses by name
        self.merge = _MERGE * self.h
        self._keep_web_lines(x.thickness for r in self.graph.webs for x in _Mesher._web_stack(self, r))
        own_regions = getattr(cut, "jet_regions", None)
        self.regions = own_regions() if own_regions is not None else solid_regions(cut)
        kinds = {r.kind for r in self.regions}
        loop_names = {r.name for r in self.graph.loop}
        web_names = {r.name for r in self.graph.webs}
        bonds = {r.name for r in self.graph.branches}
        other = [r.name for r in self.regions if r.name not in loop_names | web_names | bonds and r.kind != "core"]
        if other:
            raise NotImplementedError(f"section_solid_mesh does not mesh these regions yet: {other} ({kinds})")
        from implicit_geometry_kernel.geos import dumps, lib, loads

        wall = [r.polygon for r in self.regions if r.name in loop_names | bonds]
        if not wall:
            raise ValueError("the section has no skin material")
        # the wall is the union of the loop and bond regions. They tile the material, but
        # the overlays that split it node shared edges apart by round-off, which can leave
        # a crack of no width; closing by the coincidence tolerance seals it (a change of
        # area of order the tolerance times the perimeter)
        self._seal = seal = _COINCIDENT * max(1.0, float(cut.chord))
        union = lib.unary_union([dumps(g) for g in wall])
        self.shell = loads(lib.buffer(lib.buffer(union, seal, join_style=lib.GEOSBUF_JOIN_MITRE),
                                      -seal, join_style=lib.GEOSBUF_JOIN_MITRE))
        outer = [np.asarray(p.exterior.coords, float)[:, :2] for p in _parts(self.shell)]
        self.outer_ring = max(outer, key=len)
        self.oA, self.oB = _segments([self.outer_ring])
        self._stacks: dict[int, list[_Layer]] = {}
        self._faces: list[_Face] = []
        self._face_ranges: list[tuple[str, int, int]] = []
        self._partials()
        for label, part, a in part_cuts:
            self._cut_part(label, part, a)
        #: the cap end faces' order round the loop as the section has them: a face keeps its name where a ghost place is past another
        self._face_order = sorted(range(len(self._faces)), key=lambda k: (float(self._faces[k].a) % self.loop.length, self._faces[k].depth))
        self._ghosts()
        # mesh state
        self.nodes: list[np.ndarray] = []
        self.host: list[str] = []
        self.na: list[float] = []
        self.nn: list[float] = []
        self.node_key: dict[Any, int] = {}
        self.mid: dict[tuple[int, int], int] = {}
        self.el: list[list[int]] = []
        self.el_kind: list[str] = []
        self.el_region: list[str] = []
        self.el_rkind: list[str] = []
        self.el_layer: list[str] = []
        self.el_pos: list[int] = []
        self.el_sub: list[int] = []
        self.el_row: list[int] = []
        self.straight_mid: set[int] = set()
        #: the tail's columns past the loop's corner: station index to outer and medial point
        self.tail: dict[int, tuple[np.ndarray, np.ndarray]] = {}
        #: each tail node's (and a pinched tip's) end of the loop (-1 or +1), column scale and depth in the unscaled stack
        self.tail_nodes: dict[int, tuple[int, float, float]] = {}
        self.bond_tail: set[int] = set()
        #: the blunt base the trailing-edge wedge ends on, if it does (``blunt.base_face``), and its two columns
        self._base: BaseFace | None = None
        self._base_columns: set[int] = set()
        #: the column between the two halves of that base, where the wedge closes layer by layer
        self._base_middle: int | None = None
        #: the tail's columns that stop short of the one across: a slit is between them
        self._apart: set[int] = set()
        self._facing: dict[int, tuple[np.ndarray, np.ndarray, float]] = {}
        #: the segments of the closing fan on a blunt base that one of the section's loop regions holds
        self._base_named: set[int] = set()
        self.el_t: list[np.ndarray] = []
        self.el_n: list[np.ndarray] = []

    # --------------------------------------------------------------- stacks and faces
    def stack(self, k: int) -> list[_Layer]:
        """Run ``k``'s stack, innermost first, with partial layers' a-ranges."""
        if k not in self._stacks:
            run = self.loop.runs[k]
            keys = tuple(run.layers)
            th = tuple(getattr(run, "layer_thicknesses_m", ()) or ())
            if len(th) != len(keys):
                th = (float(run.thickness),) if len(keys) == 1 else tuple([float(run.thickness) / max(len(keys), 1)] * len(keys))
            stack = _split_layers(keys, th, self.split)
            # a layer whose rows run on past its own end face into this run (a ghost
            # face) is this run's innermost layer over that range
            L = self.loop.length
            a_lo = float(self.loop.a0[k])
            a_hi = float(self.loop.a0[k + 1]) if k + 1 < len(self.loop.runs) else L
            for key, ranges in self.ghost_ranges.items():
                if key in keys or not any(_overlap(a_lo, a_hi, lo, hi, L) > self.merge for lo, hi in ranges):
                    continue
                donor = next(j for j, r in enumerate(self.loop.runs) if key in tuple(r.layers))
                more = [dataclasses.replace(lay, position=0) for lay in self.stack(donor) if lay.key == key]
                stack = more + [dataclasses.replace(lay, position=lay.position + 1) for lay in stack]
            for key, parts in self.ghost_zero.items():
                if not any(_overlap(a_lo, a_hi, *self.partial[key][j], L) > self.merge for j in parts):
                    continue
                if key in keys:
                    continue   # the run has the layer's rows, with no thickness in the part's range (`present`)
                donor = next(j for j, r in enumerate(self.loop.runs) if key in tuple(r.layers))
                more = [dataclasses.replace(lay, position=0, thickness=0.0) for lay in self.stack(donor) if lay.key == key]
                stack = more + [dataclasses.replace(lay, position=lay.position + 1) for lay in stack]
            self._stacks[k] = stack
        return self._stacks[k]

    def _cut_part(self, label: str, part: int, a: float) -> None:
        """Make two parts of a partial layer's part at the column ``a``: the material goes on across it."""
        L = self.loop.length
        lo, hi = self.partial[label][part]
        new = len(self.partial[label])
        self.partial[label][part] = (lo, a % L)
        self.partial[label].append((a % L, hi))
        self._face_ranges = [(q, new, e) if (q, j, e) == (label, part, 1) else (q, j, e) for q, j, e in self._face_ranges]
        k = self.loop.run_index(a)
        layers = self.present(k, a)
        at = [lay.key for lay in layers].index(label)
        inner, outer = (float(sum(lay.thickness for lay in layers[i:])) for i in (at, at + sum(q.key == label for q in layers)))
        for q, e in ((part, 1), (new, 0)):
            self._faces.append(_Face(a % L, outer, self.column_point(a, outer), self.column_point(a, inner), a % L, cut=True))
            self._face_ranges.append((label, q, e))

    def _ends(self) -> list[_Face]:
        """The end faces the layers' material ends on."""
        return [f for f in self._faces if not f.cut]

    def _ghosts(self) -> None:
        """Stand the faces of ``ghost_faces`` at their given arc coordinates.

        The face keeps its depths and takes the given slant; the layer's present-range runs to it.
        """
        L = self.loop.length
        for k, (label, part, end) in enumerate(self._face_ranges):
            given = self.ghost_faces.get((label, part, end))
            if given is None:
                continue
            a_new, slant = given
            face = self._faces[k]
            a_old = float(face.a)
            P, ray, c = self.loop.column(a_old)
            inner_depth = 0.5 * self.loop.gauge_at(a_old) - float((face.inner - P) @ ray) * c
            face.a = float(a_new) % L
            face.a_inner = (face.a + slant) % L
            face.outer = self.column_point(face.a, face.depth)
            face.inner = self.column_point(face.a_inner, inner_depth)
            rng = list(self.partial[label][part])
            rng[end] = face.a
            self.partial[label][part] = (rng[0], rng[1])
            lo, hi = (a_old, face.a) if end == 1 else (face.a, a_old)
            self.ghost_ranges.setdefault(label, []).append((lo % L, hi % L))
        for label, pairs in self.ghost_parts.items():
            for pair in pairs:
                ends = []
                for end, name in enumerate(pair):
                    k = (self.given_names or []).index(name)
                    assert self.columns is not None
                    ends.append(float(self.columns[k]) % L)
                    self._ghost_ends[name] = (label, len(self.partial.get(label, ())), end)
                self.ghost_zero.setdefault(label, []).append(len(self.partial.get(label, ())))
                self.partial.setdefault(label, []).append((ends[0], ends[1]))

    def _partials(self) -> None:
        """Present-ranges and end faces of layers whose polygon covers part of the loop (caps).

        Each part of a cap's polygon (a cap a web cuts in two has two) is present between
        its two end faces: the steepest long edges of its ring near each end of its arc range.
        """
        self.partial: dict[str, list[tuple[float, float]]] = {}
        loop = self.loop
        L = loop.length
        junctions = self._junctions()
        found: list[tuple[str, list[float], list[_Face | None]]] = []
        for label, poly in ((key, share) for region in self.regions for key, share in region.partials):
            for part in _parts(poly):
                ring = _straight(np.asarray(part.exterior.coords, float)[:, :2])
                an = np.column_stack(loop.locate_many(ring[:-1]))
                a_ref = an[0, 0]
                rel = (an[:, 0] - a_ref + 0.5 * L) % L - 0.5 * L
                lo, hi = a_ref + rel.min(), a_ref + rel.max()
                E = np.diff(ring, axis=0)
                ln = np.linalg.norm(E, axis=1)
                a_mid, _ = loop.locate_many(0.5 * (ring[:-1] + ring[1:]))
                _, T = loop.at(a_mid)
                # an end face is steep to the wall, or crosses the layer however obliquely: a cap cut
                # by a web's face, where the web meets a round root off its middle
                through = np.abs(np.roll(an[:, 1], -1) - an[:, 1]) > 0.5 * (an[:, 1].max() - an[:, 1].min())
                steep = (ln > _SUM_ROUNDOFF) & (through | (np.abs(np.einsum("ij,ij->i", E, T)) < 0.5 * ln))
                faces = []
                for i in (int(x) for x in np.flatnonzero(steep)):
                    j = (i + 1) % len(an)
                    p, q = ring[i], ring[i + 1]
                    (ap, np_), (aq, nq) = an[i], an[j]
                    outer, inner, a_o, n_o = (p, q, ap, np_) if np_ > nq else (q, p, aq, nq)
                    faces.append((a_o, outer, inner, n_o, float(ln[i]), ap + 0.5 * ((aq - ap + 0.5 * L) % L - 0.5 * L)))
                # a part can hold more than one range: where a web cuts a cap down to the skin
                # and leaves the two sides touching at a point, the ring is one part with a
                # notch. Interior faces bound the sub-ranges; a sub-range is present where the
                # mid-depth point halfway between the middles of its two faces lies inside the ring
                # (halfway between their feet it can be beside the notch of a web that leans).
                n_mid = 0.5 * (float(an[:, 1].min()) + float(an[:, 1].max()))
                cap_t = float(an[:, 1].max() - an[:, 1].min())
                cuts = sorted({float(a_ref + (f[0] - a_ref + 0.5 * L) % L - 0.5 * L) for f in faces
                               if f[4] >= 0.5 * cap_t})
                bounds = [lo] + [c for c in cuts if lo + self.merge < c < hi - self.merge] + [hi]
                ranges: list[list[float]] = []

                def middle(b: float, faces: list = faces) -> float:
                    """The arc coordinate of the end face at ``b`` at its middle depth (``b`` where there is none)."""
                    face = min((f for f in faces if abs((f[0] - b + 0.5 * L) % L - 0.5 * L) <= self.merge),
                               default=None, key=lambda f: -f[4])
                    return b if face is None else b + ((face[5] - b + 0.5 * L) % L - 0.5 * L)

                for b0, b1 in zip(bounds[:-1], bounds[1:]):
                    P_, T_ = loop.at(0.5 * (middle(b0) + middle(b1)))
                    q = P_[0] + n_mid * loop.outward(T_)[0]
                    if not point_in_ring(ring, q):
                        continue
                    if ranges and abs(ranges[-1][1] - b0) <= _SUM_ROUNDOFF:
                        ranges[-1][1] = b1
                    else:
                        ranges.append([b0, b1])
                if not ranges:
                    ranges = [[lo, hi]]
                for r_lo, r_hi in ranges:
                    tol_e = max(0.25 * (r_hi - r_lo), _COINCIDENT)
                    ends: list[float] = []
                    ends_at: list[_Face | None] = []
                    for end in (r_lo, r_hi):
                        near = [f for f in faces if abs((f[0] - end + 0.5 * L) % L - 0.5 * L) <= tol_e]
                        if not near:
                            ends.append(float(end) % L)
                            ends_at.append(None)
                            continue
                        a_o, outer, inner, n_o, *_ = max(near, key=lambda f: (-abs((f[0] - end + 0.5 * L) % L - 0.5 * L) // self.merge, f[4]))
                        a_o = float(a_o) % L
                        # a face on a run end is that run end's column: the polygons are chord
                        # polylines, so a cap ending on a partition boundary lands a fraction of
                        # the wall thickness from it
                        snap = max(self.merge, _FACE_SNAP * float(loop.gauge_at(a_o)))
                        for k, b in enumerate(loop.a0):
                            moved = abs((b - a_o + 0.5 * L) % L - 0.5 * L)
                            if 0.0 < moved <= snap and not self._on_web_face(junctions.get(k), outer, inner):
                                emit_event("clamp", "mesh.solid.section", "cap end face moved onto the run end",
                                           layer=label, a_face=float(a_o), a_run_end=float(b), moved_m=float(moved),
                                           margin_m=float(snap - moved))
                                a_o = float(b)
                        face = _Face(a_o, 0.5 * loop.gauge_at(a_o) - n_o, outer, inner, float(loop.locate(inner)[0]))
                        for k, b in enumerate(loop.a0):
                            off = (a_o - b + 0.5 * L) % L - 0.5 * L
                            outside = loop.runs[k - 1 if off < 0.0 else k]
                            if (self.merge < abs(off) < loop.gauge_at(a_o) and self._on_web_face(junctions.get(k), outer, inner)
                                    and (off < 0.0) == (end == r_lo) and label not in outside.layers):
                                # the face stands under the web outside the cap's own run, whose layers
                                # start on the run end: the face's column is the run end's (BG-252)
                                emit_event("clamp", "mesh.solid.section", "cap end face moved onto the run end",
                                           layer=label, a_face=face.a, a_run_end=float(b), moved_m=abs(float(off)),
                                           margin_m=0.0)
                                face = dataclasses.replace(face, a=float(b), outer=self.column_point(float(b), face.depth))
                        ends.append(face.a)
                        ends_at.append(face)
                    found.append((label, ends, ends_at))
        for label, ends, ends_at in self._across_webs(self._joined_parts(self._without_slivers(found))):
            for e, f in enumerate(ends_at):
                if f is not None:
                    self._faces.append(f)
                    self._face_ranges.append((label, len(self.partial.get(label, ())), e))
            self.partial.setdefault(label, []).append((ends[0], ends[1]))

    def _across_webs(self, parts: list[tuple[str, list[float], list[_Face | None]]]
                     ) -> list[tuple[str, list[float], list[_Face | None]]]:
        """``parts`` as they are: a web that passes through a cap parts it (layers given as extents pass over it)."""
        return parts

    def _joined_parts(self, parts: list[tuple[str, list[float], list[_Face | None]]]
                      ) -> list[tuple[str, list[float], list[_Face | None]]]:
        """``parts`` with two of one layer that touch made one: the regions part a cap under a web that stands on it."""
        L = self.loop.length
        out = [(label, list(ends), list(faces)) for label, ends, faces in parts]
        i = 0
        while i < len(out):
            label, ends, faces = out[i]
            j = next((j for j, (other, theirs, _) in enumerate(out) if j != i and other == label
                      and abs((theirs[0] - ends[1] + 0.5 * L) % L - 0.5 * L) <= self.merge), None)
            if j is None:
                i += 1
                continue
            out[i] = (label, [ends[0], ends[0] + (out[j][1][1] - ends[0]) % L], [faces[0], out[j][2][1]])
            del out[j]
            i = 0
        return out

    def _without_slivers(self, parts: list[tuple[str, list[float], list[_Face | None]]]
                         ) -> list[tuple[str, list[float], list[_Face | None]]]:
        """``parts`` with each part that has one end face only joined to the part it touches.

        Where a cap's partition boundary and a leaning web's face leave the same column, the
        cap between them is a triangle: it has the web's face and no other, and no width
        on the wall. The cap's next part starts on that column, with the boundary as its
        end face. It takes the triangle in and ends on the web's face instead: the face's
        line, from the cap's inner surface to its outer one.

        Where the boundary leaves the web's face part-way through the cap, the triangle is
        on the inner part of that face and the next part has the outer part of it as its
        end face: the two are one face, the next part's.
        """
        loop = self.loop
        L = loop.length
        out = [(label, list(ends), list(faces)) for label, ends, faces in parts]
        drop = set()
        for i, (label, _, faces) in enumerate(out):
            only = [f for f in faces if f is not None]
            if len(only) != 1:
                continue
            sliver = only[0]
            for j, (other, ends_j, theirs) in enumerate(out):
                if j == i or j in drop or other != label or None in theirs:
                    continue
                snap = max(self.merge, _FACE_SNAP * float(loop.gauge_at(sliver.a)))
                # the outer part of the same face: it ends where the triangle's face starts
                e = next((e for e, f in enumerate(theirs) if f is not None
                          and float(np.linalg.norm(f.inner - sliver.outer)) <= snap), None)
                if e is not None:
                    outer_part = theirs[e]
                    assert outer_part is not None
                    theirs[e] = dataclasses.replace(outer_part, inner=sliver.inner, a_inner=sliver.a_inner)
                    drop.add(i)
                    break
                e = next((e for e, f in enumerate(theirs) if f is not None
                          and abs((f.a - sliver.a + 0.5 * L) % L - 0.5 * L) <= snap), None)
                if e is None:
                    continue
                run = loop.runs[loop.run_index((ends_j[0] + 0.5 * ((ends_j[1] - ends_j[0]) % L)) % L)]
                keys = tuple(run.layers)
                if label not in keys:
                    continue
                th = tuple(getattr(run, "layer_thicknesses_m", ()) or ())
                if len(th) != len(keys):
                    th = tuple([float(run.thickness) / len(keys)] * len(keys))
                # the cap's outer surface: under the layers outside it (the stack is innermost first)
                top = float(sum(th[len(keys) - keys[::-1].index(label):]))
                along = sliver.outer - sliver.inner
                along = along / max(float(np.linalg.norm(along)), _TINY)
                p = np.array(sliver.outer, float)
                for _ in range(8):
                    a_p, n_p = loop.locate(p)
                    p = p + (0.5 * float(loop.gauge_at(a_p)) - float(n_p) - top) * along
                a_p, n_p = loop.locate(p)
                face = _Face(float(a_p) % L, 0.5 * float(loop.gauge_at(a_p)) - float(n_p), p, sliver.inner,
                             sliver.a_inner)
                for b in loop.a0:
                    # beside a run end the face's column would cross the run end's own: the face
                    # stands on that column, from its point on the cap's outer surface
                    moved = abs((float(b) - face.a + 0.5 * L) % L - 0.5 * L)
                    if moved <= snap:
                        emit_event("clamp", "mesh.solid.section", "cap end face moved onto the run end",
                                   layer=label, a_face=float(face.a), a_run_end=float(b), moved_m=float(moved),
                                   margin_m=float(snap - moved))
                        face = _Face(float(b), top, self.column_point(float(b), top), sliver.inner, sliver.a_inner)
                theirs[e], ends_j[e] = face, face.a
                drop.add(i)
                break
        return [p for i, p in enumerate(out) if i not in drop]

    def present(self, k: int, a: float) -> list[_Layer]:
        """The layers of run ``k`` present at ``a`` (a partial layer only between its faces)."""
        out = []
        L = self.loop.length
        for lay in self.stack(k):
            rngs = self.partial.get(lay.key)
            if rngs is not None:
                on = [j for j, (lo, hi) in enumerate(rngs) if (a - lo) % L <= (hi - lo) % L + _SUM_ROUNDOFF]
                if not on:
                    continue
                if set(on) <= set(self.ghost_zero.get(lay.key, ())):
                    lay = dataclasses.replace(lay, thickness=0.0)   # another station's part: its rows, closed
            out.append(lay)
        return out

    def face_at(self, a: float) -> _Face | None:
        """The partial layer's end face whose column stands at ``a``, if any."""
        L = self.loop.length
        for f in self._ends():
            if abs((f.a - a + 0.5 * L) % L - 0.5 * L) <= _ON_FACE * self.h:
                return f
        return None

    # --------------------------------------------------------------- columns
    def _column_depths(self, k: int, i: int, layers: list[_Layer], after: bool) -> np.ndarray:
        """Column ``i``'s row-line depths for ``layers`` of run ``k``: cut where the wall stops, or pressed to it.

        ``after`` says on which side of the column: the wall can stop at two depths where a layer ends.
        """
        a = self.stations[i]
        return self.depths(k, a, layers, 1.0, self.stop[i][after]) if self.by_layer else self.depths(k, a, layers, self.scale[i])

    def depths(self, k: int, a: float, layers: list[_Layer], scale: float = 1.0, stop: float = np.inf) -> np.ndarray:
        """Row-line depths from the OML for ``layers`` (innermost first), outermost first, scaled, none past ``stop``."""
        th = [lay.thickness for lay in layers][::-1]
        out = [0.0]
        for t in th:
            out += list(out[-1] + t * np.arange(1, self.rows + 1) / self.rows)
        return cut_to(scale * np.asarray(out), stop, self.merge)

    def column_point(self, a: float, depth: float, face: _Face | None = None, side: int = 0) -> np.ndarray:
        """The point at ``depth`` from the OML on the column at ``a``."""
        if face is not None and depth > face.depth * (1 + _MERGE):
            span = max(float(np.linalg.norm(face.inner - face.outer)), _TINY)
            # the face's own depth range: from its outer corner to its inner corner
            P, ray, c = self.loop.column(a)
            inner_depth = 0.5 * self.loop.gauge_at(a) - float((face.inner - P) @ ray) * c
            f = (depth - face.depth) / max(inner_depth - face.depth, _TINY)
            del span
            return face.outer + f * (face.inner - face.outer)
        P, ray, c = self.loop.column(a, side)
        g = self.loop.gauge_at(a, side)
        return P + (0.5 * g - depth) / c * ray

    def _tip_point(self, a: float) -> np.ndarray:
        """The trailing tip of the outer mould line, seen from the loop's corner at ``a``.

        It is the outline's own vertex farthest along the corner's mitre. The mitre's own
        point, half the gauge over the sine of the half angle past the corner, is the same
        one only where both skins run to the tip at their constant offset; at a very sharp
        edge it lies outside the section. A trailing-edge bond (a medial edge) ends on
        the mitre's point, as its geometry does.
        """
        if self._base is not None:
            return self._base.touch
        P, ray, _ = self.loop.column(a)
        far = np.array(self.outer_ring[int(np.argmax((self.outer_ring - P) @ ray))])
        if any(r.kind == "trailing_edge_bond" for r in self.graph.branches):
            # a bond's two sides are straight to the mitre's point; an outline that runs on past
            # it (a cusp) has its own tip (BG-250)
            mitre = self.column_point(a, 0.0)
            return far if float((far - mitre) @ ray) > self.merge else mitre
        return far

    # --------------------------------------------------------------- nodes and elements
    def node(self, key: Any, p: np.ndarray, host: str, a: float, n: float) -> int:
        if key in self.node_key:
            return self.node_key[key]
        self.node_key[key] = len(self.nodes)
        self.nodes.append(np.asarray(p, float))
        self.host.append(host)
        self.na.append(float(a))
        self.nn.append(float(n))
        return self.node_key[key]

    def add(self, corners: list[int], mids: list[Any], region: str, rkind: str, layer: _Layer | None,
            t: np.ndarray, n: np.ndarray, row: int = -1) -> None:
        """Add one element; ``mids[i]`` makes the mid-side node of edge ``i`` (``callable() -> (p, host, a, n)``).

        Repeated corners collapse a quadrilateral to a triangle.
        """
        keep = [i for i in range(len(corners)) if corners[i] != corners[(i + 1) % len(corners)]]
        ring = [corners[i] for i in keep]
        mm = [mids[i] for i in keep]
        if len(set(ring)) < 3 or len(set(ring)) != len(ring):
            return
        X = np.array([self.nodes[c] for c in ring])
        area = 0.5 * float(np.sum(X[:, 0] * np.roll(X[:, 1], -1) - np.roll(X[:, 0], -1) * X[:, 1]))
        if area < 0.0:
            ring = ring[::-1]
            mm = [mm[(len(mm) - 2 - i) % len(mm)] for i in range(len(mm))]
        kind = _KINDS[self.order][0 if len(ring) == 4 else 1]
        nodes = list(ring)
        if self.order == 2:
            for i in range(len(ring)):
                a, b = ring[i], ring[(i + 1) % len(ring)]
                key = (min(a, b), max(a, b))
                if key not in self.mid:
                    made = mm[i]() if mm[i] is not None else None
                    straight = made is None
                    if made is None:
                        p = 0.5 * (self.nodes[a] + self.nodes[b])
                        h = self.host[a] if self.host[a] == self.host[b] else ""
                        made = (p, h, 0.5 * (self.na[a] + self.na[b]), 0.5 * (self.nn[a] + self.nn[b]))
                    p, h, pa, pn = made
                    self.mid[key] = self.node(("mid",) + key, p, h, pa, pn)
                    if straight:
                        # the midpoint of a straight edge: it moves with its two corners
                        self.straight_mid.add(self.mid[key])
                nodes.append(self.mid[key])
        self.el.append(nodes)
        self.el_kind.append(kind)
        self.el_region.append(region)
        self.el_rkind.append(rkind)
        self.el_layer.append(layer.key if layer is not None else region)
        self.el_pos.append(layer.position if layer is not None else -1)
        self.el_sub.append(layer.sublayer if layer is not None else 0)
        self.el_row.append(int(row))
        self.el_t.append(np.asarray(t, float))
        self.el_n.append(np.asarray(n, float))

    # --------------------------------------------------------------- build
    def build(self) -> SectionSolidMesh:
        loop = self.loop
        L = loop.length
        webs = self._webs()
        self._web_info = webs
        #: the column sources as found, before any plan moves them (the layered solid
        #: reads which of them merge at this station)
        # (not the foot of web row lines that are one line here: where a sub-layer has no
        # thickness the line that stays stands where the one that closed onto it stood,
        # which says nothing of the stations where the two are apart)
        closed = {("foot", w["run"].name, e, int(q)) for w in webs for e in (0, 1)
                  for q in set(self.web_lines[w["run"].name][2].tolist())
                  if int(np.sum(self.web_lines[w["run"].name][2] == q)) > 1}
        self.sources_found = [(a, name) for a, name, _ in self._sources(webs) if name not in closed]
        if self.merge_plan:
            self._follow_plan(webs)
        fixed = self._breaks()
        for w in webs:
            for end in w["feet"]:
                fixed += list(end)
        no_fill: list[tuple[float, float]] = []
        for w in webs:
            for end in w["feet"]:
                s = _circular_sorted(end, L)
                no_fill += [(s[i], s[i + 1]) for i in range(len(s) - 1)]
        if self.columns is not None:
            spans = []
            for w in webs:
                for end in w["feet"]:
                    ends = _circular_sorted(end, L)
                    spans.append((ends[0], ends[-1]))

            def in_foot(a: float) -> bool:
                # anywhere inside a web's foot, near an inner row line too: the web's band ends there
                return any(self.merge < (a - x) % L < (y - x) % L - self.merge for x, y in spans)
            # a prescribed column on one of the mesher's own (a run end, a cap end face, a
            # web row line's foot) is that column, which takes its name: kept as a second
            # column it would be a strip of no width under one name
            own = np.asarray(fixed, float) % L
            near = self.merge

            def on_own(a: float) -> bool:
                return bool(own.size) and float(np.min(np.abs((own - a + 0.5 * L) % L - 0.5 * L))) <= near
            fixed += [a % L for a in self.columns if not in_foot(a % L) and not on_own(a % L)]
        stations = self._stations(fixed, no_fill)
        stations, side, scale, tip, pair = self._wedge(stations)
        for fan in self.loop.fans:              # their columns as deep as the bend's wall end on one node
            on = [i for i, a in enumerate(stations) if i not in pair and fan.holds(a, L, self.merge) and
                  sum(lay.thickness for lay in self.present(self.loop.run_index(a), a)) >= fan.depth - _COINCIDENT]
            pair.update({i: (on[0], True) for i in on[1:]})
        self.stations, self.side, self.scale, self._tips = stations, side, scale, tip
        #: where the wedge closes layer by layer, the depth each column stops at (infinite outside the wedge)
        self.stop = [(np.inf, np.inf)] * len(stations) if not self.wedge_pairs else self._stops
        self.column_names = self._column_names(webs, stations, side, tip, pair)
        M = len(stations)
        bond = next((r for r in self.graph.branches if r.kind == "trailing_edge_bond"), None)

        # each segment's run, half-column and layers; a segment of no length (either side of
        # a split trailing-edge corner) takes the run of its non-tip end
        seg_layers = []
        for i in range(M):
            j = (i + 1) % M
            a, b = stations[i], stations[j]
            span = (b - a) % L
            if span <= _SUM_ROUNDOFF * L:
                ends = [tip[q] or q == self._base_middle for q in (i, j)]
                sd = side[i] if not ends[0] else side[j]
                am = a
                k = loop.run_index(a, sd if sd else (-1 if ends[1] else 1))
                if any(ends) and self._base is not None:
                    held = self._base_run(i if ends[1] else j)
                    if held is not None:
                        k = held
                        self._base_named.add(i)
            else:
                am = (a + span / 2.0) % L
                k = loop.run_index(am)
                if self._base is not None and any(self.merge < (e - a) % L < span - self.merge for e in loop.a0):
                    # a wedge on a base has no column at a short closure's end: the element is the
                    # region's that holds its middle (BG-251)
                    corners = [p for q, x in ((i, a), (j, b)) for p in self.tail.get(q) or (
                        self.column_point(x, d, None, side[q])
                        for d in (0.0, float(self._column_depths(k, q, self.present(k, am), q == i)[-1])))]
                    held = self._run_at(np.mean(corners, axis=0))
                    k = k if held is None else held
            seg_layers.append((k, am, self.present(k, am), span <= _SUM_ROUNDOFF * L))
        self._seg_layers = seg_layers
        col_depths: list[np.ndarray] = []
        named: list[np.ndarray] = []
        for i in range(M):
            ds, rows_of = [], []
            for q in (i - 1, i):
                k, _, lay, _ = seg_layers[q % M]
                ds.append(self._column_depths(k, i, lay, q == i))
                rows_of.append([(x.key, x.sublayer) for x in lay])
            col_depths.append(np.unique(np.round(np.concatenate(ds), 15)))
            if self.ghost_zero and rows_of[0] == rows_of[1]:
                # a part another station has begins where this one ends: the same rows on both
                # sides, closed on the one, are counted once
                ds = [max(ds, key=lambda d: float(d[-1]))]
            named.append(_row_lines([np.round(d, 15) for d in ds]))
        for a in (a for w in webs for f in w["feet"] for a in f):
            i = int(np.argmin(np.abs((np.asarray(stations) - a + 0.5 * L) % L - 0.5 * L)))
            at_face, share = self.face_at(stations[i]), share_of(a)
            if share is not None and share <= 1.0 and at_face is not None:
                d = round(at_face.depth + share * (float(col_depths[i].max()) - at_face.depth), 15)
                if float(np.min(np.abs(col_depths[i] - d))) > _ROUNDOFF:
                    col_depths[i], named[i] = np.union1d(col_depths[i], d), np.sort(np.append(named[i], d))
        on_line = self._shared_places(pair, col_depths, named) if self.wedge_pairs and self.by_layer else {}
        self._col_depths = col_depths
        #: each column's row lines for the nodes' names: a row line that has closed onto
        #: the one outside it (a sub-layer of no thickness here) keeps its place in the
        #: count, so the lines inside it keep their names along the span
        self._col_named = named

        def loop_node(i: int, d: float) -> int:
            i %= M
            i, d = on_line.get((i, round(float(d), 15)), (i, d))
            if i in pair and pair[i][1] and i not in self._facing and i not in self._apart and abs(d - col_depths[i].max()) <= _ROUNDOFF:
                # the paired side's medial node is the owner's
                return loop_node(pair[i][0], col_depths[pair[i][0]].max())
            a = stations[i]
            if tip[i]:
                q = self.node(("loop", i, 0.0), self._tip_point(a), "loop", a, 0.5 * loop.gauge_at(a))
                if bond is None:
                    self.tail_nodes[q] = (-1, 1.0, 0.0)     # on the outline, at no depth
                return q
            if i in self.tail:
                out, mid = self.tail[i]
                f = d / max(float(col_depths[i].max()), _TINY)
                q = self.node(("loop", i, round(float(d), 15)), out + f * (mid - out), "loop", a,
                              0.5 * loop.gauge_at(a, side[i]) - d)
                if bond is None or self._base is not None:
                    self.tail_nodes[q] = (side[i] or -1, 1.0, d) if self.by_layer else (side[i], scale[i], d / scale[i])
                else:
                    self.bond_tail.add(q)      # the bond's own tail, past the skins' ends: on no run
                return q
            face = self.face_at(a) if not side[i] else None
            p = self.column_point(a, d, face, side[i])
            key = ("loop", i, round(float(d), 15))
            if face is not None and d > face.depth * (1 + _MERGE):
                a_n = loop.locate(p, window=(a - self.h, a + self.h))
                return self.node(key, p, "loop", a_n[0], a_n[1])
            return self.node(key, p, "loop", a, 0.5 * loop.gauge_at(a, side[i]) - d)

        def loop_mid(a: float, d: float, sd: int = 0) -> Any:
            def make() -> tuple:
                p = self.column_point(a, d, None, sd)
                return p, "loop", a, 0.5 * loop.gauge_at(a, sd) - d
            return make

        def edge_mid(a: float, d: float, first: int, last: int) -> Any:
            """The mid-node of an edge along the wall, or none (a straight edge).

            The loop's half-way column cuts the edge near its middle, except where an end
            of the edge is not on its own column's normal: at a pinched tip, which lies
            half the gauge over the sine of half the edge's angle past the loop's corner,
            and on a cap's slanted end face. Nearer an end than a quarter of the edge a
            quadratic element folds over, so outside the middle third the edge is straight.
            """
            def make() -> tuple | None:
                if d > 0.0 and self.loop.in_bend(a):
                    return None                 # its normal has crossed the bend's before the inner face
                p = self.column_point(a, d)
                e = self.nodes[last] - self.nodes[first]
                along = float((p - self.nodes[first]) @ e) / max(float(e @ e), _TINY)
                return loop_mid(a, d)() if 1.0 / 3.0 <= along <= 2.0 / 3.0 else None
            return make

        past = [a for w in webs for f in w["feet"] for a in f if (share_of(a) or 0.0) > 1.0]
        for i in range(M):
            k, am, lay, flat = seg_layers[i]
            j = (i + 1) % M
            run = loop.runs[k]
            region, rkind = run.name, run.kind
            if flat and bond is not None and i not in self._base_named:
                region, rkind = bond.name, bond.kind
            dl, dr = self._column_depths(k, i, lay, True), self._column_depths(k, j, lay, False)
            cut = self.by_layer and min(scale[i], scale[j]) < 1.0
            dm = self.depths(k, am, lay, *((1.0, self._leaving(am)) if cut and not flat else (self._scale_at(am, i),)))
            Lc = [d for d in col_depths[i] if d <= dl[-1] + _ROUNDOFF]
            Rc = [d for d in col_depths[j] if d <= dr[-1] + _ROUNDOFF]
            P, T = loop.at(am, side[i] or side[j]) if flat else loop.at(am)
            if self._base is not None and self._base_middle in (i, j):      # the layers here lie along the base
                along = self.tail[j][0] - self.tail[i][0]
                T = (along / float(np.linalg.norm(along)))[None]
            nrm = loop.outward(T)[0]
            strip = rows_between(Lc, Rc, dl, dr) if cut else self._strip(
                Lc, Rc, dl, dr, any(x.thickness <= 0.0 for x in lay))
            for (l0, l1, r0, r1, rl0, rl1, rr0, rr1, row) in strip:
                # element corners in column/depth form; repeated nodes collapse to triangles
                c = [loop_node(i, l0), loop_node(j, r0), loop_node(j, r1), loop_node(i, l1)]
                m01 = float(np.interp(0.5 * (rl0 + rr0), np.arange(len(dm)), dm))
                m23 = float(np.interp(0.5 * (rl1 + rr1), np.arange(len(dm)), dm))
                mids = [None, None, None, None] if flat or {i, j} & self._base_columns else [
                    edge_mid(self._mid_column(i, j, am, m01), m01, c[0], c[1]), None,
                    edge_mid(self._mid_column(i, j, am, m23), m23, c[2], c[3]), None]
                if self.face_at(stations[i]) is None and scale[i] > 0 and not tip[i] and i not in self.tail:
                    mids[3] = loop_mid(stations[i], 0.5 * (l0 + l1), side[i])
                if self.face_at(stations[j]) is None and scale[j] > 0 and not tip[j] and j not in self.tail:
                    mids[1] = loop_mid(stations[j], 0.5 * (r0 + r1), side[j])
                layer = lay[::-1][row // self.rows]
                if flat and bond is not None and i not in self._base_named:
                    layer = dataclasses.replace(
                        layer, position=list(bond.layers).index(layer.key) if layer.key in bond.layers else -1,
                        partial=None)
                if past and l1 >= dl[-1] - _ROUNDOFF and r1 >= dr[-1] - _ROUNDOFF:
                    parts = split_inner(c, self._past_corner(past, i, 0), self._past_corner(past, j, 1))
                    if len(parts) > 1:
                        for ring in parts:
                            self.add(ring, [mids[0] if ring[:2] == c[:2] else None, None, None, None][:len(ring)],
                                     region, rkind, layer, T[0], nrm, row % self.rows)
                        continue
                self.add(c, mids, region, rkind, layer, T[0], nrm, row % self.rows)
        self._mesh_webs(webs, loop_node, col_depths)
        self._after_walls()
        if self.fill:
            self._fill_cells()
        return self._result()

    def _check_layers(self, mesh: Any) -> None:
        """Nothing to check: the section's regions are the layers' own areas (:meth:`_check_regions`)."""

    def _check_regions(self, meshed: Mapping[str, float], *, areas_hold: bool = True, kind: str | None = None) -> None:
        """Refuse a built mesh whose elements do not hold each of the section's regions (BG-197).

        ``meshed`` is the mesh's area per region. A wall region must hold its own area to
        ``_REGION_AREA`` of it or ``_REGION_CORNER`` of its mean thickness squared,
        whichever is more, as it is or with the slivers between its edges and its outline
        taken off (:func:`~implicit_geometry_kernel.mesh.solid.chords.chord_area`, BG-252);
        a core must be within ``_CORE_AREA``. A region smaller than one wall element may
        have no element: its material is in the elements of the region beside it, which is
        a ``clamp`` event. With ``areas_hold`` false (layers that end along the wall take
        area from the cut's regions) only a missing region is refused. ``kind`` checks the regions of that
        kind only: a layered solid's sections are checked for their webs (BG-303).
        """
        areas: dict[str, float] = {}
        kinds: dict[str, str] = {}
        for r in self.regions:
            if (r.kind != "core" or self.fill) and kind in (None, r.kind):
                areas[r.name] = areas.get(r.name, 0.0) + float(r.area)
                kinds[r.name] = r.kind
        gauge = np.asarray(self.loop.gauge, float)
        one_element = self.h * float(gauge[gauge > 0.0].min()) if np.any(gauge > 0.0) else 0.0
        for name, area in areas.items():
            got = float(meshed.get(name, 0.0))
            if area <= 0.0:
                continue
            if got <= 0.0 and area <= one_element:
                emit_event("clamp", "mesh.solid.section", "region smaller than one wall element has no element of its own",
                           region=name, area_m2=area, margin_m2=float(one_element - area))
                continue
            if got <= 0.0:
                raise ValueError(f"the mesh has no element of region {name!r} ({area:.3e} m2 of the section); "
                                 "the section's walls leave no cell for it, or its end faces were not found")
            if not areas_hold:
                continue
            allowed, off = _CORE_AREA * area, got - area
            if kinds[name] != "core":
                parts = [r.polygon for r in self.regions if r.name == name]
                allowed = max(_REGION_AREA * area, _REGION_CORNER * mean_thickness(parts) ** 2)
                if abs(off) > allowed:
                    held = [el for el, r in zip(self.el, self.el_region, strict=True) if r == name]
                    # a web's side is straight, so a strip beside it is a misplaced foot (BG-303);
                    # a normal plane's regions are the z cut's, thinner than the walls the mesh builds there
                    near = self.merge if kinds[name] == "web" and not isinstance(self.cut, _JetCut) else np.inf
                    off -= chord_area(np.asarray(self.nodes, float), held, parts, _CORNER_TURN, self._seal, near)
            if abs(off) > allowed:
                raise ValueError(f"the mesh holds {got:.4e} m2 of region {name!r} where the section has {area:.4e} m2 "
                                 f"and the element size explains {got - area - off:.1e} m2 of the difference (allowed "
                                 f"beyond that: {allowed:.1e} m2); another region's elements hold the rest")

    def _after_walls(self) -> None:
        """Called when the loop's and the webs' elements are made, before the cells are filled."""

    def _breaks(self) -> list[float]:
        """The loop positions that are columns: the run ends, the loop's corners and the cap end faces."""
        # prescribed columns are the same at every station of a chunk, and a corner inside a run is not
        ends = self.loop.corners() if self.columns is None else self.loop.a0
        return [*(float(a) for a in ends), *(f.a for f in self._faces)]

    def _mid_column(self, i: int, j: int, am: float, d: float) -> float:
        """Where a mid-side node of the segment from column ``i`` to ``j`` stands at depth ``d``."""
        return am

    def _strip(self, Lc: list[float], Rc: list[float], dl: np.ndarray, dr: np.ndarray, closed: bool
               ) -> list[tuple[float, float, float, float, float, float, float, float, int]]:
        """A segment's elements ``(l0, l1, r0, r1, rl0, rl1, rr0, rr1, row)``.

        The depths on its two columns (:meth:`_zip`), each one's coordinate in the segment's
        own row lines (for the mid-side nodes), and the row the element is in. ``closed``:
        the segment has a sub-layer of no thickness.
        """
        out = []
        for l0, l1, r0, r1 in self._zip(Lc, Rc, dl, dr):
            rl0, rl1 = (float(np.interp(x, dl, np.arange(len(dl)))) for x in (l0, l1))
            rr0, rr1 = (float(np.interp(x, dr, np.arange(len(dr)))) for x in (r0, r1))
            if dl[-1] <= 0.0:          # a collapsed column (the trailing-edge tip)
                rl0, rl1 = rr0, rr1
            if dr[-1] <= 0.0:
                rr0, rr1 = rl0, rl1
            row = int(np.clip(np.floor(0.5 * (rl0 + rl1)), 0, len(dl) - 2))
            if closed:
                # a sub-layer of no thickness (a layer that is not at this station, kept
                # for the layered solid's one topology) has coincident row lines: the
                # element is the one of the row its middle depth lies in
                dd, lo, hi = (dl, l0, l1) if dl[-1] > 0.0 else (dr, r0, r1)
                row = int(np.clip(np.searchsorted(dd, 0.5 * (lo + hi), side="right") - 1, 0, len(dd) - 2))
            out.append((l0, l1, r0, r1, rl0, rl1, rr0, rr1, row))
        return out

    def _column_names(self, webs: list[dict], stations: list[float], side: list[int], tip: list[bool],
                      pair: dict[int, tuple[int, bool]]) -> list[Any]:
        """Each loop column's name by what put it there, so one column at two stations has one name.

        A prescribed column is ``("col", k)`` (its index in ``columns``), a run end
        ``("end", web, end of the web)`` at a web's junction and ``("end", run before, run after)``
        elsewhere, a cap end face ``("face", k)`` (``k`` its rank round the loop), a web row line's foot ``("foot",
        web, end, line)``, the trailing-edge tip ``("tip",)`` and the two sides of a split
        corner ``("split", side)``, a tail's columns ``("tail", side, k)``; a paired column on the medial axis ``("pair", name)``
        of its partner's name, and a column of the mesher's own spacing ``("own", k)``.
        Where several sources share a column, the first in this order names it.
        """
        L = self.loop.length
        tol = self.merge
        sources = [(a, name) for a, name, _ in self._sources(webs)]
        names: list[Any] = [None] * len(stations)
        own = 0
        for i, a in enumerate(stations):
            if tip[i]:
                names[i] = ("tip",)
            elif i in self.tail:
                names[i] = ("tail", int(side[i]), sum(1 for j in self.tail if side[j] == side[i] and
                                                      (j < i if side[i] < 0 else j > i)))
            elif side[i]:
                names[i] = ("split", int(side[i]))
            elif i in pair and pair[i][1]:
                continue
            else:
                hit = next((nm for x, nm in sources if abs((x - a + 0.5 * L) % L - 0.5 * L) <= tol), None)
                if hit is None:
                    hit, own = ("own", own), own + 1
                names[i] = hit
        for i, (j, follower) in pair.items():
            if follower:
                names[i] = ("tip",) if i == self._base_middle else ("pair", names[j])
        return names

    def feet_found(self) -> list[tuple[float, Any]]:
        """The web row lines' feet as ``(a, name)``, without building the mesh."""
        found = getattr(self, "sources_found", None)
        if found is None:
            found = [(a, name) for a, name, _ in self._sources(self._webs())]
        return [(float(a), name) for a, name in found if name[0] == "foot"]

    def _sources(self, webs: list[dict]) -> list[tuple[float, Any, Any]]:
        """What puts a column on the loop, as ``(a, name, setter)``, in the order that names a shared column.

        The prescribed columns, the run ends, the cap end faces and the web row lines'
        feet; ``setter(a)`` moves the source (``None`` for a run end, which is the loop's
        own).
        """
        L = self.loop.length
        out: list[tuple[float, Any, Any]] = []

        def column(k: int) -> Any:
            def put(a: float) -> None:
                assert self.columns is not None
                self.columns[k] = float(a)
                bound = self._ghost_ends.get(self.given_names[k]) if self.given_names is not None else None
                if bound is not None:
                    label, part, end = bound
                    rng = list(self.partial[label][part])
                    rng[end] = float(a) % self.loop.length
                    self.partial[label][part] = (rng[0], rng[1])
            return put

        def face(k: int) -> Any:
            def put(a: float) -> None:
                self._faces[k].a = float(a)
                label, part, end = self._face_ranges[k]
                rng = list(self.partial[label][part])
                rng[end] = float(a)
                self.partial[label][part] = (rng[0], rng[1])
            return put

        def foot(end: list, q: int) -> Any:
            def put(a: float) -> None:
                end[q] = float(a)
            return put

        for k, a in enumerate(self.columns or ()):
            given = self.given_names[k] if self.given_names is not None and k < len(self.given_names) else None
            out.append((float(a) % L, given if given is not None else ("col", k), column(k)))
        out += [(float(a) % L, name, None) for a, name in zip(self.loop.a0, self.run_end_names())]
        out += [(float(self._faces[k].a) % L, ("face", r), face(k)) for r, k in enumerate(self._face_order)]
        for w in webs:
            for e, end in enumerate(w["feet"]):
                out += [(float(a) % L, ("foot", w["run"].name, e, w["ids"][q]), foot(end, q))
                        for q, a in enumerate(end)]
        return out

    def run_end_names(self) -> list[Any]:
        """The loop's run ends' names, in the loop's order.

        A run end keeps its name along a blade where a web's start or end changes the
        count of runs: a web's junction is named by the web, any other end by the two
        runs it parts (a bay between webs without its number, which counts the webs).
        """
        runs = self.loop.runs
        at_web = self._junctions()

        def part(name: str) -> str:
            head, sep, tail = name.rpartition(":bay_")
            return head + ":bay" if sep and tail.isdigit() else name

        return [("end", *at_web[k]) if k in at_web else ("end", part(runs[k - 1].name), part(runs[k].name))
                for k in range(len(self.loop.a0))]

    def _on_web_face(self, junction: tuple[str, int] | None, outer: np.ndarray, inner: np.ndarray) -> bool:
        """A cap's end face from ``outer`` to ``inner`` stands on a face of the web that has this junction.

        Under a thick wall a thin web's junction can be nearer to the web's face than the
        polygons' chord error allows for (BG-121); the cap still ends on the face.
        """
        if junction is None:
            return False
        run = next(r for r in self.graph.webs if r.name == junction[0])
        P = np.asarray(run.points, float)[:, :2]
        e = (P[-1] - P[0]) / np.linalg.norm(P[-1] - P[0])
        total = float(sum(getattr(run, "layer_thicknesses_m", ()) or (float(run.thickness),)))
        off = [abs(float((q[0] - P[0, 0]) * -e[1] + (q[1] - P[0, 1]) * e[0])) for q in (outer, inner)]
        return all(abs(x - 0.5 * total) <= _FACE_SNAP * total for x in off)

    def _junctions(self) -> dict[int, tuple[str, int]]:
        """The run ends that are a web's junction with the loop: ``{run end: (web, end of the web)}``.

        A web's mid-line ends on a point of the shell graph that is also a run end of
        the loop; the two are one point, equal to the coincidence tolerance.
        """
        loop = self.loop
        L = loop.length
        out: dict[int, tuple[str, int]] = {}
        for run in self.graph.webs:
            P = np.asarray(run.points, float)[:, :2]
            if len(P) < 2:
                continue
            for e, end_point in enumerate((P[0], P[-1])):
                a_j = float(loop.locate(end_point)[0])
                d = np.abs((np.asarray(loop.a0, float) - a_j + 0.5 * L) % L - 0.5 * L)
                if float(d.min()) <= _COINCIDENT * max(1.0, L):
                    out.setdefault(int(np.argmin(d)), (run.name, e))
        return out

    def _follow_plan(self, webs: list[dict]) -> None:
        """Put the sources of each group of ``merge_plan`` on one column.

        The group's column stands where its first member of the mesher's own geometry
        is (a run end, else a cap end face, else a web row line's foot, else a prescribed
        column); the others move onto it. A face or a foot that moves is a ``clamp``
        event with the distance moved.
        """
        L = self.loop.length
        rank = {"end": 0, "face": 1, "foot": 2}
        found = {name: (a, put) for a, name, put in self._sources(webs)}
        for group in self.merge_plan or ():
            here = [n for n in group if n in found]
            if len(here) < 2:
                continue
            lead = min(here, key=lambda n: rank.get(n[0], 3))
            a_lead = found[lead][0]
            for n in here:
                a, put = found[n]
                moved = abs((a - a_lead + 0.5 * L) % L - 0.5 * L)
                if n == lead or put is None or moved <= 0.0:
                    continue
                if n[0] in ("face", "foot"):
                    emit_event("clamp", "mesh.solid.section", "column moved onto its group's column (merge plan)",
                               source=repr(n), onto=repr(lead), moved_m=float(moved))
                put(a_lead)

    def _scale_at(self, a: float, i: int) -> float:
        """The depth scale of the half column at ``a`` in segment ``i``: the medial depth over the stack in the wedge."""
        M = len(self.stations)
        if not self.wedge_pairs or (self.scale[i] >= 1.0 and self.scale[(i + 1) % M] >= 1.0):
            return 1.0
        return self._medial_scale(a)

    def _zip(self, Lc: list[float], Rc: list[float], dl: np.ndarray, dr: np.ndarray
             ) -> list[tuple[float, float, float, float]]:
        """Pair the depths on two columns into strip elements ``(l0, l1, r0, r1)``.

        Where both columns carry the same row lines it gives quadrilaterals; an extra
        depth on one column makes a triangle (``r0 == r1`` or ``l0 == l1``). Depths are
        matched by their fraction of the segment's own stack, counted over its distinct
        row lines.
        """
        def fractions(c: list[float], d: np.ndarray) -> np.ndarray:
            # by the stack's distinct row lines: two that are one line (a sub-layer of no
            # thickness) have one fraction, whichever side of it round-off puts a depth
            # (BG-122: with the repeat left in, the two columns could take different ones)
            keep = np.concatenate([[True], np.diff(d) > _SUM_ROUNDOFF * float(d[-1])])
            return np.interp(c, d[keep], np.linspace(0.0, 1.0, int(keep.sum())))

        fl = fractions(Lc, dl) if dl[-1] > 0 else np.zeros(len(Lc))
        fr = fractions(Rc, dr) if dr[-1] > 0 else np.zeros(len(Rc))
        if dl[-1] <= 0.0:
            Lc = [Lc[0]]
            fl = np.array([0.0])
        if dr[-1] <= 0.0:
            Rc = [Rc[0]]
            fr = np.array([0.0])
        out = []
        i = j = 0
        while i < len(Lc) - 1 or j < len(Rc) - 1:
            if i < len(Lc) - 1 and j < len(Rc) - 1 and abs(fl[i + 1] - fr[j + 1]) <= _COINCIDENT:
                out.append((Lc[i], Lc[i + 1], Rc[j], Rc[j + 1]))
                i += 1
                j += 1
            elif j >= len(Rc) - 1 or (i < len(Lc) - 1 and fl[i + 1] < fr[j + 1]):
                out.append((Lc[i], Lc[i + 1], Rc[j], Rc[j]))
                i += 1
            else:
                out.append((Lc[i], Lc[i], Rc[j], Rc[j + 1]))
                j += 1
        return out

    # --------------------------------------------------------------- stations
    def _stations(self, fixed: list[float], no_fill: list[tuple[float, float]]) -> list[float]:
        L = self.loop.length
        tol = self.merge
        fx = sorted(float(a) % L for a in fixed)
        merged: list[float] = []
        for a in fx:
            if not merged or a - merged[-1] > tol:
                merged.append(a)
        if len(merged) > 1 and L - merged[-1] + merged[0] <= tol:
            merged.pop()
        out: list[float] = []
        for i, a in enumerate(merged):
            b = merged[(i + 1) % len(merged)]
            span = (b - a) % L or L
            out.append(a)
            if any(abs((x - a + 0.5 * L) % L - 0.5 * L) <= tol and abs((y - b + 0.5 * L) % L - 0.5 * L) <= tol
                   for x, y in no_fill):
                continue
            if self.columns is not None:
                continue  # prescribed columns: no columns of the mesher's own spacing
            # a column is square to the wall and a cap's end face need not be: under a thick cap
            # the columns begin where the face leaning over them has reached the cap's inner side
            lean_a, lean_b = self._lean(a, +1), self._lean(b, -1)
            free = span - lean_a - lean_b
            if free <= 0.0:
                continue
            n = max(1, int(np.ceil(free / self.h - _COINCIDENT)))
            out += [(a + lean_a + free * q / n) % L for q in range(1, n)]
        return out

    def _lean(self, a: float, way: int) -> float:
        """How far a cap's end face at ``a`` leans over the wall beside it, along ``a`` (``way`` 1) or against it (-1)."""
        L = self.loop.length
        over = [way * ((f.a_inner - f.a + 0.5 * L) % L - 0.5 * L) for f in self._ends()
                if abs((f.a - a + 0.5 * L) % L - 0.5 * L) <= self.merge]
        # and none between a tight bend's inner corner and its run end, where the normals cross (BG-249)
        near = [b.ahead if way > 0 else b.back for b in self.loop.bends if abs((b.a - a + 0.5 * L) % L - 0.5 * L) <= self.merge]
        return max([0.0, *near, *(x for x in over if x > self.merge)])

    def _wedge(self, stations: list[float]) -> tuple[list[float], list[int], list[float], list[bool],
                                                       dict[int, tuple[int, bool]]]:
        """Pair the stations where the section is thinner than two stacks (the trailing-edge wedge).

        Returns the stations, each column's side (0, or -1/+1 for the two normals of a
        split corner), its depth scale (1, or the medial depth over the stack depth; 0 at
        the tip), whether it is the tip, and ``{station: (partner, follower)}`` where a
        follower's medial node is its partner's.

        At a pinched trailing edge the loop's corner is the tip of the outer mould line:
        its column has no length. Where a trailing-edge bond continues the loop (decision
        0030's medial trailing edge) the corner lies inside the material, so it is split
        into the two runs' own normal columns, which meet on the medial axis, and the tip
        of the outer mould line beyond them, which closes the bond. Where the tip of a
        pinched edge is more than an element past the loop's corner, the tail between them
        has columns of its own (``_tail_columns``).
        """
        loop = self.loop
        L = loop.length

        def stack_depth(a: float, sd: int = 0) -> float:
            k = loop.run_index(a, sd)
            return float(sum(lay.thickness for lay in self.present(k, a)))

        def gap(a: float, sd: int = 0) -> tuple[float, np.ndarray, np.ndarray]:
            P, ray, c = loop.column(a, sd)
            g = loop.gauge_at(a, sd)
            o = P + 0.5 * g / c * ray
            hits = _ray_hits(o + g * ray, -ray, self.oA, self.oB) - g
            hits = hits[hits > 0.25 * g]
            return (float(hits[0]) if hits.size else np.inf), o, ray

        def medial(a: float, sd: int = 0, enough: float = np.inf) -> tuple[float, np.ndarray, np.ndarray]:
            gp, o, ray = gap(a, sd)
            if not np.isfinite(gp):
                return np.inf, o, ray
            return _medial_depth(o, -ray, self.oA, self.oB, gp, enough), o, ray

        def facing(a: float) -> bool:
            """Whether the medial disc at ``a`` touches a wall across from it, not the other side of a corner."""
            m, o, ray = medial(a)
            X = o - m * ray
            E = self.oB - self.oA
            L2 = np.maximum(np.einsum("ij,ij->i", E, E), _TINY)
            u = np.clip(np.einsum("ij,ij->i", X - self.oA, E) / L2, 0.0, 1.0)
            r = self.oA + u[:, None] * E - X
            d = np.linalg.norm(r, axis=1)
            touch = d <= m * (1.0 + _FACE_SNAP)
            return bool(np.any(r[touch] @ ray <= np.cos(_FACING) * d[touch]))

        discs: dict[tuple[float, int], tuple[float, np.ndarray, np.ndarray]] = {}
        known: dict[tuple[float, int], float] = {}

        def leaving(a: float, sd: int = 0) -> float:
            """The depth the column at ``a`` stops at: where it leaves its own wall's ground, or its medial depth."""
            key = (float(a), sd)
            if key not in known:
                stack = stack_depth(a, sd)
                if key not in discs:
                    discs[key] = medial(a, sd, enough=stack)
                m, o, ray = discs[key]
                if self.by_layer and m < stack * (1.0 - _COINCIDENT):
                    m = leaving_depth(o, -ray, m, stack, self.oA, self.oB, lambda q: stack_depth(float(loop.locate(q)[0])),
                                      self._wall_segments())
                known[key] = m
            return known[key]

        def beside(a: float, sd: int = 0) -> tuple[float, float]:
            """The depths the wall stops at just before and just after ``a``: two where a layer of either wall ends."""
            m, o, ray = medial(a, sd)
            if not np.isfinite(m):
                return np.inf, np.inf
            out = []
            for way in (-1, 1):
                p = a if sd else a + way * self.merge
                own = stack_depth(p, sd)
                out.append(m if m >= own else leaving_depth(
                    o, -ray, m, own, self.oA, self.oB,
                    lambda q, way=way: stack_depth(float(loop.locate(q)[0]) - way * self.merge), self._wall_segments()))  # type: ignore[misc]
            return out[0], out[1]

        def scale_of(a: float, sd: int = 0) -> float:
            return min(1.0, leaving(a, sd) / max(stack_depth(a, sd), _TINY))

        self._medial_scale, self._leaving = scale_of, leaving
        self.wedge_pairs, self._base_middle = False, None
        flat = [0] * len(stations)
        samples = np.linspace(0.0, L, 1024, endpoint=False)
        # the medial depth is never more than the gap: screen on the gap first
        thin = np.zeros(len(samples), bool)
        self.by_layer = False
        for q, a_q in enumerate(samples):
            sd = stack_depth(a_q)
            if gap(a_q)[0] < 4.0 * sd:
                thin[q] = leaving(a_q) < sd * (1 - _SOLVE)
        # a short, wide wedge shows in no sample: the corners the section is thin beside are asked too
        beside_corners = [(a + side * 4.0 * loop.tol) % L for a in loop.corners() for side in (-1, 1)]
        if self.columns is None and self._layered(
                [*samples[thin], *(a for a in beside_corners if gap(a)[0] < 4.0 * stack_depth(a))]):
            self.by_layer = True
            known.clear()
            for q in np.flatnonzero(thin).tolist():
                thin[q] = leaving(samples[q]) < stack_depth(samples[q]) * (1 - _SOLVE)
        # the medial axis runs into every corner of the outline, so a wall beside a square corner
        # is less deep than its stack there without being thin: a stretch where no two walls
        # face each other is the corner's, whose column is the mitre of its two walls
        for zone in _circular_runs(thin):
            if not any(facing(samples[q]) for q in zone):
                thin[zone] = False
        zones = _circular_runs(thin)
        for one, two in zip(zones, zones[1:] + zones[:1]):
            # two stretches less than a wall apart are the two sides of one: the samples at the
            # corner between them look along the other wall
            between = [q % len(thin) for q in range(one[-1] + 1, one[-1] + 1 + (two[0] - one[-1] - 1) % len(thin))]
            # so are two with a slit between them, which a layer that ends leaves, or the outline's base
            deep = max(stack_depth(samples[q]) for q in (*one, *two))
            if one is not two and (len(between) * L / len(samples) <= deep or (self.by_layer and (
                    all(medial(samples[q])[0] < deep for q in between)))):
                thin[between] = True
        for fan in loop.fans:       # a bend's columns end on its corner: they are cut short there, and the wall is not thin
            thin &= [not fan.holds(q, L) for q in samples]

        def edge(a_in: float, a_out: float) -> float:
            """The station where the medial depth meets the stack depth, between a thin and a thick point."""
            for _ in range(60):
                m = (a_in + ((a_out - a_in + 0.5 * L) % L - 0.5 * L) / 2.0) % L
                if leaving(m) < stack_depth(m) * (1 - _COINCIDENT):
                    a_in = m
                else:
                    a_out = m
            return a_in

        split = any(r.kind == "trailing_edge_bond" for r in self.graph.branches)
        step = L / len(samples)
        zone = _circular_runs(thin)[0] if thin.any() else []
        if len(zone) < int(thin.sum()):
            raise ValueError("section_solid_mesh: the section is thinner than two wall stacks in more than one "
                             "place; only the trailing-edge wedge is meshed")
        corners: list[float] = []
        past = False
        if zone:
            lo_s, hi_s = float(samples[zone[0]]), float(samples[zone[-1]])
            corners = [a for a in loop.corners() if (a - lo_s + step) % L <= (hi_s - lo_s) % L + 2 * step]
            if not corners and self.by_layer:
                # the walls that close can end in a slit before the corner, where a layer of theirs ends
                deep = max(stack_depth(samples[q]) for q in zone)
                corners = [a for a in loop.corners() if all(
                    medial(samples[q % len(samples)])[0] < deep for q in (
                        range(zone[-1], zone[-1] + 1 + int((a - hi_s) % L / step)) if (a - hi_s) % L < (lo_s - a) % L else
                        range(zone[0] - int((lo_s - a) % L / step), zone[0] + 1)))]
                past = bool(corners)
        found = None
        if not corners:
            # a short, wide wedge shows in no sample, or not as two walls that face each other: it
            # is still a wedge if the outline ends in a base that the two walls close before (BG-251)
            found = self._wedge_from_outline(stack_depth, leaving, edge) if self.columns is None else None
            if found is not None and any(f.holds(found[1][1], L, self.merge) for f in loop.fans):
                self._base = found = None
            if found is None and not zone:
                return stations, flat, [1.0] * len(stations), [False] * len(stations), {}
            if found is None:
                raise ValueError("section_solid_mesh: the thin zone holds no corner of the loop")
            self._base, (a_s, tip, a_p) = found
        else:
            # the zone: the contiguous run of thin samples (wrapping); its tip a corner of the loop
            tip = min(corners, key=lambda a: medial(a)[0])
            if self.columns is None:
                self._base = self._base_face(tip, max(stack_depth(tip, -1), stack_depth(tip, +1)))
            a_s = edge(lo_s, lo_s - step)
            a_p = edge(hi_s, hi_s + step)
            if past and (tip - hi_s) % L < (lo_s - tip) % L:
                a_p = tip
            elif past:
                a_s = tip
        base = self._base
        known.clear()               # the depths read so far did not know of the base

        def before_base(a: float, sd: int = 0) -> bool:
            """Whether the column at ``a`` meets the medial axis before it forks to the base's corners."""
            if base is None:
                return True
            m, o, ray = medial(a, sd)
            room = base.touch - base.centre
            return bool(float((base.centre - (o - m * ray)) @ room) > 0.5 * float(room @ room))

        def across(a: float, window: tuple[float, float]) -> float:
            """The position on the other side whose column meets the one at ``a`` on the medial axis."""
            m, o, ray = medial(a)
            return float(loop.locate(o - m * ray, window=window)[0])

        if base is not None and found is None:
            # the wedge is the outline's: it runs from where each side of the base first has a
            # whole wall to itself. The loop's own thin stretch need not: a base's mid-line is
            # a short edge of the loop that the samples above can miss
            # where the loop runs along the base and the last disc on it is wider than a wall, a
            # hollow reaches the base and there is no wedge, however thin the samples are across it
            wide = float(np.linalg.norm(base.touch - base.centre)) > max(stack_depth(tip, -1), stack_depth(tip, 1)) + self.merge
            ends = None if loop.on_base and wide else self._base_wedge(base, tip, stack_depth, leaving, edge)
            if ends is None:
                base = self._base = None          # the hollow reaches the base: a wall of its own
                if loop.on_base:
                    # and that wall is the loop's: its two ends are mitres of whole walls, and the
                    # samples were thin only across it (BG-251)
                    return stations, flat, [1.0] * len(stations), [False] * len(stations), {}
            else:
                if self.by_layer and (a_p - a_s) % L < 0.5 * L:
                    # behind a slit the walls can close again, further from the base
                    first, at, final = ends
                    ends = (max(first, a_s, key=lambda a: (at - a) % L), at, max(final, a_p, key=lambda a: (a - at) % L))
                a_s, tip, a_p = ends
        if self.by_layer:
            # a wall that is whole up to the corner has its last thin place just past it
            room = max(stack_depth(tip, -1), stack_depth(tip, 1)) + step
            a_s = tip if (a_s - tip) % L < room else a_s
            a_p = tip if (tip - a_p) % L < room else a_p
        if self.by_layer and (tip - a_s) % L + (a_p - tip) % L > 0.5 * L:
            raise ValueError("section_solid_mesh: the walls are thicker than the section over more than half of its outline, "
                             f"from {(tip - a_s) % L:.4g} m before the trailing edge to {(a_p - tip) % L:.4g} m after it; only a "
                             "trailing-edge wedge is closed. Give the section thinner walls there")
        a_s, a_p = self._wedge_ends(a_s, tip, a_p, step, across)
        s_span = (tip - a_s) % L
        n = max(1, int(np.ceil(s_span / self.h - _COINCIDENT)))
        s_st = [(a_s + s_span * q / n) % L for q in range(n)]
        if self.columns is not None:
            # prescribed columns: the suction side keeps them, the pressure side pairs
            inside = sorted({a % L for a in self.columns
                             if self.merge < (a - a_s) % L < s_span - self.merge},
                            key=lambda a: (a - a_s) % L)
            s_st = [a_s % L, *inside]
        s_st, partner = self._wedge_columns(s_st, a_s, tip, a_p, step, across)
        # behind the fork of the medial axis the columns are the base's own (its two corners')
        kept = [q for q, a in enumerate(s_st) if q == 0 or before_base(a)]
        s_st, partner = [s_st[q] for q in kept], [partner[q] for q in kept]
        alone: list[float] = []
        if self.by_layer and min((tip - a_s) % L, (a_p - tip) % L) <= self.merge:
            # one wall is whole up to the corner: the other's columns there face none
            between_them = [*self._layer_ends(a_s, tip), *self._layer_ends(tip, a_p)]
            alone = [a for a in (a_s, *between_them, a_p) if min((a - tip) % L, (tip - a) % L) > self.merge]
            s_st, partner = [], []
        self._wedge_start = (self.column_point(a_s, 0.0), self.column_point(a_p, 0.0))
        entries: list[list[Any]] = []     # [a, side, scale, tip, partner entry or None, follower]
        for a_old in [*stations, *self._open_columns]:
            if not ((a_old - a_s) % L <= (a_p - a_s) % L + _SUM_ROUNDOFF):
                entries.append([float(a_old), 0, self._open_scale(float(a_old)), False, None, False])
        entries += [[a, 0, scale_of(a), False, None, False] for a in alone]
        for a, ap in zip(s_st, partner):
            es: list[Any] = [a, 0, scale_of(a), False, None, False]
            ep: list[Any] = [ap, 0, scale_of(ap), False, es, True]
            es[4] = ep
            entries += [es, ep]
        if split and (base is None or (before_base(tip, -1) and before_base(tip, +1))):
            es = [tip, -1, scale_of(tip, -1), False, None, False]
            ep = [tip, +1, scale_of(tip, +1), False, es, True]
            es[4] = ep
            entries += [es, [tip, 0, 0.0, True, None, False], ep]
        else:
            # a blunt base closed layer by layer has a column between its two halves, as deep as the others there
            middle = self.by_layer and base is not None
            entries.append([tip, 0, 0.0, not middle, None, False])
        rank = {id(e): float(e[1]) for e in entries}
        last = entries[-1]
        tail: list[tuple[list[Any], np.ndarray, np.ndarray]] = []
        stops: dict[int, float] = {}
        # with a bond the skins end on their own columns at the corner, and the tail's follow
        columns = [] if self.columns is not None else self._tail_columns(tip, first=1 if split else 0)
        for q, (mid, outs) in enumerate(columns):
            pair_of: list[Any] = [None, None]
            half = true_depth(mid, self.oA, self.oB)[0]
            inner = [mid, mid]
            if self.by_layer and mid is not getattr(base, "centre", None):
                # a wall that has run out of layers before the middle has the other on its inner face, or a slit
                short = [stack_depth(tip, sd) < half - self.merge for sd in (-1, 1)]
                if stack_depth(tip, -1) + stack_depth(tip, 1) < 2.0 * half - self.merge:
                    inner = [outs[w] + stack_depth(tip, sd) / half * (mid - outs[w]) for w, sd in enumerate((-1, 1))]
                elif any(short):
                    w = short.index(True)
                    inner = [outs[w] + stack_depth(tip, (-1, 1)[w]) / half * (mid - outs[w])] * 2
            for w, sd in enumerate((-1, 1)):
                deep = float(np.linalg.norm(outs[w] - inner[w]))
                if self.by_layer:
                    # the chord leans on the wall: its depths are as its half's
                    deep *= half / max(float(np.linalg.norm(outs[w] - 0.5 * (outs[0] + outs[1]))), _TINY) \
                        if mid is not getattr(base, "centre", None) else half / max(deep, _TINY)
                sc = deep / max(stack_depth(tip, sd), _TINY)
                pair_of[w] = [tip, sd, min(1.0, sc), False, None, sd > 0]
                # between the tip and the column on the run's own end normal (a split corner's)
                rank[id(pair_of[w])] = sd * (1.0 - (q + 1.0) / (len(columns) + 1.0))
                stops[id(pair_of[w])] = deep
                tail.append((pair_of[w], outs[w], inner[w]))
            pair_of[0][4], pair_of[1][4] = pair_of[1], pair_of[0]
            entries += pair_of
        if self.by_layer and base is not None and not last[1] and not last[3]:
            last[4:] = pair_of[0], True
            stops[id(last)] = true_depth(base.centre, self.oA, self.oB)[0]
            last[2] = stops[id(last)] / max(stack_depth(tip, -1), _TINY)
            tail.append((last, base.touch, base.centre))
        entries.sort(key=lambda e: (e[0], rank[id(e)]))
        index = {id(e): i for i, e in enumerate(entries)}
        self.tail = {index[id(e)]: (out, mid) for e, out, mid in tail}
        self._base_columns = {index[id(e)] for e, _out, _mid in tail if _mid is base.centre} if base is not None else set()
        self._apart = {i for i, (_out, mid) in self.tail.items() if self.by_layer and not any(
            q != i and np.linalg.norm(mid - other) <= self.merge for q, (_o, other) in self.tail.items())}
        self._base_middle = index[id(last)] if id(last) in index and index[id(last)] in self.tail and last[1] == 0 else None
        self._stops = [(stops[id(e)],) * 2 if id(e) in stops else (0.0, 0.0) if e[3] else (np.inf, np.inf)
                       if e[4] is None and e[2] >= 1.0 else beside(e[0], e[1]) for e in entries]
        #: the wedge's columns that meet one across on the medial axis, with their feet, directions and depths there
        self._facing = {}
        for i, e in enumerate(entries):
            if self.by_layer and e[4] is not None and i not in self.tail:
                m, o, ray = medial(e[0], e[1])
                self._facing[i] = (o, -ray, m)
        pair = {}
        for i, e in enumerate(entries):
            if e[4] is not None:
                pair[i] = (index[id(e[4])], e[5])
        self.wedge_pairs = True
        self.wedge = (a_s, tip, a_p)
        return ([e[0] for e in entries], [e[1] for e in entries], [e[2] for e in entries],
                [e[3] for e in entries], pair)

    def _layered(self, places: Sequence[float]) -> bool:
        """Whether the walls at ``places`` have more than one layer, or the two sides not one thickness.

        One layer pressed to fit is the same material in the same place, so its mesh is left as it is.
        """
        walls = [(self.loop.runs[k].kind, [lay.thickness for lay in self.present(k, a) if lay.thickness > 0.0])
                 for a in places for k in (self.loop.run_index(a),)]
        sides = [sum(w) for kind, w in walls if kind != "trailing_edge_closure"]
        return any(len(w) > 1 for _, w in walls) or bool(sides) and max(sides) - min(sides) > self.merge

    def _wedge_ends(self, a_s: float, tip: float, a_p: float, step: float, across: Any) -> tuple[float, float]:
        """The wedge's start on each side (the two sides have one stack thickness: as found)."""
        if self.by_layer:
            # the thicker wall is cut first, on the other's inner face: the two are paired from there
            L = self.loop.length
            reach = max((tip - a_s) % L, (a_p - tip) % L) + 2.0 * step

            def past(a: float) -> float:
                """How far after the corner ``a`` is; negative before it."""
                return (a - tip + 0.5 * L) % L - 0.5 * L

            there = tip if abs(past(a_s)) <= self.merge else across(a_s, (tip, (tip + reach) % L))
            back = tip if abs(past(a_p)) <= self.merge else across(a_p, ((tip - reach) % L, tip))
            if past(there) > past(a_p) + self.merge:
                return a_s, there
            if past(back) < past(a_s) - self.merge:
                return back, a_p
        return a_s, a_p

    def _wall_segments(self) -> np.ndarray | None:
        """The outline's segments that are not on the blunt base the wedge ends on; ``None`` where it ends on none."""
        base = self._base
        if base is None:
            return None
        along = base.second - base.first
        along = along / float(np.linalg.norm(along))
        off = np.abs(np.stack([(P - base.first) @ np.array([-along[1], along[0]]) for P in (self.oA, self.oB)]))
        return np.asarray(np.any(off > self.merge, axis=0))

    def _shared_places(self, pair: dict[int, tuple[int, bool]], col_depths: list[np.ndarray], named: list[np.ndarray]
                       ) -> dict[tuple[int, float], tuple[int, float]]:
        """The wedge's nodes that stand on another column: ``(column, depth)`` to the ``(column, depth)`` they are.

        Two columns that meet on the medial axis are one line (:class:`FacingColumns`). Each
        column also takes the other's nodes that lie on the part of the line it fills.
        """
        out: dict[tuple[int, float], tuple[int, float]] = {}
        for i, (j, follower) in pair.items():
            if not follower or i not in self._facing or j not in self._facing:
                continue
            line = FacingColumns(self._facing[j], self._facing[i], self.oA, self.oB, self._wall_segments())
            cols = (j, i)
            places: list[dict[float, float]] = [{float(d): line.place(w, float(d)) for d in col_depths[q]} for w, q in enumerate(cols)]
            known: list[float] = []
            for w in (0, 1):
                for d, c in places[w].items():
                    near = min(known, key=lambda v: abs(v - c), default=np.inf)
                    if abs(near - c) > self.merge:
                        known.append(c)
                    else:
                        places[w][d] = near
            reach = max(places[0].values()), min(places[1].values())
            for w, q in enumerate(cols):
                more = {round(line.depth(w, c), 15): c for c in places[1 - w].values() if c not in places[w].values()
                        and (c < reach[0] if w == 0 else c > reach[1])}
                if more:
                    places[w].update(more)
                    col_depths[q] = np.union1d(col_depths[q], list(more))
                    named[q] = np.sort(np.append(named[q], list(more)))
                for d, c in places[w].items():
                    v = 0 if c <= line.middle + self.merge else 1
                    out[q, round(d, 15)] = cols[v], round(line.depth(v, c), 15)
        return out

    def _layer_ends(self, lo: float, hi: float) -> list[float]:
        """The loop positions from ``lo`` to ``hi`` in the wedge where a layer of the wall ends, and its own columns."""
        L = self.loop.length

        def lines(a: float) -> np.ndarray:
            k = self.loop.run_index(a)
            return self.depths(k, a, self.present(k, a))

        breaks = [b for b in self._breaks() if self.merge < (b - lo) % L < (hi - lo) % L - self.merge]
        return [*breaks, *interface_columns(lo, hi, L, self.h, self.merge, breaks, self._leaving, lines)]

    def _paired_columns(self, a_s: float, tip: float, a_p: float, step: float, across: Any, first: Sequence[float],
                        second: Sequence[float]) -> tuple[list[float], list[float]]:
        """The wedge's columns on the first side, one on each of ``first`` and of ``second`` (the other side's), and partners."""
        L = self.loop.length
        partner: dict[float, float] = {}
        fixed = [a_s]
        for a in first:
            if all(abs((a - q + 0.5 * L) % L - 0.5 * L) > self.merge for q in (*fixed, tip)):
                fixed.append(a)
        for b in second:
            a = across(b, ((a_s - step) % L, tip))
            if not -self.merge <= (a - a_s + 0.5 * L) % L - 0.5 * L < (tip - a_s) % L - self.merge:
                continue            # behind the fork of a blunt base's medial axis, where nothing is across
            at = next((q for q in fixed if abs((a - q + 0.5 * L) % L - 0.5 * L) <= self.merge), None)
            if at is None:
                at = a
                fixed.append(a)
            partner[at] = b
        fixed.sort(key=lambda a: (a - a_s) % L)
        columns = []
        for a, b in zip(fixed, [*fixed[1:], tip]):
            span = (b - a) % L
            n = max(1, int(np.ceil(span / self.h - _COINCIDENT)))
            columns += [a, *((a + span * q / n) % L for q in range(1, n))]
        window = (tip, (a_p + step) % L)
        return columns, [partner[a] if a in partner else across(a, window) for a in columns]

    def _wedge_columns(self, s_st: list[float], a_s: float, tip: float, a_p: float, step: float, across: Any
                       ) -> tuple[list[float], list[float]]:
        """The wedge's columns on the first side and each one's partner on the other."""
        if self.by_layer:
            return self._paired_columns(a_s, tip, a_p, step, across, self._layer_ends(a_s, tip), self._layer_ends(tip, a_p))
        return s_st, [across(a, (tip, (a_p + step) % self.loop.length)) for a in s_st]

    def _open_scale(self, a: float) -> float:
        """The depth scale of a column outside the wedge."""
        return 1.0

    def _tail_columns(self, a: float, first: int = 0) -> list[tuple[np.ndarray, tuple[np.ndarray, np.ndarray]]]:
        """The columns between the loop's corner at ``a`` and a pinched tip more than an element past it.

        The loop's mid-lines meet where the section is one gauge thick; what is behind has
        no loop station. Each column crosses the line from the corner to the tip at right
        angles, from the outline on one side to the outline on the other. Returns its
        middle and its two outer points, on the side before the corner and after it.
        """
        P = self.loop.column(a)[0]
        base = self._base
        # a bond's tail has no wall of its own to size it: its columns stand a skin's stack apart
        # at most, so that its two sides follow a cusped outline (BG-250)
        size = self.h
        if first:
            k = self.loop.run_index(a, -1)
            size = min(size, float(sum(lay.thickness for lay in self.present(k, a))))
        out: list[tuple[np.ndarray, tuple[np.ndarray, np.ndarray]]] = []
        if base is None:
            axis = self._tip_point(a) - P
            length = float(np.linalg.norm(axis))
            if length <= size and (first or not self.by_layer or length <= self.merge):
                return []
            axis /= length
            across = np.array([-axis[1], axis[0]])
            if float(across @ self.loop.outward(self.loop.at(a, -1)[1])[0]) < 0.0:
                across = -across
        else:
            # a blunt base: the columns go as far as the fork of the medial axis, and the last
            # two are the base's own, from its corners to the fork
            # along the line from the corner to the fork: a cusped tail droops off the base's own axis
            axis = base.centre - P
            length = float(np.linalg.norm(axis))
            axis = axis / length if length > 0.0 else base.touch - base.centre
            across = np.array([-axis[1], axis[0]])
            if float(across @ (self._wedge_start[0] - self._wedge_start[1])) < 0.0:
                across = -across
        n = int(np.ceil(length / size - _COINCIDENT)) if length > size else 0
        places = [length * q / n for q in range(first, n)]
        if self.by_layer and base is not None and float(axis @ (base.touch - base.centre)) <= 0.0:
            places = []             # the loop runs along the base: the fork is ahead of its corner, not behind it
        elif self.by_layer and not first and length > self.merge:
            places = self._tail_places(a, places, length, lambda s: true_depth(P + s * axis, self.oA, self.oB)[0])
        for s in places:
            C = P + s * axis
            if first:
                # a cusped tail droops off the line from the corner to its tip: the column is the
                # outline's first two crossings of the line across it, seen from outside the tail
                reach = 2.0 * size
                hits = _ray_hits(C + reach * across, -across, self.oA, self.oB)
                hits = hits[hits <= 2.0 * reach]
                if hits.size < 2 or float(hits[1] - hits[0]) <= self.merge:
                    continue
                ends = (C + (reach - float(hits[0])) * across, C + (reach - float(hits[1])) * across)
                out.append((0.5 * (ends[0] + ends[1]), ends))
                continue
            before, after = (_ray_hits(C, d, self.oA, self.oB) for d in (across, -across))
            if not before.size or not after.size:
                out = []
                break
            ends = (C + float(before[0]) * across, C - float(after[0]) * across)
            out.append((0.5 * (ends[0] + ends[1]), ends))
        if base is not None:
            first_before = float((base.first - base.second) @ across) > 0.0
            out.append((base.centre, (base.first, base.second) if first_before else (base.second, base.first)))
        return out

    def _tail_places(self, a: float, places: Sequence[float], length: float, depth: Callable[[float], float]) -> list[float]:
        """The tail's columns: one where each layer ends past the loop's corner, and the mesher's own spacing between."""
        lines = []
        for side in (-1, 1):
            k = self.loop.run_index(a, side)
            at = (a + 4.0 * side * self.loop.tol) % self.loop.length
            lines.append(self.depths(k, at, self.present(k, at))[1:].tolist())
        # past the other wall's inner face a wall is as deep as the tail less that wall's stack
        ends = [s for own, other in (lines, lines[::-1])
                for s in tail_events(depth, [n if n <= other[-1] else 0.5 * (n + other[-1]) for n in own], length, self.merge)]
        fixed = [0.0]
        for s in sorted(ends):
            if self.merge < s - fixed[-1] and length - s > self.merge:
                fixed.append(s)
        out: list[float] = []
        for s0, s1 in zip(fixed, [*fixed[1:], length]):
            n = max(1, int(np.ceil((s1 - s0) / self.h - _COINCIDENT)))
            out += [s0 + (s1 - s0) * q / n for q in range(n)]
        uneven = abs(lines[0][-1] - lines[1][-1]) > self.merge      # the contact line turns at the corner
        return out if ends or places or uneven else []

    def _base_wedge(self, base: BaseFace, tip: float, stack_depth: Any, leaving: Any, edge: Any
                    ) -> tuple[float, float, float] | None:
        """``(start, tip, end)`` of the wedge that ends on the blunt base, or ``None`` where a side has a whole wall there."""
        reach = _BASE_REACH * max(stack_depth(tip, -1), stack_depth(tip, +1))

        def thin(a: float) -> bool:
            return bool(leaving(a) < stack_depth(a) * (1 - _COINCIDENT))

        # with one stack on both sides, a corner where one side is whole is the mitre of two whole walls
        uneven = self.by_layer and abs(stack_depth(tip, -1) - stack_depth(tip, +1)) > self.merge
        return wedge_on_base(self.loop, base, tip, reach, self.merge, stack_depth, thin, edge, either=uneven)

    def _wedge_from_outline(self, stack_depth: Any, leaving: Any, edge: Any
                            ) -> tuple[BaseFace, tuple[float, float, float]] | None:
        """The base the outline ends in beside a run end of the loop, with the wedge on it, if the walls close before one."""
        loop = self.loop
        for c in (float(a) for a in loop.a0):
            stack = max(stack_depth(c, -1), stack_depth(c, +1))
            base = self._base_face(c, stack)
            if base is None or float(np.linalg.norm(base.touch - loop.column(c)[0])) > _BASE_REACH * stack:
                continue
            # where the last disc on the base is wider than a wall, a hollow reaches the base: no wedge
            if float(np.linalg.norm(base.touch - base.centre)) > stack + self.merge:
                continue
            ends = self._base_wedge(base, c, stack_depth, leaving, edge)
            if ends is not None:
                return base, ends
        return None

    def _base_run(self, column: int) -> int | None:
        """The loop run whose region holds the triangle between a blunt base and its column ``column``, if one does.

        The base is the outline's, and the section's own regions say whose it is: where a
        run's mid-line turns into the base the whole base is that run's, and a bond that
        the two skins close before the base has none of it. The layers can be deeper than the
        section's own wall is: then the region just inside the base says it.
        """
        base = self._base
        if base is None or column not in self.tail:
            return None
        held = self._run_at((self.tail[column][0] + base.centre + base.touch) / 3.0)
        if held is None and self.by_layer:
            half = 0.5 * (self.tail[column][0] + base.touch)
            depth = 0.25 * float(np.min(self.loop.gauge))
            inward = (base.centre - base.touch) / float(np.linalg.norm(base.centre - base.touch))
            held = self._run_at(half + depth * inward)
        return held

    def _run_at(self, inside: np.ndarray) -> int | None:
        """The loop run whose region of the section holds the point ``inside``, or ``None``."""
        by_name = {r.name: q for q, r in enumerate(self.loop.runs)}
        for region in self.regions:
            if region.name in by_name and _in_geom(region.polygon, inside):
                return by_name[region.name]
        return None

    def _base_face(self, a: float, stack: float) -> BaseFace | None:
        """The blunt base the wedge whose tip is the loop's corner at ``a`` ends on, or ``None`` (a sharp edge)."""
        P, ray, _ = self.loop.column(a)

        def depth(o: np.ndarray, d: np.ndarray) -> float:
            hits = _ray_hits(o, d, self.oA, self.oB)
            hits = hits[hits > _MERGE * stack]
            # beside a base the two sides are its neighbours: only edges along the base are its own (BG-251)
            E = self.oB - self.oA
            own = np.abs(E @ d) < np.sin(_CORNER_TURN) * np.linalg.norm(E, axis=1)
            return _medial_depth(o, d, self.oA, self.oB, float(hits[0]), own=own) if hits.size else np.inf

        # the outline's own end: past the loop's corner by many stacks on a cusped edge
        far = np.array(self.outer_ring[int(np.argmax((self.outer_ring - P) @ ray))])
        return base_face(self.outer_ring, far, ray, _BASE_REACH * stack, _CORNER_TURN, _MERGE * stack, depth)

    # --------------------------------------------------------------- webs
    def _inner_face(self, a: float, side: int) -> np.ndarray:
        """The loop's innermost face at ``a``; at a face column ``side`` picks the shallow (-1) or deep (+1) side."""
        k = self.loop.run_index(a)
        lay = self.present(k, a)
        face = self.face_at(a)
        if face is not None and side < 0:
            return self.column_point(a, face.depth)
        d = float(sum(x.thickness for x in lay))
        return self.column_point(a, d)

    def _keep_web_lines(self, layers: Iterable[float]) -> None:
        """Hold the merge distance under half the thinnest row of the webs, so a layer's two faces stay two lines."""
        rows = [t / self.rows for t in layers if t > _COINCIDENT]
        self.merge = min([self.merge, *(0.5 * t for t in rows)])

    def _web_runs(self) -> tuple[Any, ...]:
        """The webs meshed as one band of one stack each (:meth:`_webs`, :meth:`_mesh_webs`)."""
        return tuple(self.graph.webs)

    def _web_stack(self, run: Any) -> list[_Layer]:
        """A web's layers from its first face to its last (along its left normal)."""
        keys = tuple(run.layers)
        th = tuple(getattr(run, "layer_thicknesses_m", ()) or ()) or (float(run.thickness),)
        if len(th) != len(keys):
            th = tuple([float(run.thickness) / len(keys)] * len(keys))
        return _split_layers(keys, th, self.split)

    def _webs(self) -> list[dict]:
        """Each web: its row lines across the thickness and where each meets the loop's inner face."""
        loop = self.loop
        L = loop.length
        out = []
        for run in self._web_runs():
            P = np.asarray(run.points, float)[:, :2]
            if len(P) < 2:
                continue
            w0, w1 = P[0], P[-1]
            e = (w1 - w0) / np.linalg.norm(w1 - w0)
            m = np.array([-e[1], e[0]])
            if np.max(np.abs((P - w0) @ m)) > _SOLVE * max(1.0, float(np.linalg.norm(w1 - w0))):
                raise NotImplementedError(f"web {run.name!r} is not straight")
            layers = self._web_stack(run)
            total = float(sum(x.thickness for x in layers))
            line_list = [-0.5 * total]
            for lay in layers:
                line_list += list(line_list[-1] + lay.thickness * np.arange(1, self.rows + 1) / self.rows)
            lines = np.asarray(line_list)
            feet = [self._feet(w0, e, m, lines, w0), self._feet(w0, e, m, lines, w1)]
            # loop stations of the run ends or faces that fall between a web's feet become
            # row lines of the web, so the web's end edge has the loop's nodes
            # each extra line is ``(x, loop station at end 0 or None, at end 1 or None)``
            per_end: list[list[tuple[float, float]]] = [[], []]
            # the run end a web's mid-line ends on (its junction with the loop, one point
            # of the shell graph) is always a row line of the web: the web's own mid-line
            # where it has one (an even number of rows), else a line of its own through
            # the junction's column. Read from the graph, not from a distance, so a web
            # has one count of row lines at every station of a blade
            centre = np.flatnonzero(np.abs(lines) <= _ROUNDOFF * max(total, _TINY))
            junction: list[float | None] = [None, None]
            beside = [False, False]
            ends_of = {at: k_end for k_end, at in self._junctions().items()}
            for k in (0, 1):
                if (run.name, k) in ends_of or (run.name, k) in self.web_junctions:
                    a_run = float(loop.a0[ends_of[run.name, k]]) if (run.name, k) in ends_of else \
                        float(loop.locate(w0 if k == 0 else w1)[0]) % L
                    x_run = float((self._inner_face(a_run, -1) - w0) @ m)
                    on_outer = any(abs((feet[k][q] - a_run + 0.5 * L) % L - 0.5 * L) <= self.merge for q in (0, -1))
                    if abs(x_run) >= 0.5 * total - self.merge or on_outer:
                        # under a thick wall the junction's column can pass beside a thin web
                        # (BG-121): it is no line of the web then
                        continue
                    junction[k] = a_run
                    # (the mid-line's foot can go onto the junction's column while none of the
                    # web's other lines stands between the two, or within the merge distance past it)
                    # (lines, and their feet on the loop, are one within the same merge distance)
                    foot_off = np.abs((np.asarray(feet[k]) - a_run + 0.5 * L) % L - 0.5 * L)
                    if centre.size and not np.any((np.sign(lines) == np.sign(x_run))
                                                  & (np.abs(lines) > _ROUNDOFF * max(total, _TINY))
                                                  & ((np.abs(lines) <= abs(x_run) + self.merge) | (foot_off <= self.merge))):
                        for c in centre:
                            feet[k][int(c)] = a_run
                    elif not self._on_row_line(lines, x_run, feet[k], a_run):
                        # (also where another of the web's lines stands between its mid-line and
                        # the junction's column, BG-229: on the mid-line the two would cross)
                        beside[k] = bool(centre.size)
                        per_end[k].append((x_run, a_run))
            # a sub-layer of no thickness on the mid-line (its two row lines are one line
            # there): the junction's line is inside it, a line of its own between the two,
            # as it is where the sub-layer has a thickness, so the web's lines keep their
            # count and their order along a blade where that sub-layer stops
            on_centre = any(j is not None and not off for j, off in zip(junction, beside))
            inside_closed = centre.size > 0 and centre.size % 2 == 0 and on_centre
            j_on = int(centre[centre.size // 2]) if centre.size % 2 == 1 and on_centre \
                else None
            for k, f in enumerate(feet):
                lo, hi = min(f, key=lambda x: (x - f[0] + 0.5 * L) % L), max(f, key=lambda x: (x - f[0] + 0.5 * L) % L)
                for a in self._breaks():
                    at_junction = junction[k]
                    if at_junction is not None and \
                            abs((a - at_junction + 0.5 * L) % L - 0.5 * L) <= _COINCIDENT * max(1.0, L):
                        continue
                    if (a - lo) % L < (hi - lo) % L - self.merge and (a - lo) % L > self.merge:
                        q = self._inner_face(a, -1)
                        x = float((q - w0) @ m)
                        # a station within the merge tolerance of a row line is that line
                        if np.min(np.abs(lines - x)) > self.merge and all(abs(x - y) > self.merge
                                                                         for y, _ in per_end[k]):
                            per_end[k].append((x, float(a)))
                per_end[k] += [c for c in corner_lines(f, self._end_shares(), w0, m, L, self.merge)
                               if np.min(np.abs(lines - c[0])) > self.merge] if self.columns is None else []
            extra = self._pair_extra_lines(lines, per_end)
            # a junction's line within the merge distance of one of the web's own is that line
            # here (BG-229): the two are meshed once, as two lines either side of a sub-layer
            # of no thickness are, and the web keeps its count of lines. Left beside it, the
            # two lines' feet share a column of the loop and the row between them has no width
            taken: dict[int, tuple[float | None, float | None]] = {}
            for i_x, (x, a0, a1) in enumerate(extra):
                j_own = int(np.argmin(np.abs(lines - x)))
                if abs(float(lines[j_own]) - x) <= self.merge or any(
                        a_end is not None and share_of(a_end) == share_of(feet[k][j_own])
                        and abs((feet[k][j_own] - a_end + 0.5 * L) % L - 0.5 * L) <= self.merge
                        for k, a_end in enumerate((a0, a1))):
                    extra[i_x] = (float(lines[j_own]), a0, a1)
                    taken[j_own] = (a0, a1)
            # each line's name by what put it there: a sub-layer's own, the junction's, a loop station's
            names: list[Any] = [("own", i) for i in range(len(lines))]
            order = [float(i) for i in range(len(lines))]
            x_rank = 0
            for _, a0, a1 in extra:
                if (a0 is not None and a0 == junction[0]) or (a1 is not None and a1 == junction[1]):
                    names.append(("junction",))
                else:
                    names.append(("station", x_rank))
                    x_rank += 1
                order.append(float(len(order)))
            if inside_closed:
                mid_c = int(centre[centre.size // 2])
                extra.append((float(lines[mid_c]), junction[0], junction[1]))
                names.append(("junction",))
                order.append(mid_c - 0.5)
            if extra:
                xs = np.array([x for x, _, _ in extra])
                rank = np.lexsort((np.asarray(order), np.concatenate([lines, xs])))
                n_own = len(lines)
                lines = np.concatenate([lines, xs])[rank]
                names = [names[int(i)] for i in rank]
                feet = [self._feet(w0, e, m, lines, w0), self._feet(w0, e, m, lines, w1)]
                if centre.size:
                    for k in (0, 1):
                        at_junction = junction[k]
                        if at_junction is not None and not beside[k]:
                            for c in centre:
                                feet[k][int(np.flatnonzero(rank == int(c))[0])] = at_junction
                # an extra line was drawn from a loop station: it ends on that station's
                # column itself, not on a second column solved for beside it
                for row, src in enumerate(rank):
                    if src >= n_own:
                        for k in (0, 1):
                            a_src = extra[src - n_own][1 + k]
                            if a_src is not None:
                                feet[k][row] = a_src
                for j_own, ends in taken.items():
                    for k, a_end in enumerate(ends):
                        if a_end is not None:
                            feet[k][int(np.flatnonzero(rank == j_own)[0])] = a_end
            # row lines that are one line here (a sub-layer of no thickness between them)
            # are meshed once, under the first's place in the count; the others keep theirs
            first = [i for i in range(len(lines)) if i == 0 or lines[i] != lines[i - 1]]
            first_of = np.searchsorted(np.asarray(first), np.arange(len(lines)), side="right") - 1
            line_ids = [int(i) for i in first]
            self.web_lines[run.name] = (tuple(names), j_on, np.asarray(first)[first_of])
            lines = lines[first]
            feet = [[f[i] for i in first] for f in feet]
            pos = []
            for nq in 0.5 * (lines[:-1] + lines[1:]):
                b = -0.5 * total
                for lay in layers:
                    if nq <= b + lay.thickness + _ROUNDOFF:
                        pos.append(lay)
                        break
                    b += lay.thickness
                else:
                    pos.append(layers[-1])
            out.append(dict(run=run, w0=w0, e=e, m=m, lines=lines, feet=feet, layers=pos, stack=layers,
                            ids=line_ids))
        return out

    def _on_row_line(self, lines: np.ndarray, x: float, feet: list[float], a: float) -> bool:
        """True where a junction's line at ``x`` is taken by one of the web's own.

        Never here: a web has one count of row lines at every station of a blade.
        """
        return False

    @staticmethod
    def _pair_extra_lines(lines: np.ndarray, per_end: list[list[tuple[float, float]]]
                          ) -> list[tuple[float, float | None, float | None]]:
        """Join the extra row lines of a web's two ends into lines through both ends.

        A loop station inside a web's foot (a run end, a cap's end face) becomes a row
        line of the web, at its offset ``x`` across the web. The same boundary at the
        web's two ends (the two skins' partition boundaries at the web) gives two
        offsets that differ by the skins' slopes through half their gauge: kept as two
        lines they bound a row a fraction of a millimetre wide, which opens and closes
        along the span. So within each interval between the web's own row lines, the
        two ends' extras are paired in order of ``x`` into one line from one station
        to the other, at the mean offset; an extra with no partner keeps its own line.
        No distance decides this, so the web's row count does not change along the span.

        Returns ``(x, station at end 0 or None, station at end 1 or None)`` per line.
        """
        out: list[tuple[float, float | None, float | None]] = []
        bounds = np.asarray(lines, float)

        def interval(x: float) -> int:
            return int(np.searchsorted(bounds, x))

        groups: dict[int, tuple[list[tuple[float, float]], list[tuple[float, float]]]] = {}
        for k in (0, 1):
            for x, a in per_end[k]:
                groups.setdefault(interval(x), ([], []))[k].append((x, a))
        for _, (first, second) in sorted(groups.items()):
            first.sort()
            second.sort()
            n = min(len(first), len(second))
            for (x0, a0), (x1, a1) in zip(first[:n], second[:n]):
                out.append((0.5 * (x0 + x1), a0, a1))
            out += [(x, a, None) for x, a in first[n:]]
            out += [(x, None, a) for x, a in second[n:]]
        return out

    def _feet(self, w0: np.ndarray, e: np.ndarray, m: np.ndarray, lines: np.ndarray, end: np.ndarray) -> list[float]:
        """Loop stations where each web row line meets the inner face near ``end``."""
        loop = self.loop
        L = loop.length
        a_end, _ = loop.locate(end)
        span = 4.0 * (float(self.loop.gauge.max()) + float(np.ptp(lines))) + 2.0 * self.h
        near = [(f.a - a_end + 0.5 * L) % L - 0.5 * L for f in self._ends()]
        at_faces = np.array([a_end + d for d in near if abs(d) < span], float)
        out: list[float] = []
        for nk in lines:
            on_face = self._foot_on_end(a_end, span, float(nk), w0, m)
            if on_face is not None:
                out.append(on_face)
                continue

            def g(a: float, side: int) -> float:
                return float((self._inner_face(a % L, side) - w0) @ m) - nk
            # the wall's depth jumps at a cap's end face, so the faces are ends of the search's steps:
            # a thin web's foot between two of them is not stepped over
            xs = np.unique(np.concatenate([self._foot_samples(a_end, span), at_faces]))
            gs = np.array([g(x, -1) for x in xs])
            cand = [i for i in range(len(xs) - 1) if gs[i] == 0.0 or gs[i] * gs[i + 1] < 0.0]
            if not cand:
                raise ValueError("a web does not meet the skin's inner face")

            def root(x0: float, x1: float) -> float:
                for _ in range(60):
                    xm = 0.5 * (x0 + x1)
                    if g(x0, -1) * g(xm, -1) <= 0.0:
                        x1 = xm
                    else:
                        x0 = xm
                return (0.5 * (x0 + x1)) % L

            i = self._first_foot(cand, xs, a_end)
            a = root(xs[i], xs[i + 1])
            if self._off_cap(a, nk, w0, m):
                # beside a slanted face the line can cross the skin and the cap's inner
                # face carried on past its end, which no material has (BG-173)
                a = next((b for b in self._beside_faces(a_end, span, g, root) if not self._off_cap(b, nk, w0, m)), a)
            for b in [*(f.a for f in self._ends()), *self._breaks()]:
                if abs((b - a + 0.5 * L) % L - 0.5 * L) <= self.merge:
                    a = float(b)
            for f in self._ends():
                # a slanted face: a line that lands on it lands on its outer corner's column
                # (the face's own span is wrapped, not each end: the ends of a face half the loop
                # away would wrap to opposite signs and read as a face round the whole loop)
                d_a = (f.a - a + 0.5 * L) % L - 0.5 * L
                lo, hi = sorted((d_a, d_a + (f.a_inner - f.a + 0.5 * L) % L - 0.5 * L))
                # the root of the line on the inner face lands within the merge length of the face's
                # inner corner, on either side of it (BG-210)
                if lo - self.merge <= 0.0 <= hi + self.merge and self._on_face(f, nk, w0, m):
                    a = f.a
            out.append(a)
        return out

    def _foot_on_end(self, a_end: float, span: float, nk: float, w0: np.ndarray, m: np.ndarray) -> FaceFoot | None:
        """The foot of a web line that ends between the corners of a cap's end face near ``a_end`` (BG-303).

        Not in a chunk's section, whose columns are the same at every station: a foot that
        is on the face at one station only has no partner at the next. Nor on a normal
        plane, where the faces are those of a cap thinner than the wall's (:class:`_JetCut`).
        """
        L = self.loop.length
        if self.columns is not None or isinstance(self.cut, _JetCut):
            return None
        for f, (_, _, end) in zip(self._faces, self._face_ranges, strict=True):
            if not f.cut and abs((f.a - a_end + 0.5 * L) % L - 0.5 * L) < span:
                way = -1.0 if end else 1.0
                overhang = -way * ((f.a_inner - f.a + 0.5 * L) % L - 0.5 * L)
                foot = foot_on_face(f, way * self.loop.at(f.a)[1][0], overhang, nk, w0, m, self.merge)
                if foot is not None:
                    return foot
        return None

    def _past_corner(self, feet: Sequence[float], i: int, end: int) -> list[int]:
        """The nodes of the ``feet`` on a cap's inner face beside the corner over column ``i``, nearest first.

        ``end`` is the end of the cap's part that a segment on this side of the column holds.
        """
        L = self.loop.length
        out = []
        for a in sorted((a for a in feet if abs((a - self.stations[i] + 0.5 * L) % L - 0.5 * L) <= self.merge),
                        key=lambda a: share_of(a) or 0.0):
            f, way = next(((f, -1.0 if e else 1.0) for f, (_, _, e) in zip(self._faces, self._face_ranges, strict=True)
                           if e == end and not f.cut and abs((f.a - a + 0.5 * L) % L - 0.5 * L) <= self.merge), (None, 0.0))
            if f is not None:
                p = foot_point(f, share_of(a) or 0.0, way * self.loop.at(f.a)[1][0])
                out.append(self.node(("past", i, share_of(a)), p, "loop", *self.loop.locate(p, window=(f.a - self.h, f.a + self.h))))
        return out

    def _end_shares(self) -> list[tuple[_Face, list[float]]]:
        """Each cap end face with its row lines' places on it, from its outer corner (0) to its inner one (1)."""
        out = []
        for f, (_, _, end) in zip(self._faces, self._face_ranges, strict=True):
            if not f.cut:
                a = (f.a + (-4.0 if end else 4.0) * self.loop.tol) % self.loop.length
                k = self.loop.run_index(a)
                d = self.depths(k, f.a, self.present(k, a))
                rows = d[d > f.depth * (1.0 + _MERGE)]
                out.append((f, ((rows - f.depth) / (rows[-1] - f.depth)).tolist() if rows.size else []))
        return out

    def _off_cap(self, a: float, nk: float, w0: np.ndarray, m: np.ndarray) -> bool:
        """True where a web line's foot at ``a`` is on no material: a cap's slanted end face stands between.

        The cap's inner face starts at the face's inner end, so between the face's column
        and that end there is none; and at the column itself the inner face steps from the
        skin to the cap, which a line that is not on the face's outer corner only jumps.
        """
        L = self.loop.length
        for f in self._ends():
            lean = (f.a_inner - f.a + 0.5 * L) % L - 0.5 * L
            into = float(np.sign(lean))
            off = ((a - f.a + 0.5 * L) % L - 0.5 * L) * into
            if not -self.merge <= off < abs(lean) - self.merge or \
                    (off <= self.merge and abs(float((f.outer - w0) @ m) - nk) <= self.merge):
                continue
            x = (f.a + into * self.merge) % L
            if float(sum(lay.thickness for lay in self.present(self.loop.run_index(x), x))) > f.depth * (1.0 + _MERGE):
                return True
        return False

    def _beside_faces(self, a_end: float, span: float, g: Callable[[float, int], float],
                      root: Callable[[float, float], float]) -> list[float]:
        """Every crossing of ``g`` within ``span`` of ``a_end``, nearest first, the cap end faces' two sides told apart."""
        L = self.loop.length
        eps = 4.0 * self.loop.tol
        more = [a_end + (b - a_end + 0.5 * L) % L - 0.5 * L + side
                for f in self._ends() for b in (f.a, f.a_inner) for side in (-eps, eps)]
        xs = np.unique(np.concatenate([self._foot_samples(a_end, span), [x for x in more if abs(x - a_end) < span]]))
        gs = np.array([g(x, -1) for x in xs])
        found = [root(float(xs[i]), float(xs[i + 1])) for i in np.flatnonzero((gs[:-1] == 0.0) | (gs[:-1] * gs[1:] < 0.0)).tolist()
                 if xs[i + 1] - xs[i] > 3.0 * eps]
        return sorted(found, key=lambda b: abs((b - a_end + 0.5 * L) % L - 0.5 * L))

    def _foot_samples(self, a_end: float, span: float) -> np.ndarray:
        """The loop positions between which a web line's foot is looked for."""
        return np.asarray(a_end + np.linspace(-span, span, 81))

    def _first_foot(self, cand: list[int], xs: np.ndarray, a_end: float) -> int:
        """The interval of ``xs``, among those where the web line crosses the inner face, that holds its foot."""
        return min(cand, key=lambda i: abs(xs[i] - a_end))

    def _on_face(self, f: _Face, nk: float, w0: np.ndarray, m: np.ndarray) -> bool:
        """True where the web line at offset ``nk`` runs along face ``f``."""
        tol = _MERGE * max(float(np.linalg.norm(f.inner - f.outer)), _SUM_ROUNDOFF) + _COINCIDENT
        return abs(float((f.outer - w0) @ m) - nk) <= tol and abs(float((f.inner - w0) @ m) - nk) <= tol

    def _foot_node(self, a: float, loop_node: Any, col_depths: list[np.ndarray]) -> int:
        """The loop's node a web row line that ends at ``a`` stands on."""
        L = self.loop.length
        st = np.asarray(self.stations)
        away = np.abs((st - a + 0.5 * L) % L - 0.5 * L)
        i = int(np.argmin(away))
        if away[i] > self.merge:
            raise ValueError("internal: a web foot is not a loop station")
        face = self.face_at(st[i])
        share = share_of(a)
        if share is not None and share > 1.0:
            return self.node_key["past", i, share]
        if share is not None and face is not None:
            d = face.depth + share * (float(col_depths[i].max()) - face.depth)
            return int(loop_node(i, float(col_depths[i][np.argmin(np.abs(col_depths[i] - d))])))
        lay = self.present(self.loop.run_index(st[i]), st[i])
        cands = col_depths[i]
        if face is not None:
            return int(loop_node(i, float(cands[np.argmin(np.abs(cands - face.depth))])))
        d = float(sum(x.thickness for x in lay)) * self.scale[i]
        return int(loop_node(i, float(cands[np.argmin(np.abs(cands - d))])))

    def _mesh_webs(self, webs: list[dict], loop_node: Any, col_depths: list[np.ndarray]) -> None:
        def foot_node(a: float) -> int:
            return self._foot_node(a, loop_node, col_depths)

        key_of = {i: k for k, i in self.node_key.items()}
        # the loop elements' sides: a web row along one of them (a cap's end face) is one
        # element long there, as the cap's own row is, whatever the element size (BG-155)
        loop_sides: set[frozenset[int]] = set()
        for el, kind in zip(self.el, self.el_kind):
            nc = 4 if kind[0] == "Q" else 3
            loop_sides.update(frozenset((int(el[q]), int(el[(q + 1) % nc]))) for q in range(nc))

        def loop_name(idx: int) -> Any:
            """A loop node's name along the span: its column's name and its depth index (see ``_idents``)."""
            k = key_of.get(idx)
            if k is None or k[0] != "loop":
                return None
            col = int(k[1])
            return (self.column_names[col], int(np.argmin(np.abs(self._col_named[col] - float(k[2])))))

        for wn, w in enumerate(webs):
            run = w["run"]
            lines, e, m, w0 = w["lines"], w["e"], w["m"], w["w0"]
            bot = [foot_node(a) for a in w["feet"][0]]
            top = [foot_node(a) for a in w["feet"][1]]
            nb = [self.nodes[i] for i in bot]
            nt = [self.nodes[i] for i in top]
            as_meshed = np.searchsorted(np.asarray(w["ids"]), self.web_lines[run.name][2])
            self.web_foot_names[run.name] = ([loop_name(bot[i]) for i in as_meshed],
                                             [loop_name(top[i]) for i in as_meshed])
            # fractions along the web: loop nodes on its outer lines (a cap's end face) and a fill
            length = float(np.linalg.norm(nt[0] - nb[0]))
            # a cap's end face against the web is the web's face, to the polygons' chord
            # error: a fraction of the web's thickness, whatever the element size
            tol_line = max(self.merge, _FACE_SNAP * float(sum(x.thickness for x in w["stack"])))
            tol_u = tol_line / max(length, _TINY)
            hits: list[tuple[float, int, int]] = []
            mids = set(self.mid.values())
            planned = self.hit_plan.get(run.name, set())
            found = self.web_hits_found.setdefault(run.name, [])
            on_foot_face: dict[int, set[int]] = {}
            for side in (0, len(lines) - 1):
                below: set[int] = set()
                for foot in (bot[side], top[side]):
                    key = key_of.get(foot)
                    if key is not None and key[0] == "loop" and self.face_at(self.stations[int(key[1])]) is not None:
                        below |= {i for k2, i in self.node_key.items()
                                  if k2[0] == "loop" and k2[1] == key[1] and float(k2[2]) > float(key[2])}
                on_foot_face[side] = below
            for flag, side in enumerate((0, len(lines) - 1)):
                b, t = nb[side], nt[side]
                d = t - b
                ln2 = float(d @ d)
                for idx, p in enumerate(self.nodes):
                    if idx in bot or idx in top or idx in mids or self.host[idx] != "loop":
                        continue
                    u = float((p - b) @ d) / ln2
                    if not tol_u < u < 1 - tol_u:
                        continue
                    name = loop_name(idx)
                    # a node below the line's foot on its own column is on the cap end face that
                    # column runs along, and the web's face ends on that face
                    near = bool(np.linalg.norm(b + u * d - p) <= tol_line) or idx in on_foot_face[side]
                    if near:
                        found.append((flag, name))
                    # a loop node on the line at another station of the blade is on it here
                    # (the layered solid's plan): the web's face ends on the cap's end face
                    if near or (name is not None and (flag, name) in planned):
                        hits.append((u, side, idx))
            # loop nodes on the two outer lines at (nearly) one fraction share one row:
            # the polygons' chord faces put a cap's two end faces a micrometre apart
            fixed = [0.0, 1.0]
            on_line: dict[tuple[int, float], int] = {}
            group: list[tuple[float, int, int]] = []
            sides = [sorted(h for h in hits if h[1] == side) for side in (0, len(lines) - 1)]
            if sides[0] and len(sides[0]) == len(sides[1]):
                # as many on each outer line (a cap the web cuts ends on both its faces):
                # paired by their order along the web, not by how near their fractions are,
                # so the web has one count of rows at every station of a blade
                for h0, h1 in zip(*sides):
                    u = round(0.5 * (h0[0] + h1[0]), 12)
                    fixed.append(u)
                    on_line[(h0[1], u)] = h0[2]
                    on_line[(h1[1], u)] = h1[2]
                hits = []
            for hit in sorted(hits) + [(np.inf, -1, -1)]:
                if group and hit[0] - group[0][0] > tol_u:
                    u = round(float(np.mean([g[0] for g in group])), 12)
                    fixed.append(u)
                    for _, side, idx in group:
                        on_line[(side, u)] = idx
                    group = []
                group.append(hit)
            fixed = sorted(set(round(u, 12) for u in fixed))

            def on_loop(side: int, u: float) -> int:
                return bot[side] if u <= 0.0 else top[side] if u >= 1.0 else on_line.get((side, u), -1)
            whole = [(u0, u1) for u0, u1 in zip(fixed[:-1], fixed[1:])
                     if any(frozenset((on_loop(q, u0), on_loop(q, u1))) in loop_sides for q in (0, len(lines) - 1))]
            given = (self.web_columns or {}).get(run.name)
            if given is not None:
                # prescribed positions along the web (distance from its first point): the
                # band's own fractions of them, inside its two inner-face ends; no own spacing
                s_bot = float(np.mean([(q - w0) @ e for q in nb]))
                s_top = float(np.mean([(q - w0) @ e for q in nt]))
                inside = [(float(x) - s_bot) / (s_top - s_bot) for x in given]
                inside = [u for u in inside if tol_u < u < 1 - tol_u
                          and min(abs(u - f) for f in fixed) > tol_u
                          and not any(u0 < u < u1 for u0, u1 in whole)]
                u_list = sorted(set(fixed) | {round(u, 12) for u in inside})
            else:
                u_list = [0.0]
                for u0, u1 in zip(fixed[:-1], fixed[1:]):
                    n = 1 if (u0, u1) in whole else max(1, int(np.ceil((u1 - u0) * length / self.h - _COINCIDENT)))
                    u_list += list(u0 + (u1 - u0) * np.arange(1, n + 1) / n)
            # each web column's name by what put it there (see _column_names)
            hit_rank = {u: r for r, u in enumerate(x for x in fixed if 0.0 < x < 1.0)}
            # the loop nodes each of those row lines stands on, by name: the layered solid
            # follows a row line by them where another has closed and the ranks have moved
            self.web_hit_names.setdefault(run.name, {}).update(
                {hit_rank[u]: set() for u in hit_rank})
            for (side, u), idx in on_line.items():
                if u in hit_rank and loop_name(idx) is not None:
                    self.web_hit_names[run.name][hit_rank[u]].add(loop_name(idx))
                    self.web_hit_sides.setdefault(run.name, {}).setdefault(hit_rank[u], {})[
                        0 if side == 0 else 1] = loop_name(idx)
            ids_given = self.web_column_ids.get(run.name)
            given_u = {} if given is None else {round(u, 12): (q if ids_given is None else ids_given[q]) for q, u in enumerate(
                (float(x) - s_bot) / (s_top - s_bot) for x in given)}
            wnames: list[Any] = []
            own_k = 0
            for u in u_list:
                ru = round(float(u), 12)
                if ru <= 0.0:
                    wnames.append(("end", 0))
                elif ru >= 1.0:
                    wnames.append(("end", 1))
                elif ru in hit_rank:
                    wnames.append(("hit", hit_rank[ru]))
                elif ru in given_u:
                    wnames.append(("col", given_u[ru]))
                else:
                    wnames.append(("own", own_k))
                    own_k += 1
            self._web_names[wn] = (run.name, wnames, list(w["ids"]))
            us = np.asarray(u_list)
            us[-1] = 1.0

            def web_node(kk: int, j: int) -> int:
                if j == 0:
                    return bot[kk]
                if j == len(us) - 1:
                    return top[kk]
                hit = on_line.get((kk, round(float(us[j]), 12)))
                if hit is not None:
                    return hit
                p = nb[kk] + us[j] * (nt[kk] - nb[kk])
                return self.node(("web", wn, kk, j), p, run.name, float((p - w0) @ e), float((p - w0) @ m))

            for j in range(len(us) - 1):
                for kk in range(len(lines) - 1):
                    c = [web_node(kk, j), web_node(kk + 1, j), web_node(kk + 1, j + 1), web_node(kk, j + 1)]
                    lay_k = w["layers"][kk]
                    row_k = sum(1 for q in range(kk) if w["layers"][q] is lay_k)
                    if run.name in self.split_webs:
                        # two triangles on one diagonal: the web's end face at a station
                        # where it starts or stops matches the core's triangles there
                        self.add([c[0], c[1], c[2], c[2]], [None] * 4, run.name, run.kind, lay_k, e, m, row_k)
                        self.add([c[0], c[2], c[3], c[3]], [None] * 4, run.name, run.kind, lay_k, e, m, row_k)
                    else:
                        self.add(c, [None] * 4, run.name, run.kind, lay_k, e, m, row_k)

    # --------------------------------------------------------------- cells
    def _fill_cells(self) -> None:
        from implicit_geometry_kernel.mesh.fill.delaunay import triangulate_ring

        cores = [r for r in self.regions if r.kind == "core"]
        if not cores:
            return
        slits = {tuple(ring) for ring, _area in self._slits()}
        X = np.asarray(self.nodes)
        for ring in self._void_rings():
            if tuple(ring) in slits:
                continue
            P = X[ring]
            area = 0.5 * float(np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1]))
            # element boundaries run counter-clockwise around elements, so a cell (a hole
            # in the walls) runs clockwise
            if area >= 0.0:
                continue
            tris = triangulate_ring(np.column_stack([P[::-1], np.zeros(len(P))]), size=self.h,
                                    pattern="unstructured", split_boundary=False)
            tris = self._core_triangles(P[::-1], tris[:, :, :2])
            # the core most of the cell lies in: a cell can wrap round another one, and a point
            # of its boundary or its middle can be in the wrong core
            T = np.asarray(tris, float)[:, :, :2]
            u, v = T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]
            size = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
            largest = np.argsort(-size, kind="stable")[:_CORE_VOTES]
            share = [float(sum(size[k] for k in largest if _in_geom(r.polygon, T[k].mean(axis=0)))) for r in cores]
            if max(share) <= 0.0:
                continue
            region = cores[int(np.argmax(share))]
            ids_ring = ring[::-1]
            lookup = {(round(float(p[0]), 12), round(float(p[1]), 12)): i for i, p in zip(ids_ring, P[::-1])}
            tol = _COINCIDENT * max(1.0, float(np.abs(P).max()))
            for tri in tris:
                ids = []
                for q in tri[:, :2]:
                    hit = lookup.get((round(float(q[0]), 12), round(float(q[1]), 12)))
                    if hit is None:
                        d = np.linalg.norm(P - q, axis=1)
                        j = int(np.argmin(d))
                        hit = ring[j] if d[j] <= tol else None
                    if hit is None:
                        hit = self.node(("fill", region.name, round(float(q[0]), 12), round(float(q[1]), 12)), q,
                                        region.name, np.nan, np.nan)
                    ids.append(hit)
                if self.order == 2:
                    self._straighten_under(ids)
                self.add(ids, [None] * 3, region.name, region.kind, None, np.full(2, np.nan), np.full(2, np.nan))

    def _slits(self) -> list[tuple[list[int], float]]:
        """The hollows between the two walls of a wedge that closes layer by layer: node ring and area (R14 Section 3.3)."""
        if not (self.wedge_pairs and self.by_layer):
            return []
        columns = {*self._facing, *self.tail, *(i for i, t in enumerate(self._tips) if t)}
        inside = {q for key, q in self.node_key.items() if key[0] == "loop" and key[1] in columns}
        X = np.asarray(self.nodes)
        out = []
        for ring in self._void_rings():
            P = X[ring]
            area = 0.5 * float(np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1]))
            if area < 0.0 and inside.issuperset(ring):
                out.append((ring, -area))
        return out

    def _void_rings(self) -> list[list[int]]:
        """The closed rings of the walls' free edges (:func:`_boundary_rings`): the outline and every hollow."""
        use: dict[tuple[int, int], int] = {}
        direct: dict[tuple[int, int], tuple[int, int]] = {}
        for el, kind in zip(self.el, self.el_kind):
            nc = 4 if kind[0] == "Q" else 3
            c = el[:nc]
            for i in range(nc):
                a, b = c[i], c[(i + 1) % nc]
                key = (min(a, b), max(a, b))
                use[key] = use.get(key, 0) + 1
                direct[key] = (a, b)
        free = [direct[k] for k, v in use.items() if v == 1]
        return _boundary_rings(free, np.asarray(self.nodes))

    def _straighten_under(self, ids: Sequence[int]) -> None:
        """Make straight the curved wall edges of the core triangle ``ids`` that turn it inside out.

        Where two walls meet at a core's corner a few merge lengths apart, the triangle on
        the wall edge beside it is a needle no higher than the edge's bow, and the curved
        side folds it. The edge that bows most is made straight first, until the triangle's
        Jacobian is positive at its corners and Gauss points: the edge's mid-side node goes to
        the middle of its chord, which is a ``clamp`` event with the distance it moved
        (R14, Section 3.1; BG-220).
        """
        corners = [np.asarray(self.nodes[k], float) for k in ids]
        u, v = corners[1] - corners[0], corners[2] - corners[0]
        if float(u[0] * v[1] - u[1] * v[0]) < 0.0:
            ids, corners = list(ids)[::-1], corners[::-1]
        chords = [0.5 * (corners[i] + corners[(i + 1) % 3]) for i in range(3)]
        mids = [self.mid.get((min(ids[i], ids[(i + 1) % 3]), max(ids[i], ids[(i + 1) % 3]))) for i in range(3)]
        bows = [0.0 if m is None or m in self.straight_mid else float(np.linalg.norm(self.nodes[m] - chords[i]))
                for i, m in enumerate(mids)]
        for i in sorted(range(3), key=lambda i: -bows[i]):
            m = mids[i]
            X = np.array([*corners, *(chords[k] if bows[k] == 0.0 else self.nodes[cast(int, mids[k])] for k in range(3))])
            if m is None or bows[i] == 0.0 or _min_jacobian(X, "T6") > 0.0:
                break
            emit_event("clamp", "mesh.solid.section",
                       "a curved wall edge that turns the core triangle on it inside out is straight",
                       moved_m=bows[i], margin_m=bows[i])
            self.nodes[m] = chords[i]
            self.straight_mid.add(m)
            bows[i] = 0.0

    def _core_triangles(self, ring: np.ndarray, tris: np.ndarray) -> np.ndarray:
        """The triangles of a cell's fill that are meshed."""
        return tris

    # --------------------------------------------------------------- result
    def _element_runs(self) -> tuple[tuple[str, ...], np.ndarray]:
        """Each wall element's run and that run's ``t`` at the element's centroid (``run_t``)."""
        runs = {r.name: np.asarray(r.points, float)[:, :2]
                for r in (*self.graph.loop, *self.graph.webs, *self.graph.branches) if len(r.points) >= 2}
        nodes = np.asarray(self.nodes, float)
        names = [reg if reg in runs else "" for reg in self.el_region]
        t = np.full(len(names), np.nan)
        for name, P in runs.items():
            sel = [i for i, nm in enumerate(names) if nm == name]
            if not sel:
                continue
            cen = np.array([nodes[np.asarray(self.el[i][:4 if self.el_kind[i][0] == "Q" else 3])].mean(axis=0)
                            for i in sel])
            tt = run_t(P)
            A, AB = P[:-1], np.diff(P, axis=0)
            ln2 = np.maximum(np.einsum("ij,ij->i", AB, AB), _TINY)
            u = np.clip(np.einsum("kij,ij->ki", cen[:, None, :] - A[None], AB) / ln2, 0.0, 1.0)
            foot = A[None] + u[..., None] * AB[None]
            seg = np.argmin(np.linalg.norm(foot - cen[:, None, :], axis=2), axis=1)
            k = np.arange(len(sel))
            t[sel] = tt[seg] + u[k, seg] * (tt[seg + 1] - tt[seg])
        return tuple(names), t

    def _share(self, lay: _Layer, whole: dict[str, float]) -> float:
        """The part of its layer key's thickness (``whole``, the run's own layers) that ``lay`` is."""
        return float(lay.thickness) / max(float(whole.get(lay.key, lay.thickness)), _TINY)

    def _node_records(self) -> tuple:
        """Each wall node's run, ``t``, stack, entry, fraction and column scale (see ``SectionSolidMesh``)."""
        loop = self.loop
        N = len(self.nodes)
        run = [""] * N
        t = np.full(N, np.nan)
        stack_id = np.full(N, -1, int)
        entry = np.full(N, -1, int)
        frac = np.full(N, np.nan)
        scale = np.full(N, np.nan)
        stacks: list[tuple[tuple[str, float], ...]] = []
        index: dict[tuple[tuple[str, float], ...], int] = {}

        def stack_of(layers: Sequence[_Layer], run_obj: Any) -> tuple[list[float], int]:
            keys = tuple(run_obj.layers)
            th = tuple(getattr(run_obj, "layer_thicknesses_m", ()) or ())
            if len(th) != len(keys):
                th = tuple([float(run_obj.thickness) / max(len(keys), 1)] * len(keys))
            whole = dict(zip(keys, th))
            st = tuple((lay.key, self._share(lay, whole)) for lay in layers)
            if st not in index:
                index[st] = len(stacks)
                stacks.append(st)
            return [float(lay.thickness) for lay in layers], index[st]

        def place(k: int, d: float, th: list[float]) -> tuple[int, float]:
            c = np.concatenate([[0.0], np.cumsum(th)])
            j = int(np.clip(np.searchsorted(c, d, side="right") - 1, 0, len(th) - 1))
            return j, float(np.clip((d - c[j]) / max(th[j], _TINY), 0.0, 1.0))

        cum = [np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]) for P in loop.pts]
        webs = {w["run"].name: w for w in getattr(self, "_web_info", [])}
        wedge = bool(getattr(self, "wedge_pairs", False))
        nodes = np.asarray(self.nodes, float)
        loop_nodes = [i for i in range(N) if self.host[i] == "loop" and i not in self.straight_mid]
        located = loop.locate_many(nodes[loop_nodes]) if loop_nodes else (np.zeros(0), np.zeros(0))
        where = {i: (float(located[0][q]), float(located[1][q])) for q, i in enumerate(loop_nodes)}
        bond = next((r for r in self.graph.branches if r.kind == "trailing_edge_bond" and len(r.points) >= 2), None)
        if bond is not None:
            bP = np.asarray(bond.points, float)[:, :2]
            be = (bP[-1] - bP[0])
            blen = float(np.linalg.norm(be))
            be = be / max(blen, _TINY)
            # the corner's mid-line point and the tangent of each skin that ends there
            a_corner = float(loop.locate(bP[0])[0])
            corner = [(bP[0], loop.at(a_corner, side)[1][0]) for side in (-1, 1)]
        past_corner: set[int] = set()
        for i in range(N):
            host = self.host[i]
            if i in self.straight_mid:
                continue
            if i in self.bond_tail:
                past_corner.add(i)
                continue
            if host == "loop" and bond is not None:
                # a node of the trailing-edge bond past the corner of a medial trailing edge:
                # the field carries no bond run, so it moves with its neighbours (the
                # harmonic extension, as a fill node), or with the outline if it is on it
                # (``_outline_records``)
                q = nodes[i] - bP[0]
                u = float(q @ be / max(blen, _TINY))
                if u > self.merge / max(blen, _TINY) and \
                        abs(where[i][1]) > 0.5 * float(loop.gauge[loop.run_index(where[i][0])]) * (1.0 - _MERGE):
                    if not any(abs(float((nodes[i] - P_) @ T_)) <= self.merge for P_, T_ in corner):
                        past_corner.add(i)
                        continue
                    # on the corner's own column: the end of a skin, recorded as the skin is
            if i in self.tail_nodes:
                # past the loop's corner: on the end of its side's run, at its own depth
                sd, sc, d = self.tail_nodes[i]
                k = loop.run_index(self.wedge[1], sd)
                r = loop.runs[k]
                run[i], t[i] = r.name, 1.0 if sd < 0 else 0.0
                th, stack_id[i] = stack_of(self.present(k, self.wedge[1])[::-1], r)
                entry[i], frac[i] = place(k, d, th)
                scale[i] = sc
                continue
            if host == "loop":
                # the node's own foot on the mid-line (a node on a slanted cap face or a
                # mitre carries the station of its column, not its foot)
                a, n_off = where[i]
                k = loop.run_index(a)
                near = self.merge
                d0 = abs((a - loop.a0[k] + 0.5 * loop.length) % loop.length - 0.5 * loop.length)
                d1 = abs((a - loop.a1[k] + 0.5 * loop.length) % loop.length - 0.5 * loop.length)
                if min(d0, d1) <= near:
                    # on a corner: the run whose own normal at the corner reaches the node
                    other = (k - 1) % len(loop.runs) if d0 <= d1 else (k + 1) % len(loop.runs)

                    def foot(kk: int) -> tuple[float, float, float]:
                        a_k = loop.a0[kk] + loop.tol if (kk == k and d0 <= d1) or (kk != k and d0 > d1) \
                            else loop.a1[kk] - loop.tol
                        P_, T_ = loop.at(a_k % loop.length)
                        Nn = loop.outward(T_)[0]
                        q = nodes[i] - P_[0]
                        return abs(float(q @ np.array([-Nn[1], Nn[0]]))), float(q @ Nn), float(a_k)

                    m_k, m_o = foot(k), foot(other)
                    if m_o[0] < m_k[0]:
                        k, n_off, a = other, m_o[1], m_o[2] % loop.length
                r = loop.runs[k]
                run[i] = r.name
                along = (a - loop.a0[k]) % loop.length
                # a rounding error before the run's start is its start, not a turn of the loop on
                t[i] = float(np.interp(0.0 if along > loop.length - near else along, cum[k], loop.tt[k]))
                sc = float(self._medial_scale(a)) if wedge and not self.by_layer else 1.0
                d = (0.5 * float(loop.gauge[k]) - n_off) / max(sc, _TINY)
                layers = self.present(k, a)[::-1]
                if float(sum(lay.thickness for lay in layers)) < d * (1.0 - _MERGE):
                    # a node on a cap's end face: the stack just inside the face
                    # (or of the next partition, where the face leans past the run end)
                    for da in (self.merge, -self.merge, self.h, -self.h):
                        k2 = loop.run_index((a + da) % loop.length)
                        alt = self.present(k2, (a + da) % loop.length)[::-1]
                        if float(sum(lay.thickness for lay in alt)) >= d * (1.0 - _MERGE):
                            layers = alt
                            if k2 != k:
                                k, r = k2, loop.runs[k2]
                                run[i] = r.name
                                t[i] = 0.0 if da > 0.0 else 1.0
                            break
                th, sid = stack_of(layers, r)
                entry[i], frac[i] = place(k, d, th)
                stack_id[i], scale[i] = sid, sc
            elif host in webs:
                w = webs[host]
                r = w["run"]
                P = np.asarray(r.points, float)[:, :2]
                length = float(np.linalg.norm(P[-1] - P[0]))
                run[i] = r.name
                t[i] = float(np.clip(self.na[i] / max(length, _TINY), 0.0, 1.0))
                th, sid = stack_of(w["stack"], r)
                entry[i], frac[i] = place(0, float(self.nn[i]) + 0.5 * float(sum(th)), th)
                stack_id[i], scale[i] = sid, 1.0
        # loop columns at a web's foot: the row line they stand on
        feet: list[tuple[int, str, float, int, int, float]] = []
        if webs:
            on = self.merge
            for i in range(N):
                if self.host[i] != "loop" or not run[i]:
                    continue
                hit = None
                for w in webs.values():
                    P = np.asarray(w["run"].points, float)[:, :2]
                    length = float(np.linalg.norm(P[-1] - P[0]))
                    u = float((nodes[i] - w["w0"]) @ w["e"])
                    off = float((nodes[i] - w["w0"]) @ w["m"])
                    reach = 2.0 * float(loop.gauge.max()) + float(max(lay.thickness for lay in w["stack"])) * len(w["stack"])
                    if not -reach <= u <= length + reach:
                        continue
                    q = int(np.argmin(np.abs(w["lines"] - off)))
                    if abs(float(w["lines"][q]) - off) <= on:
                        hit = (w, float(w["lines"][q]))
                        break
                if hit is None:
                    continue
                w, line = hit
                r = w["run"]
                P = np.asarray(r.points, float)[:, :2]
                length = float(np.linalg.norm(P[-1] - P[0]))
                tw = float(np.clip((nodes[i] - w["w0"]) @ w["e"] / max(length, _TINY), 0.0, 1.0))
                th, sid = stack_of(w["stack"], r)
                j, f = place(0, line + 0.5 * float(sum(th)), th)
                feet.append((i, r.name, tw, sid, j, f))
        return (tuple(run), t, stack_id, entry, frac, scale, tuple(stacks), (-1.0 if loop.ccw else 1.0),
                tuple(feet), self._outline_records(past_corner))

    def _outline_records(self, nodes: set[int]) -> tuple[tuple[int, float], ...]:
        """The place on the cut's outer mould line of each of ``nodes`` on the mesh's boundary."""
        P = getattr(self.cut, "_outline", None)
        if P is None or not nodes:
            return ()
        sides: dict[tuple[int, int], list[int]] = {}
        for el, kind in zip(self.el, self.el_kind):
            nc = 4 if kind[0] == "Q" else 3
            for i in range(nc):
                a, b = int(el[i]), int(el[(i + 1) % nc])
                sides.setdefault((min(a, b), max(a, b)), []).append(int(el[nc + i]) if len(el) > nc else a)
        edge = {k for ends, mids in sides.items() if len(mids) == 1 for k in (*ends, mids[0])}
        start, step = P[:-1], np.diff(P, axis=0)
        length2 = np.maximum(np.einsum("ij,ij->i", step, step), _TINY)
        out = []
        for k in sorted(nodes & edge):
            q = np.asarray(self.nodes[k], float) - start
            u = np.clip(np.einsum("ij,ij->i", q, step) / length2, 0.0, 1.0)
            i = int(np.argmin(np.linalg.norm(q - u[:, None] * step, axis=1)))
            out.append((k, i + float(u[i])))
        return tuple(out)

    def _result(self) -> SectionSolidMesh:
        element_run, element_t = self._element_runs()
        records = self._node_records()
        mesh = SectionSolidMesh(
            float(self.cut.z), "z", self.order, np.asarray(self.nodes, float),
            tuple(np.asarray(e, int) for e in self.el), tuple(self.el_kind), tuple(self.el_region),
            tuple(self.el_rkind), tuple(self.el_layer), np.asarray(self.el_pos, int), np.asarray(self.el_sub, int),
            np.asarray(self.el_t, float).reshape(-1, 2), np.asarray(self.el_n, float).reshape(-1, 2),
            tuple(self.host), np.asarray(self.na, float), np.asarray(self.nn, float), np.asarray(self.el_row, int),
            None, element_run, element_t, np.zeros((0, 3)), np.zeros((0, 3)), *records[:-1])
        return dataclasses.replace(mesh, node_ident=self._idents(), outline=records[-1])

    def _idents(self) -> tuple[Any, ...]:
        """Each node's name by position in the mesh's topology, not by coordinates (the layered solid).

        A loop node is ``("loop", column name, depth index)`` (see ``_column_names``), a web node ``("web", web name, line,
        column name)``, a mid-side node of a wall element ``("mid", end, end)`` of its two
        corners' names; a node of a fill region (a core) that is not a wall node is ``None``. Two meshes of one topology at two stations give
        the same node the same name.
        """
        key_of = {i: k for k, i in self.node_key.items()}
        depths = getattr(self, "_col_named", [])
        # a mid-side node is named only on a wall element's edge: a fill's triangles differ by station
        wall_mid: set[int] = set()
        for el, kind, rkind in zip(self.el, self.el_kind, self.el_rkind):
            nc = 4 if kind[0] == "Q" else 3
            if rkind != "core":
                wall_mid.update(int(x) for x in el[nc:])
        memo: dict[int, Any] = {}

        def name(i: int) -> Any:
            if i in memo:
                return memo[i]
            k = key_of.get(i)
            out: Any = None
            if k is None:
                out = None
            elif k[0] == "loop":
                col = int(k[1])
                ds = depths[col] if col < len(depths) else np.zeros(1)
                cname = self.column_names[col] if col < len(getattr(self, "column_names", ())) else col
                out = ("loop", cname, int(np.argmin(np.abs(np.asarray(ds) - float(k[2])))))
            elif k[0] == "web":
                wname, cols, ids = self._web_names.get(int(k[1]), (str(k[1]), [], []))
                j = int(k[3])
                out = ("web", wname, ids[int(k[2])] if int(k[2]) < len(ids) else int(k[2]),
                       cols[j] if j < len(cols) else j)
            elif k[0] == "mid" and i in wall_mid:
                ends = (name(int(k[1])), name(int(k[2])))
                out = None if None in ends else ("mid",) + tuple(sorted(ends, key=repr))
            memo[i] = out
            return out

        return tuple(name(i) for i in range(len(self.nodes)))
