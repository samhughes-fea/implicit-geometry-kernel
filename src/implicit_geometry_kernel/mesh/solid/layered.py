"""The layered solid of a blade: the shell mesh's layout pushed through the wall's layers (decision 0049).

The shell mesh lies on the mid-surface of the skin and webs. The solid shares its
parameters, not its nodes: at each shell station the section solid mesh
(:func:`~implicit_geometry_kernel.mesh.solid.section.section_solid_mesh`) puts its loop
columns on the shell's ring nodes (the same loop coordinate ``a``) and its web columns
on the shell's web nodes, and its nodes on each column at the layer interfaces, the
outer mould line half the gauge out from the mid-surface (decision 0036). Neighbouring
stations are joined node for node into layered elements: a section ``Q4``/``Q8``
sweeps into a ``Hex8``/``Hex20``, a ``T3``/``T6`` into a ``Wedge6``/``Wedge15``.

Nodes are named by their place in the section's topology (column and depth index on
the loop, line and column on a web), so the same wall node at two stations is joined
whatever its coordinates. A fill region (a sandwich core) keeps the triangles of
the middle station (of those with every web: the other stations are then least far from
it); at the other stations its interior nodes follow the wall by the discrete
harmonic extension. Every station is meshed in one topology. A web that starts or
stops inside the span keeps its foot columns where it is absent, and in a bay without
it its elements are the core's. Under a five-node element of the shell (a column
count that changes by one, ``shell_mesh(..., transitions="pentagon")``) the wall holds
a ten-node prism in each row (R15). Any other topology change along the span (a cap or
layer that starts or ends, a trailing-edge closure that changes its count) is not
joined yet: the builder refuses with :class:`TopologyChangeError`, naming the two
stations. Decision 0050 rules 3, 7, 11 and 12;
provisional (U5).
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any, ClassVar

import numpy as np

from implicit_geometry_kernel.mesh.elements import (
    penta10_halves, penta10_rule, penta10_shape, penta25_rule, penta25_shape,
)
from implicit_geometry_kernel.mesh.solid.web_ends import (
    columns_under_webs,
    crossed_columns,
    elements_under_webs,
    end_beyond,
    face_snap,
    parts_past_webs,
)
from implicit_geometry_kernel.mesh.solid.section import (
    SectionSolidMesh,
    _SUM_ROUNDOFF,
    _extend,
    _with_frames,
)
from implicit_geometry_kernel.provenance import emit_event
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__ = ["LayeredSolidMesh", "TopologyChangeError", "layered_solid_mesh"]

_SWEPT = {"Q4": "Hex8", "Q8": "Hex20", "T3": "Wedge6", "T6": "Wedge15"}
_TINY = float(np.finfo(float).tiny)
_LINK = DEFAULT_TOLERANCES.fidelity  # a column on a shell node: within this fraction of h
#: a face that in the middle of a bay has moved less than this share of its move over the bay steps at the far end
_STEP_SHARE = 0.1
#: halvings of a bay to find where in it an end face steps (to 1/1000 of the bay)
_STEP_BISECTIONS = 10


@dataclass(frozen=True)
class SpanLayer:
    """One sub-layer of a layer of the geometry, over a span window (decision 0050 rule 7).

    Attributes
    ----------
    thickness:
        Metres.
    z_range:
        ``(z0, z1)`` where the sub-layer is, or ``None`` for the whole span. Each end
        inside the mesh must be one of its stations (a drop station): the sub-layer's
        elements end on a face there.
    """

    thickness: float
    z_range: tuple[float, float] | None = None

    def __post_init__(self) -> None:
        if not float(self.thickness) > 0.0:
            raise ValueError(f"a span layer's thickness must be positive, got {self.thickness!r}")
        if self.z_range is not None and not float(self.z_range[0]) < float(self.z_range[1]):
            raise ValueError(f"a span layer's z_range must be (z0, z1) with z0 < z1, got {self.z_range!r}")

    def at(self, z: float, tol: float) -> bool:
        """The sub-layer is at ``z`` (its window's ends included)."""
        return self.z_range is None or float(self.z_range[0]) - tol <= z <= float(self.z_range[1]) + tol


class TopologyChangeError(NotImplementedError):
    """Two neighbouring stations of the layered solid have different section topologies."""


@dataclass(frozen=True)
class LayeredSolidMesh:
    """A blade's layered solid mesh (decision 0049; provisional, U5).

    Attributes
    ----------
    z:
        The stations, increasing; bay ``k`` lies between ``z[k]`` and ``z[k + 1]``.
    nodes:
        ``(N, 3)`` blade coordinates, metres.
    elements:
        Per element its node indices: the face at ``z[k]`` counter-clockwise seen from
        the tip (``+z``), then the face at ``z[k + 1]`` in the same order; a quadratic
        element then has the mid-side nodes of the face at ``z[k]``, of the face at
        ``z[k + 1]``, and of its spanwise edges (the VTK order of ``Hex20`` and, with this
        face orientation, ``Wedge15``).
    kinds:
        ``"Hex8"``, ``"Hex20"``, ``"Wedge6"`` or ``"Wedge15"``; ``"Penta10"`` or
        ``"Penta25"`` under a five-node element of the shell: the element's five nodes
        on the row's inner face, wide side first, then the five on its outer face
        (R15.4); the quadratic prism then has the five side middles of each face and
        the middles of the five edges through the row (R15.6).
    bay:
        Per element, its bay ``k``.
    section_element:
        Per element, the element of :attr:`section` it sweeps: stack position, sub-layer
        and row are that element's.
    section:
        The section mesh whose topology every station shares: the middle one of the
        stations that have every web (``section.z`` says which).
    node_station:
        Per node, the station index it lies on, or ``-1`` for a spanwise mid-side node.
    node_section:
        Per node, the node of :attr:`section` it is (at its station).
    node_shell:
        Per node, the shell mesh node whose column it lies on, or ``-1`` (a column of the
        solid's own: a web face, a cap end face, a paired trailing-edge column; a fill
        node).
    region, region_kind, layer:
        Per element, its region (the shell-graph partition or core), the region's kind
        and the layer key. In a bay where a web is absent its elements are the core's.
    e1, e3:
        ``(E, 3)`` the frame E of each wall element at its bay's middle, from the blade
        field (decision 0050 rule 6); NaN in a fill region and on the trailing-edge
        bond, which is on no run of the field.
    stations:
        The section mesh of each station, with its own node records (run, ``t``, stack
        entry and fraction), in its own numbering.
    station_node:
        ``(len(z), section nodes)`` per station, the node of that station's mesh in
        :attr:`stations` that each node of :attr:`section` is, or ``-1`` (a fill node, or
        a node of a web that is absent at the station).
    collapsed:
        Per element, true for a wedge with one edge shut to a node (a repeated node): a
        core element beside a row line that closes where a sub-layer stops (``layers=``).
        Its Jacobian is positive inside and zero on the shut edge.
    build:
        The build's provenance record (see :meth:`provenance_record`).
    """

    z: np.ndarray
    nodes: np.ndarray
    elements: tuple[np.ndarray, ...]
    kinds: tuple[str, ...]
    bay: np.ndarray
    section_element: np.ndarray
    section: SectionSolidMesh
    node_station: np.ndarray
    node_section: np.ndarray
    node_shell: np.ndarray
    region: tuple[str, ...] = ()
    region_kind: tuple[str, ...] = ()
    layer: tuple[str, ...] = ()
    e1: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))
    e3: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))
    stations: tuple[SectionSolidMesh, ...] = ()
    station_node: np.ndarray = field(default_factory=lambda: np.zeros((0, 0), int))
    collapsed: np.ndarray = field(default_factory=lambda: np.zeros(0, bool))
    build: Any = None

    FIELD_FRAMES: ClassVar[dict] = {
        "z": ("blade", "scalar"), "nodes": ("blade", "point"), "elements": (None, "scalar"),
        "bay": (None, "scalar"), "section_element": (None, "scalar"), "node_station": (None, "scalar"),
        "node_section": (None, "scalar"), "node_shell": (None, "scalar"), "station_node": (None, "scalar"),
        "collapsed": (None, "scalar"),
        "e1": ("xyz", "vector"), "e3": ("xyz", "vector"),
    }
    FIELD_ATLAS: ClassVar[dict] = {"E": "basis"}

    def provenance_record(self) -> Any:
        """The :class:`~implicit_geometry_kernel.provenance.Provenance` of this mesh (decision 0047).

        :func:`layered_solid_mesh` makes it while it builds the mesh, with the events of
        the build (the section meshes' clamps) and the blade's geometry digest at the
        stations as its inputs digest. A mesh made another way gets one on first call.
        """
        if self.build is None:
            from implicit_geometry_kernel.provenance import collect_provenance

            object.__setattr__(self, "build", collect_provenance("layered_solid_mesh"))
        return self.build.with_details(n_nodes=self.n_nodes, n_elements=self.n_elements,
                                       n_stations=int(len(self.z)))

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
        return int(len(self.elements))

    @property
    def basis(self) -> np.ndarray:
        """Each element's wall frame E, ``(E, 3, 3)``, rows ``e1``, ``e3 x e1``, ``e3`` in ``xyz``; NaN where unset."""
        return np.stack([self.e1, np.cross(self.e3, self.e1), self.e3], axis=1)

    def volumes(self) -> np.ndarray:
        """``(E,)`` each element's volume through its own shape functions (all its nodes), m^3."""
        out = np.zeros(self.n_elements)
        for k, (el, kind) in enumerate(zip(self.elements, self.kinds)):
            X = self.nodes[np.asarray(el, int)]
            pts, w = _RULES[kind]
            out[k] = float(sum(wi * np.linalg.det(X.T @ _dshape(kind, p)) for p, wi in zip(pts, w)))
        return out

    def min_jacobian(self) -> np.ndarray:
        """``(E,)`` the least Jacobian determinant of each element's corner map at its Gauss points."""
        out = np.zeros(self.n_elements)
        for k, (el, kind) in enumerate(zip(self.elements, self.kinds)):
            if kind.startswith("Penta"):   # the corner map is valid exactly when its two halves are (R15.2)
                out[k] = float(min(np.min(_detj(half)) for half in penta10_halves(self.nodes[np.asarray(el[:10], int)])))
                continue
            nc = 8 if kind.startswith("Hex") else 6
            out[k] = float(np.min(_detj(self.nodes[np.asarray(el[:nc], int)])))
        return out

    def shell_closure(self, shell: Any) -> np.ndarray:
        """Distance from each shell node to the solid column under it, metres (decision 0050 rule 12).

        A column is the solid's nodes that name one shell node in :attr:`node_shell`,
        through the wall; the distance is from the shell node to the polyline through
        them. NaN for a shell node with no column (:attr:`node_shell` says which have).

        Parameters
        ----------
        shell:
            The :class:`~implicit_geometry_kernel.mesh.ShellMesh` the solid was built on.

        Returns
        -------
        numpy.ndarray
            ``(shell nodes,)`` distances.
        """
        P = np.asarray(shell.nodes, float)
        out = np.full(len(P), np.nan)
        order = np.argsort(self.node_shell, kind="stable")
        ids = self.node_shell[order]
        starts = np.flatnonzero(np.r_[True, ids[1:] != ids[:-1]])
        for lo, hi in zip(starts, np.r_[starts[1:], len(ids)]):
            q = int(ids[lo])
            if q < 0:
                continue
            X = self.nodes[order[lo:hi]]
            if len(X) == 1:
                out[q] = float(np.linalg.norm(X[0] - P[q]))
                continue
            # order the column along its own longest direction, then the nearest segment
            axis = X[int(np.argmax(np.linalg.norm(X - X[0], axis=1)))] - X[0]
            X = X[np.argsort((X - X[0]) @ axis)]
            a, b = X[:-1], X[1:]
            ab = b - a
            t = np.clip(np.einsum("ij,ij->i", P[q] - a, ab) / np.maximum(np.einsum("ij,ij->i", ab, ab), _TINY), 0.0, 1.0)
            out[q] = float(np.min(np.linalg.norm(a + t[:, None] * ab - P[q], axis=1)))
        return out

    def _levels(self) -> tuple[np.ndarray, np.ndarray]:
        """Per node: its bay's lower station, and whether it is a spanwise mid-side node."""
        mid = self.node_station < 0
        lower = np.where(mid, np.searchsorted(self.z, self.nodes[:, 2]) - 1, self.node_station)
        return lower.astype(int), mid

    def _on_section(self, k: int, values: np.ndarray) -> np.ndarray:
        """``values`` on station ``k``'s own nodes, in :attr:`section`'s numbering; NaN where it has none."""
        idx = self.station_node[k]
        out = np.full((self.section.n_nodes, values.shape[1]), np.nan)
        out[idx >= 0] = values[idx[idx >= 0]]
        return out

    def _per_level(self, at_station: Any, at_middle: Any) -> np.ndarray:
        """``(N, 2)`` a section quantity on every node: stations by ``at_station(k)``, mid-side nodes by ``at_middle(k)``."""
        if len(self.stations) != len(self.z):
            raise ValueError("this mesh carries no station records")
        lower, mid = self._levels()
        out = np.full((self.n_nodes, 2), np.nan)
        for k in range(len(self.z)):
            sel = np.flatnonzero((lower == k) & ~mid)
            if sel.size:
                out[sel] = at_station(k)[self.node_section[sel]]
            sel = np.flatnonzero((lower == k) & mid)
            if sel.size:
                out[sel] = at_middle(k)[self.node_section[sel]]
        return out

    def node_positions(self, blade_field: Any, reference: Any = None) -> np.ndarray:
        """``(N, 3)`` the nodes carried onto ``blade_field`` by their records (decision 0050 rules 1 and 10).

        Each wall node has its station's record (run, ``t``, stack entry and fraction: see
        ``SectionSolidMesh.node_positions`` in
        ``implicit_geometry_kernel.mesh.solid.section``),
        and moves by the difference of two readings of that record, so what a record
        cannot place exactly (a node on a cap's slanted end face, a trailing-edge tip)
        cancels:

        - a station node moves by its record read on ``blade_field`` less the same
          record read on ``reference``, both at its station. With no ``reference`` it
          keeps its place: the section meshes are the stations' own;
        - a spanwise mid-side node moves by its two stations' records read on
          ``blade_field`` at the bay's middle ``z``, less the middle of each record's
          chord between the two stations on ``reference`` (their mean). With no
          ``reference`` this is the field's own bulge between two stations (the twist
          and the taper inside a bay), where :attr:`nodes` has the chord; the mean of
          the two records is second order in the bay length.

        A node with no record (a fill node, the trailing-edge bond, a web's node where
        the web is absent) takes the discrete harmonic extension of the wall's move.
        ``z`` is kept.

        Parameters
        ----------
        blade_field:
            The blade's :class:`~implicit_geometry_kernel.blade.field.BladeField`.
        reference:
            The field the mesh was built on, when ``blade_field`` is another (a changed
            design of the same topology); default ``blade_field`` itself.

        Returns
        -------
        numpy.ndarray
            ``(N, 3)`` blade coordinates, metres.
        """
        base, Z = self.section, self.z
        ref = blade_field if reference is None else reference
        placed: dict[tuple[int, int, float], np.ndarray] = {}

        def place(which: int, k: int, zz: float) -> np.ndarray:
            key = (which, k, float(zz))
            if key not in placed:
                fld = blade_field if which == 0 else ref
                placed[key] = self._on_section(k, self.stations[k].node_positions(fld, float(zz)))
            return placed[key]

        def at_station(k: int) -> np.ndarray:
            if reference is None:
                return np.zeros((base.n_nodes, 2))
            return _extend(base, place(0, k, Z[k]) - place(1, k, Z[k]))

        def at_middle(k: int) -> np.ndarray:
            zm = 0.5 * (Z[k] + Z[k + 1])
            move = [place(0, j, zm) - 0.5 * (place(1, j, Z[k]) + place(1, j, Z[k + 1])) for j in (k, k + 1)]
            return _extend(base, 0.5 * (move[0] + move[1]))

        out = np.array(self.nodes, float)
        out[:, :2] += self._per_level(at_station, at_middle)
        return out

    def node_velocities(self, derivative: Any) -> np.ndarray:
        """``(N, 3)`` ``dX/dp`` of every node for a blade parameter (decisions 0045 and 0050 rule 10).

        The central difference of :meth:`node_positions` on the derivative's two
        neighbouring fields, at fixed records: the topology is fixed and no mesh is
        rebuilt. The ``z`` component is zero (the stations stay).

        Parameters
        ----------
        derivative:
            The :class:`~implicit_geometry_kernel.blade.field.FieldDerivative` of the
            blade field (``BladeField.derivative(name)``).

        Returns
        -------
        numpy.ndarray
            ``(N, 3)`` metres per unit of the parameter.
        """
        plus = self.node_positions(derivative.plus, reference=derivative.base)
        minus = self.node_positions(derivative.minus, reference=derivative.base)
        return (plus - minus) / (2.0 * float(derivative.step))

    def span_rates(self, blade_field: Any, step: float | None = None) -> tuple[np.ndarray, np.ndarray]:
        """``(dX/dz, d2X/dz2)``, each ``(N, 3)``: every node's first and second span rates at its record.

        The section mesh's rates (``SectionSolidMesh.span_rates`` in
        ``implicit_geometry_kernel.mesh.solid.section``) at
        each station, at fixed record; a spanwise mid-side node takes the mean of the
        rates at the bay's middle ``z`` at its two stations' records. Nodes with no
        record take the harmonic extension. The ``z`` components are 1 and 0.

        Parameters
        ----------
        blade_field:
            The blade's :class:`~implicit_geometry_kernel.blade.field.BladeField`.
        step:
            The difference step in ``z``, metres; the section mesh's default if omitted.

        Returns
        -------
        tuple of numpy.ndarray
            The first and second rates, ``(N, 3)`` each.
        """
        base, Z = self.section, self.z
        memo: dict[tuple[int, float], tuple[np.ndarray, np.ndarray]] = {}

        def rates(k: int, zz: float) -> tuple[np.ndarray, np.ndarray]:
            key = (k, float(zz))
            if key not in memo:
                first, second = replace(self.stations[k], z=float(zz)).span_rates(blade_field, step)
                has = self._on_section(k, self.stations[k].node_positions(blade_field, float(zz)))
                known = np.isfinite(has).all(axis=1)[:, None]
                memo[key] = (np.where(known, self._on_section(k, first), np.nan),
                             np.where(known, self._on_section(k, second), np.nan))
            return memo[key]

        out = []
        for order in (0, 1):
            def at_station(k: int, order: int = order) -> np.ndarray:
                return _extend(base, rates(k, Z[k])[order])

            def at_middle(k: int, order: int = order) -> np.ndarray:
                zm = 0.5 * (Z[k] + Z[k + 1])
                return _extend(base, 0.5 * (rates(k, zm)[order] + rates(k + 1, zm)[order]))

            xy = self._per_level(at_station, at_middle)
            out.append(np.column_stack([xy, np.full(self.n_nodes, 1.0 - order)]))
        return out[0], out[1]

    def region_volumes(self) -> dict[str, float]:
        """Volume of each region, m^3."""
        vol = self.volumes()
        out: dict[str, float] = {}
        for name, v in zip(self.region, vol):
            out[name] = out.get(name, 0.0) + float(v)
        return out


# ------------------------------------------------------------------ corner maps
_G = 1.0 / np.sqrt(3.0)
_HEX_GAUSS = np.array([(x, y, z) for z in (-_G, _G) for y in (-_G, _G) for x in (-_G, _G)])
_HEX_C = np.array([(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1),
                   (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)], float)
_TRI_GAUSS = np.array([(1 / 6, 1 / 6), (2 / 3, 1 / 6), (1 / 6, 2 / 3)])
_WEDGE_GAUSS = np.array([(r, s, z) for z in (-_G, _G) for r, s in _TRI_GAUSS])


def _shape(kind: str, p: np.ndarray) -> np.ndarray:
    """Shape functions of a ``Hex8``, ``Hex20``, ``Wedge6`` or ``Wedge15`` at ``p`` (node order of :class:`LayeredSolidMesh`)."""
    x, y, z = p
    if kind.startswith("Penta"):
        point = (float(np.real(x)), float(np.real(y)), float(np.real(z)))
        return (penta10_shape if kind == "Penta10" else penta25_shape)(*point)[0]
    if kind == "Hex8":
        return 0.125 * (1 + _HEX_C[:, 0] * x) * (1 + _HEX_C[:, 1] * y) * (1 + _HEX_C[:, 2] * z)
    if kind == "Hex20":
        N = np.empty(20, dtype=np.result_type(x, float))
        for i, (a, b, c) in enumerate(_HEX20):
            if i < 8:
                N[i] = 0.125 * (1 + a * x) * (1 + b * y) * (1 + c * z) * (a * x + b * y + c * z - 2)
            elif a == 0:
                N[i] = 0.25 * (1 - x * x) * (1 + b * y) * (1 + c * z)
            elif b == 0:
                N[i] = 0.25 * (1 + a * x) * (1 - y * y) * (1 + c * z)
            else:
                N[i] = 0.25 * (1 + a * x) * (1 + b * y) * (1 - z * z)
        return N
    lam = np.array([1 - x - y, x, y])
    if kind == "Wedge6":
        return np.concatenate([lam * 0.5 * (1 - z), lam * 0.5 * (1 + z)])
    N = np.empty(15, dtype=np.result_type(x, float))
    for h, c in ((0, -1.0), (1, 1.0)):
        for i in range(3):
            N[3 * h + i] = 0.5 * lam[i] * ((2 * lam[i] - 1) * (1 + c * z) - (1 - z * z))
            j = (i + 1) % 3
            N[6 + 3 * h + i] = 2.0 * lam[i] * lam[j] * (1 + c * z)
    N[12:15] = lam * (1 - z * z)
    return N


_STEP = float(np.sqrt(np.finfo(float).tiny))  # complex step: no subtraction, so as small as the format holds


def _dshape(kind: str, p: np.ndarray) -> np.ndarray:
    """``(n, 3)`` derivatives of the shape functions at ``p``, by the complex step (exact to round-off for polynomials)."""
    if kind.startswith("Penta"):   # piecewise: the element gives its own derivatives (R15.4, R15.6)
        return (penta10_shape if kind == "Penta10" else penta25_shape)(float(p[0]), float(p[1]), float(p[2]))[1]
    out = np.empty((len(_shape(kind, p)), 3))
    for d in range(3):
        q = np.asarray(p, complex).copy()
        q[d] += 1j * _STEP
        out[:, d] = _shape(kind, q).imag / _STEP
    return out


_HEX20 = np.vstack([_HEX_C, [(0, -1, -1), (1, 0, -1), (0, 1, -1), (-1, 0, -1), (0, -1, 1), (1, 0, 1), (0, 1, 1),
                             (-1, 0, 1), (-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0)]]).astype(float)
_G3 = (np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)]), np.array([5.0, 8.0, 5.0]) / 9.0)
_TRI6 = (np.array([(0.445948490915965, 0.445948490915965), (0.108103018168070, 0.445948490915965),
                   (0.445948490915965, 0.108103018168070), (0.091576213509771, 0.091576213509771),
                   (0.816847572980459, 0.091576213509771), (0.091576213509771, 0.816847572980459)]),
         0.5 * np.array([0.223381589678011] * 3 + [0.109951743655322] * 3))
_HEX_RULE = ([np.array([a, b, c]) for c in _G3[0] for b in _G3[0] for a in _G3[0]],
             [wa * wb * wc for wc in _G3[1] for wb in _G3[1] for wa in _G3[1]])
_WEDGE_RULE = ([np.array([r, s, c]) for c in _G3[0] for r, s in _TRI6[0]],
               [wt * wc for wc in _G3[1] for wt in _TRI6[1]])
_PENTA_RULE = (list(penta10_rule()[0]), list(penta10_rule()[1]))
_RULES = {"Hex8": _HEX_RULE, "Hex20": _HEX_RULE, "Wedge6": _WEDGE_RULE, "Wedge15": _WEDGE_RULE, "Penta10": _PENTA_RULE,
          "Penta25": (list(penta25_rule()[0]), list(penta25_rule()[1]))}


def _weights(nc: int) -> np.ndarray:
    return np.ones(8) if nc == 8 else np.full(6, 1.0 / 6.0)


def _detj(X: np.ndarray) -> np.ndarray:
    """Jacobian determinants of the corner map of a hexahedron (8) or wedge (6) at its Gauss points."""
    out = []
    if len(X) == 8:
        for x, y, z in _HEX_GAUSS:
            d = np.empty((8, 3))
            for i, (a, b, c) in enumerate(_HEX_C):
                d[i] = 0.125 * np.array([a * (1 + b * y) * (1 + c * z), b * (1 + a * x) * (1 + c * z),
                                         c * (1 + a * x) * (1 + b * y)])
            out.append(np.linalg.det(X.T @ d))
        return np.asarray(out)
    for r, s, z in _WEDGE_GAUSS:
        tri = np.array([1 - r - s, r, s])
        dtri = np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]])
        d = np.empty((6, 3))
        for i in range(3):
            for lo, c in ((0, -1.0), (3, 1.0)):
                zz = 0.5 * (1 + c * z)
                d[lo + i] = [dtri[i, 0] * zz, dtri[i, 1] * zz, tri[i] * 0.5 * c]
        out.append(np.linalg.det(X.T @ d))
    return np.asarray(out)


def _core_folds(base: SectionSolidMesh, X: np.ndarray, canon: np.ndarray) -> bool:
    """A core triangle of ``base`` is inside out at the positions ``X`` (one whose nodes have closed is not counted)."""
    for el, rk in zip(base.elements, base.region_kind):
        if rk != "core":
            continue
        c = [int(i) for i in el[:3]]
        if len({int(canon[i]) for i in c}) < 3:
            continue
        P = X[c]
        if (P[1, 0] - P[0, 0]) * (P[2, 1] - P[0, 1]) - (P[2, 0] - P[0, 0]) * (P[1, 1] - P[0, 1]) <= 0.0:
            return True
    return False


def _relax_cores(base: SectionSolidMesh, X: np.ndarray, sweeps: int = 200) -> np.ndarray:
    """``X`` with the cores' own nodes at the mean of their neighbours (Laplace's equation on the triangles' graph).

    Where a row line has closed, wall nodes slide along a core's edge by a sub-layer's
    thickness, which is the size of the core's triangles there; carrying the triangles
    with the wall's displacement can then fold one. The equilibrium positions depend on
    the wall alone. Mid-side nodes of the triangles go to their edges' middles.
    """
    X = np.array(X, float)
    ident = base.node_ident
    corners: dict[int, set[int]] = {}
    mids: dict[int, tuple[int, int]] = {}
    for el, kind, rk in zip(base.elements, base.kinds, base.region_kind):
        if rk != "core":
            continue
        c = [int(i) for i in el[:3]]
        for i in range(3):
            a, b = c[i], c[(i + 1) % 3]
            corners.setdefault(a, set()).add(b)
            corners.setdefault(b, set()).add(a)
            if len(el) > 3:
                mids[int(el[3 + i])] = (a, b)
    own = [i for i in corners if ident[i] is None]
    near = [np.asarray(sorted(corners[i]), int) for i in own]
    for _ in range(sweeps):
        for i, nb in zip(own, near):
            X[i] = X[nb].mean(axis=0)
    for m, (a, b) in mids.items():
        if ident[m] is None:
            X[m] = 0.5 * (X[a] + X[b])
    return X


def _closed_edge(c: Sequence[int], ms: Sequence[int] | None, lo: Sequence[int], hi: Sequence[int], k: int,
                 at: Any, mid: Any, X: np.ndarray) -> tuple[list[int], str] | None:
    """The wedge a swept quadrilateral is where one of its edges has shut to a node at both stations.

    ``lo`` and ``hi`` are its corners' nodes at stations ``k`` and ``k + 1``; at one of
    them it is a triangle (two neighbouring corners are one node) and at the other that
    triangle, or less (the wedge then has an edge shut, which the caller flags).
    ``None`` when the corners have closed any other way.
    """
    tri_at = lo if len(set(lo)) == 3 else hi
    same = [i for i in range(4) if tri_at[i] == tri_at[(i + 1) % 4]]
    if len(same) != 1:
        return None
    drop = (same[0] + 1) % 4
    other = hi if tri_at is lo else lo
    if other[same[0]] != other[drop]:
        return None
    keep = [i for i in range(4) if i != drop]
    conn = [lo[i] for i in keep] + [hi[i] for i in keep]
    if ms is not None:
        # the triangle's edges are the quadrilateral's three that have not shut
        edges = [(keep[0], keep[1]), (keep[1], keep[2]), (keep[2], keep[0])]
        of_edge = {frozenset((i, (i + 1) % 4)): ms[i] for i in range(4)}

        def edge_mid(p: int, q: int) -> int:
            if frozenset((p, q)) in of_edge:
                return of_edge[frozenset((p, q))]
            # across the dropped corner: the edge from it
            p2, q2 = (drop if p == same[0] else p), (drop if q == same[0] else q)
            return of_edge[frozenset((p2, q2))]

        mids = [edge_mid(p, q) for p, q in edges]
        conn += [int(at(k, m)) for m in mids] + [int(at(k + 1, m)) for m in mids] + [int(mid(k, c[i])) for i in keep]
    if float(np.min(_detj(X[np.asarray(conn[:6], int)]))) < 0.0:
        order = [0, 2, 1, 3, 5, 4] + ([8, 7, 6, 11, 10, 9, 12, 14, 13] if ms is not None else [])
        conn = [conn[i] for i in order]
    return conn, ("Wedge15" if ms is not None else "Wedge6")


def _closed_hex(c: Sequence[int], ms: Sequence[int] | None, lo: Sequence[int], hi: Sequence[int], k: int,
                at: Any, mid: Any, el: Any, X: np.ndarray) -> tuple[list[int], str] | None:
    """The wedge a swept quadrilateral is where one of its two row lines' ends has closed at one station.

    ``lo`` and ``hi`` are its corners' nodes at stations ``k`` and ``k + 1``; at one of
    them two opposite edges have each shut to a node. The wedge's triangles stand on
    those two edges at the open station, each with its node at the other. ``None`` when
    the corners have closed any other way.
    """
    open_, shut, ko, ks = (lo, hi, k, k + 1) if len(set(hi)) < 4 else (hi, lo, k + 1, k)
    if len(set(open_)) < 4 or len(set(shut)) != 2:
        return None
    if shut[0] == shut[3] and shut[1] == shut[2]:
        tris = [(0, 3), (1, 2)]
    elif shut[0] == shut[1] and shut[3] == shut[2]:
        tris = [(0, 1), (3, 2)]
    else:
        return None
    (a0, a1), (b0, b1) = tris
    corners = [open_[a0], open_[a1], shut[a0], open_[b0], open_[b1], shut[b0]]
    conn = list(corners)
    if ms is not None:
        edge = {frozenset((c[i], c[(i + 1) % 4])): ms[i] for i in range(4)}

        def section(i: int, j: int, station: int) -> int:
            return int(at(station, edge[frozenset((c[i], c[j]))]))

        tri_mids = [[section(p, q, ko), mid(k, c[q]), mid(k, c[p])] for p, q in tris]
        conn += tri_mids[0] + tri_mids[1] + [section(a0, b0, ko), section(a1, b1, ko), section(a0, b0, ks)]
    if float(np.min(_detj(X[np.asarray(conn[:6], int)]))) < 0.0:
        # the other way round: swap the second and third corners of both triangles
        order = [0, 2, 1, 3, 5, 4] + ([8, 7, 6, 11, 10, 9, 12, 14, 13] if ms is not None else [])
        conn = [conn[i] for i in order]
    return conn, ("Wedge15" if ms is not None else "Wedge6")


def _join_prisms(wedges: Sequence[tuple[int, int, list[tuple[int, int, int]], int]], elements: list[np.ndarray],
                 kinds: list[str], bays: Sequence[int], sec_el: Sequence[int], layer: Sequence[str],
                 region: Sequence[str], base: SectionSolidMesh, X: np.ndarray) -> set[int]:
    """Under a five-node shell element, join each wall row's wedge and hexahedron into one prism (R15.4).

    The column that ends there has closed onto the line beside it, which makes the
    row between them a wedge; the row on its other side is a hexahedron with a face
    on the same two nodes of the column and the two it closed onto. The two are one
    ten-node prism: the transition quadrilateral on the row's inner face and on its
    outer face. ``wedges`` gives, per such wedge, its place in ``elements``, its bay,
    per depth ``(node of the line that stays, node of the column that ends, node both
    are at the narrow station)``, and its section element. The hexahedron's entry
    becomes the prism (``elements`` and ``kinds`` are changed in place); returns the
    wedges' places, to be dropped. A wedge with no such hexahedron in its own row
    stays a wedge.
    """
    sides: dict[tuple[int, frozenset[int]], tuple[int, int, int]] = {}
    for i, (el, kd) in enumerate(zip(elements, kinds)):
        if kd in ("Hex8", "Hex20"):
            for j in range(4):
                j2 = (j + 1) % 4
                sides[bays[i], frozenset(int(x) for x in (el[j], el[j2], el[4 + j], el[4 + j2]))] = (i, j, j2)
    dropped: set[int] = set()
    taken: set[int] = set()
    for i_w, k, trip, e in wedges:
        (l_a, m_a, s_a), (l_b, m_b, s_b) = trip
        found = sides.get((k, frozenset((m_a, m_b, s_a, s_b))))
        if found is None or found[0] in taken:
            continue
        i_h, j, j2 = found
        if (layer[i_h], region[i_h], int(base.sublayer[sec_el[i_h]])) != (layer[i_w], region[i_w], int(base.sublayer[e])):
            continue
        hexa = [int(x) for x in elements[i_h]]
        far = []
        for m_p, s_p in ((m_a, s_a), (m_b, s_b)):
            # the hexahedron's corner at the ending column and this depth, and the one beside it
            jm = next(q for q in (j, j2) if {m_p, s_p} == {hexa[q], hexa[4 + q]})
            jn = (jm - 1) % 4 if (jm + 1) % 4 in (j, j2) else (jm + 1) % 4
            far.append((hexa[jn], hexa[4 + jn]) if hexa[jm] == m_p else (hexa[4 + jn], hexa[jn]))
        conn = [l_a, m_a, far[0][0], far[0][1], s_a, l_b, m_b, far[1][0], far[1][1], s_b]
        if float(np.linalg.det(X[np.asarray(conn, int)].T @ _dshape("Penta10", np.array([0.5, 0.0, 0.0])))) < 0.0:
            conn = conn[5:] + conn[:5]
        if kinds[i_h] == "Hex20":
            # the mid-side nodes of the prism's edges, from the two elements' own (the one
            # on the edge they shared, inside the prism's face, is no node of it)
            wedge = [int(x) for x in elements[i_w]]
            mids: dict[frozenset[int], int] = {}
            for t in (0, 3):
                for q in range(3):
                    mids[frozenset((wedge[t + q], wedge[t + (q + 1) % 3]))] = wedge[6 + t + q]
            for q in range(3):
                mids[frozenset((wedge[q], wedge[3 + q]))] = wedge[12 + q]
            for q in range(4):
                q2 = (q + 1) % 4
                mids[frozenset((hexa[q], hexa[q2]))] = hexa[8 + q]
                mids[frozenset((hexa[4 + q], hexa[4 + q2]))] = hexa[12 + q]
                mids[frozenset((hexa[q], hexa[4 + q]))] = hexa[16 + q]
            conn += [mids[frozenset((conn[f + q], conn[f + (q + 1) % 5]))] for f in (0, 5) for q in range(5)]
            conn += [mids[frozenset((conn[q], conn[5 + q]))] for q in range(5)]
        elements[i_h] = np.asarray(conn, int)
        kinds[i_h] = "Penta10" if len(conn) == 10 else "Penta25"
        taken.add(i_h)
        dropped.add(i_w)
    return dropped


# ------------------------------------------------------------------ builder
def _shell_columns(shell: Any, geo: Any) -> dict[float, tuple[list[tuple[int, float]], dict[str, list[tuple[int, float]]]]]:
    """Per shell station: its loop nodes ``(node, a)`` and per web ``(node, distance along the web)``."""
    from implicit_geometry_kernel.mesh.shell.fields import RUN_SURFACES, node_parameters

    host, arc = node_parameters(shell, geo)
    nodes = np.asarray(shell.nodes, float)
    stations = np.asarray(sorted(set(float(z) for z in shell.stations)), float)
    out: dict[float, tuple[list[tuple[int, float]], dict[str, list[tuple[int, float]]]]] = {
        float(z): ([], {}) for z in stations}
    offsets: dict[float, dict[str, float]] = {}
    origin = getattr(shell, "node_origin", None)
    # a column stands on the skin loop or on a web: a node on the trailing-edge bond
    # only, or inside a face, carries none
    members = {p for p, s in zip(shell.partition, shell.surface) if s in RUN_SURFACES[:2]}
    for i, (h, a) in enumerate(zip(host, arc)):
        if h != "loop" and h not in members:
            continue
        if not h or not np.isfinite(a) or (origin is not None and origin[i] == "transition"):
            continue    # (a node between stations, where a column count changes, is on no station)
        z = float(stations[int(np.argmin(np.abs(stations - nodes[i, 2])))])
        if h == "loop":
            out[z][0].append((i, float(a)))
        else:
            off = offsets.get(z)
            if off is None:
                off = offsets[z] = {k: float(v[0]) for k, v in geo.section_at(z).shell_graph().arc_intervals().items()}
            out[z][1].setdefault(h, []).append((i, float(a) - off.get(h, 0.0)))
    # the shell numbers every station's ring alike, so a column's place in this order is
    # its name along the span
    for loop, webs in out.values():
        loop.sort()
        for v in webs.values():
            v.sort()
    return out


def _column_tracks(shell: Any, cols: dict, Z: np.ndarray
                   ) -> tuple[list[dict[int, int]], list[dict[str, list[int]]], list[dict[str, dict[int, int]]]]:
    """Follow the shell's columns along the span where their number changes (decision 0052 rule 2).

    With ``transitions="pentagon"`` the shell changes a segment's column count by one
    in a five-node element: the middle node of its wide side is a column that ends on
    that station, between two that run on. A column is the chain of station nodes
    joined by element edges; one that is not at a station has closed there onto the
    column of the wide side's first node. ``cols`` is rewritten so that every station lists every loop
    column in one order, a column that is not there with the shell node and place of
    the one it has closed onto. Returns, per station: that loop column by each loop
    column that is not there; per web the numbers of its columns that are there (in
    the order ``cols`` has them); and per web, by each of its columns that is not
    there, the way along the web (+1 or -1) to the line it has closed onto. All empty
    where no count changes.
    """
    K = len(Z)
    origin = getattr(shell, "node_origin", None)
    none: tuple[list[dict[int, int]], list[dict[str, list[int]]], list[dict[str, dict[int, int]]]] = (
        [{} for _ in range(K)], [{} for _ in range(K)], [{} for _ in range(K)])
    # a five-node element of the shell (a count that changes by one): by its middle node,
    # the three nodes on its wide station and the two on its narrow one (R15)
    pent_mid: dict[int, list[tuple[tuple[int, ...], tuple[int, ...]]]] = {}
    rows_of = getattr(shell, "pentagon_rows", None)
    if rows_of is not None:
        for i, el in enumerate(shell.elements):
            if len(el) == 5:
                wide, narrow = rows_of(i)
                pent_mid.setdefault(int(wide[1]), []).append((tuple(int(x) for x in wide), tuple(int(x) for x in narrow)))
    if origin is not None and "transition" in origin:
        # Columns that end on nodes inside a bay (the all-quad three-to-one pattern) would
        # leave wedges in the wall, which disturb the stress there: not followed.
        raise TopologyChangeError(
            "the shell mesh changes its column counts in three-to-one bays, with nodes inside the bay; the layered "
            'solid follows counts that change in five-node elements (shell_mesh(..., transitions="pentagon")) or a '
            "shell of one count (mesh.column_shell_mesh)")
    if not pent_mid:
        return none
    nbrs: dict[int, set[int]] = {}
    for el in shell.elements:
        c = [int(i) for i in el]
        for a, b in zip(c, c[1:] + c[:1]):
            nbrs.setdefault(a, set()).add(b)
            nbrs.setdefault(b, set()).add(a)

    def follow(lists: list[list[tuple[int, float]] | None], what: str) -> tuple[list[dict[int, int]], dict[tuple[int, int], int]]:
        """The columns of one host as ``{station: place in its list}``, first station first."""
        where = {int(n): (k, q) for k, lst in enumerate(lists) if lst is not None for q, (n, _) in enumerate(lst)}
        parent = {key: key for key in where.values()}

        def find(x: tuple[int, int]) -> tuple[int, int]:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for n, (k, q) in where.items():
            for m in nbrs.get(n, ()):
                if m in where and where[m][0] == k + 1:
                    parent[find(where[m])] = find((k, q))
        groups: dict[tuple[int, int], dict[int, int]] = {}
        for k, q in where.values():
            at = groups.setdefault(find((k, q)), {})
            if k in at:
                raise TopologyChangeError(
                    f"two columns of {what} in the shell mesh at z = {Z[k]:.6g} run on to one column of the next "
                    "station; the layered solid follows a column count that changes in the shell's five-node elements only")
            at[k] = q
        tracks = sorted(groups.values(), key=lambda at: (min(at), at[min(at)]))
        for at in tracks:
            if sorted(at) != list(range(min(at), max(at) + 1)):
                raise TopologyChangeError(f"a column of {what} in the shell mesh ends and starts again along the chunk; "
                                          "the layered solid does not follow that")
        return tracks, {(k, q): t for t, at in enumerate(tracks) for k, q in at.items()}

    def beside(n: int, where: Mapping[int, int]) -> int | None:
        """The column of the next station that the column ending at node ``n`` closes onto
        (``where`` numbers that station's nodes): its five-node element's first one."""
        for _, narrow in pent_mid.get(n, ()):
            if narrow[0] in where:
                return where[narrow[0]]
        return None

    # the loop
    loops = [cols[float(z)][0] for z in Z]
    tracks, track_of = follow(list(loops), "the loop")
    host: list[dict[int, int]] = [{} for _ in range(K)]
    for t, at in enumerate(tracks):
        lo, hi = min(at), max(at)
        for k_from, ks in ((hi, range(hi + 1, K)), (lo, range(lo - 1, -1, -1))):
            near: int | None = None
            for k in ks:
                if near is None:
                    near = beside(int(loops[k_from][at[k_from]][0]),
                                  {int(n): track_of[k, q] for q, (n, _) in enumerate(loops[k])})
                if near is None:
                    raise TopologyChangeError(
                        f"a loop column of the shell mesh that is at z = {Z[k_from]:.6g} and not at {Z[k]:.6g} ends "
                        "in no five-node element of the shell; the layered solid does not follow that")
                host[k][t] = near
    # a column that has closed onto one that has closed is on the one that is there
    for k in range(K):
        for t in list(host[k]):
            seen = {t}
            while host[k][t] in host[k]:
                if host[k][t] in seen:
                    raise TopologyChangeError(f"loop columns of the shell mesh close onto each other at z = {Z[k]:.6g}")
                seen.add(host[k][t])
                host[k][t] = host[k][host[k][t]]
    # the webs: a column's way along the web to what it closed onto
    web_ids: list[dict[str, list[int]]] = [{} for _ in range(K)]
    web_way: list[dict[str, dict[int, int]]] = [{} for _ in range(K)]
    for web in sorted({w for z in Z for w in cols[float(z)][1]}):
        lists = [cols[float(z)][1].get(web) for z in Z]
        # (a web with no column between its feet at a station is there with an empty list)
        on = [k for k, z in enumerate(Z) if web in cols[float(z)][1]]
        w_tracks, w_of = follow(lists, f"web {web!r}")
        for k in on:
            web_ids[k][web] = [w_of[k, q] for q in range(len(lists[k] or ()))]
        d_of = {int(n): float(d) for lst in lists if lst is not None for n, d in lst}
        for t, at in enumerate(w_tracks):
            lo, hi = min(at), max(at)
            for k_from, ks in ((hi, range(hi + 1, K)), (lo, range(lo - 1, -1, -1))):
                n = int((lists[k_from] or [])[at[k_from]][0])
                if n not in pent_mid:
                    for k in ks:
                        raise TopologyChangeError(
                            f"a column of web {web!r} in the shell mesh that is at z = {Z[k_from]:.6g} and not at "
                            f"{Z[k]:.6g} ends in no five-node element of the shell; the layered solid does not "
                            "follow that")
                    continue
                # toward its first neighbour on the wide side, as on the loop
                wide = pent_mid[n][0][0]
                if wide[0] in d_of:
                    way = 1 if d_of[wide[0]] > d_of[n] else -1
                elif wide[2] in d_of:
                    way = -1 if d_of[wide[2]] > d_of[n] else 1
                else:
                    way = 1     # the web's one column: either end
                for k in ks:
                    web_way[k].setdefault(web, {})[t] = way
    for k, z in enumerate(Z):
        loop = loops[k]
        cols[float(z)] = ([loop[tracks[t][k]] if k in tracks[t] else loop[tracks[host[k][t]][k]]
                           for t in range(len(tracks))], cols[float(z)][1])
    return host, web_ids, web_way


def layered_solid_mesh(
    geo: Any,
    shell: Any = None,
    *,
    h: float | None = None,
    order: int = 2,
    rows_per_layer: int = 1,
    field: Any = None,
    zs: Sequence[float] | None = None,
    layers: Mapping[str, Sequence[SpanLayer]] | None = None,
) -> LayeredSolidMesh:
    """The blade's layered solid mesh on the stations and columns of its shell mesh (decision 0049; provisional, U5).

    Every station is meshed in one topology, the one of a station where every web is
    present: a web that starts or stops inside the span keeps its foot columns on the
    loop where it is absent (moved with the shell's foot line, as the shell keeps its
    persistent lines, decision 0018), its band is two triangles per quad so its end
    face matches the core's triangles, and in a bay where it is absent its elements
    are the core's. A core keeps one triangulation along the span, its interior nodes
    placed at each station by the harmonic extension of the wall.

    Parameters
    ----------
    geo:
        The :class:`~implicit_geometry_kernel.blade.BladeGeometry`.
    shell:
        Its :class:`~implicit_geometry_kernel.mesh.ShellMesh`; built with ``h`` (and ``zs``)
        when not given.
    h:
        The shell's edge length (metres) when ``shell`` is built here; also the element
        size of the cores' triangles.
    order:
        1 for ``Hex8``/``Wedge6``, 2 for ``Hex20``/``Wedge15``.
    rows_per_layer:
        Element rows through each layer.
    field:
        The :class:`~implicit_geometry_kernel.blade.BladeField` (or the blade) for the
        elements' frames ``e1``, ``e3``; default the blade's own field.
    zs:
        Stations for a shell built here.
    layers:
        ``{layer key: sub-layers}``, innermost first on a skin or a cap and from its
        first face to its last on a web: the sub-layers
        a layer of the geometry is made of along the span (:class:`SpanLayer`), each a
        row of elements. Where a sub-layer stops (a ply drop), its elements end on a
        face at that station, and the sub-layers inside it follow the geometry's own
        thickness back onto the ones outside it: the geometry's thickness law gives the
        ramp and its length, and the wedge it leaves between them (the resin pocket) is
        not meshed. Past the ramp the two share their nodes. A start is the mirror
        image. At every station the sub-layers there must add up to the layer's
        thickness in the geometry, or to less inside a ramp. For the skin's layers (give the
        same sub-layers on every skin run) and a cap's; where a cap's sub-layer stops, the
        row of the web or the core beside it closes with it (wedges; core wedges with one
        edge shut are flagged in ``collapsed``). A web stays on its mid-line and both its
        faces move: sub-layers of a web that stop at one station share the ramp, and they must
        leave the mid-line in the sub-layer it is in (R14 Section 3.6).

    Raises
    ------
    TopologyChangeError
        Where the stations cannot share one topology: no station has every web, or a
        layer or cap starts or stops, or the trailing-edge closure changes its count
        (not joined yet).
    """
    from implicit_geometry_kernel.blade.field import BladeField

    if shell is None:
        if h is None:
            raise ValueError("give the shell mesh or its edge length h")
        from implicit_geometry_kernel.mesh.shell.shell_mesh import column_shell_mesh

        # One column count along the chunk, as before the shell's counts followed the
        # width: a shell given by the caller may change its counts (R14 Section 3.5).
        shell = column_shell_mesh(geo, h=float(h), zs=zs)
    if h is None:
        h = float(getattr(getattr(shell, "recipe", None), "h", 0.0) or 0.0) or None
    from implicit_geometry_kernel.blade.digest import geometry_digest
    from implicit_geometry_kernel.provenance import capture_events, collect_provenance

    fld = field if isinstance(field, BladeField) else BladeField(field if field is not None else geo)
    with capture_events() as events:
        mesh = _build(geo, shell, h, int(order), int(rows_per_layer), fld, layers)
    record = collect_provenance(
        "layered_solid_mesh", inputs_digest=geometry_digest(geo, [float(z) for z in mesh.z]), events=events,
        details={"h": h, "order": int(order), "rows_per_layer": int(rows_per_layer),
                 "layers": {k: [(float(x.thickness), x.z_range) for x in v] for k, v in (layers or {}).items()}})
    return replace(mesh, build=record)


def _span_split(geo: Any, Z: np.ndarray, layers: Mapping[str, Sequence[SpanLayer]]
                ) -> tuple[list[dict[str, list[float]]], dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Each station's ``split`` for the section mesher and, per layer key, where each sub-layer is.

    ``split[k][key]`` are the sub-layers' thicknesses at station ``k``: its own where it
    is, nothing where it is not, and inside a ramp the gap the geometry leaves (the
    pocket) on the sub-layer that stops or starts there. ``there[key][k, j]`` is true
    where sub-layer ``j`` is at station ``k``. ``cavity[key][k, j]`` is true where the
    bay from station ``k`` has sub-layer ``j`` at one end only and the geometry steps
    there instead of ramping: the layer is as thick in the middle of the bay as at the
    end without the sub-layer, so the space beside its end face is the cavity's.
    """
    tol = DEFAULT_TOLERANCES.coincident
    splits: list[dict[str, list[float]]] = [{} for _ in Z]
    there: dict[str, np.ndarray] = {}
    gauge_at: dict[tuple[str, int], float] = {}
    for key, subs in layers.items():
        subs = list(subs)
        for x in subs:
            for end in (x.z_range or ()):
                if Z[0] + tol < float(end) < Z[-1] - tol:
                    off = float(np.min(np.abs(Z - float(end))))
                    if off > tol:
                        raise TopologyChangeError(
                            f"layer {key!r}: a sub-layer ends at z = {float(end):.6g}, which is {off:.3g} m from the "
                            "nearest station of the mesh; a drop station must be a station (give it in zs)")
        on = np.array([[x.at(float(z), tol) for x in subs] for z in Z])
        there[key] = on
        for k, z in enumerate(Z):
            graph = geo.section_at(float(z)).shell_graph()
            gauges = [float(t) for r in graph.loop for name, t in zip(r.layers, getattr(r, "layer_thicknesses_m", ()))
                      if name == key]
            on_web = not gauges
            if on_web:
                # a web's layer: the web stands on its mid-line, so its sub-layers are
                # placed about it and both its faces move where one stops
                for r in graph.webs:
                    if len(r.points) < 2:
                        continue
                    th = tuple(getattr(r, "layer_thicknesses_m", ()) or ()) or (float(r.thickness),)
                    if len(th) != len(r.layers):
                        th = tuple([float(r.thickness) / len(r.layers)] * len(r.layers))
                    gauges += [float(t) for name, t in zip(r.layers, th) if name == key]
            if not gauges:
                if any(name == key for q in Z for run in geo.section_at(float(q)).shell_graph().webs
                       for name in run.layers):
                    continue   # a web that is not at this station
                raise KeyError(f"layers: no run of the section at z = {float(z):.6g} has the layer {key!r}")
            if max(gauges) - min(gauges) > tol:
                raise ValueError(f"layer {key!r} has thicknesses from {min(gauges):.6g} to {max(gauges):.6g} m on its "
                                 f"runs at z = {float(z):.6g}; span layers need one")
            parts = [float(x.thickness) if on[k, j] else 0.0 for j, x in enumerate(subs)]
            gap = gauges[0] - sum(parts)
            if gap < -tol:
                raise ValueError(f"layer {key!r} is {gauges[0]:.6g} m thick in the geometry at z = {float(z):.6g} and its "
                                 f"sub-layers there add up to {sum(parts):.6g} m (margin {gap:.3g} m)")
            if gap > tol:
                away = [j for j in range(len(subs)) if not on[k, j]]
                if not away:
                    raise ValueError(f"layer {key!r} is {gauges[0]:.6g} m thick in the geometry at z = {float(z):.6g} and "
                                     f"its sub-layers there add up to {sum(parts):.6g} m (margin {gap:.3g} m)")
                dist = [min(abs(float(z) - float(e)) for e in subs[j].z_range or (np.inf,)) for j in away]
                near = [j for j, d in zip(away, dist) if d <= min(dist) + tol]
                room = float(sum(subs[j].thickness for j in near))
                if (len(near) > 1 and not on_web) or gap > room + tol:
                    raise TopologyChangeError(
                        f"layer {key!r}: at z = {float(z):.6g} the geometry is {gap:.3g} m thicker than the sub-layers "
                        "there, and that is not the ramp of one sub-layer (two ramps overlap, or the geometry's "
                        "ramp is longer than its drop)")
                # on a web, sub-layers that stop at one station (one on each face) share the
                # ramp in proportion to their thicknesses
                for j in near:
                    parts[j] = gap * float(subs[j].thickness) / room
            splits[k][key] = parts
            gauge_at[key, k] = float(gauges[0])
    cavity: dict[str, np.ndarray] = {}
    for key, subs in layers.items():
        on = there[key]
        cavity[key] = np.zeros((len(Z) - 1, on.shape[1]), bool)
        for k in range(len(Z) - 1):
            ends = [j for j in range(on.shape[1]) if on[k, j] != on[k + 1, j]]
            if not ends or (key, k) not in gauge_at or (key, k + 1) not in gauge_at:
                continue
            middle = _layer_gauge(geo.section_at(float(0.5 * (Z[k] + Z[k + 1]))).shell_graph(), key)
            if middle is None:
                continue
            for j in ends:
                without = gauge_at[key, k + 1] if on[k, j] else gauge_at[key, k]
                cavity[key][k, j] = abs(middle - without) <= tol
    return splits, there, cavity


def _part_points(me: Any) -> dict[tuple[str, int], tuple[np.ndarray, float]]:
    """Each part of a partial layer of mesher ``me``: its middle on the loop over the chord, and that point's arc coordinate over the loop's length."""
    L = me.loop.length
    chord = float(me.cut.chord)
    out = {}
    for label, ranges in me.partial.items():
        for j, (lo, hi) in enumerate(ranges):
            a = (float(lo) + 0.5 * ((float(hi) - float(lo)) % L)) % L
            out[label, j] = (me.loop.at(a)[0][0] / chord, a / L)
    return out


def _match_parts(a: Mapping[tuple[str, int], tuple[np.ndarray, float]],
                 b: Mapping[tuple[str, int], tuple[np.ndarray, float]]) -> dict[tuple[str, int], tuple[str, int]]:
    """The parts of ``b`` that are parts of ``a``, as ``{part of b: part of a}``.

    The section mesher numbers a layer's parts as it meets them, and the loop's origin
    is a run end that can be another at the next station, so a part is known along the
    span by where it is: its middle over the chord. A layer with as many parts in
    both sections has them in the same order round the loop, from the start that
    brings the middles nearest; with more parts in one section, each part of the other
    is the one of them at the least total distance, and the rest are not in it.
    """
    from scipy.optimize import linear_sum_assignment

    out: dict[tuple[str, int], tuple[str, int]] = {}
    for label in {key[0] for key in a} & {key[0] for key in b}:
        ka = sorted((key for key in a if key[0] == label), key=lambda key: a[key][1])
        kb = sorted((key for key in b if key[0] == label), key=lambda key: b[key][1])
        cost = np.array([[float(np.linalg.norm(b[q][0] - a[p][0])) for p in ka] for q in kb])
        n = len(ka)
        if len(kb) == n:
            shift = min(range(n), key=lambda r: sum(cost[i, (i + r) % n] for i in range(n)))
            out.update({kb[i]: ka[(i + shift) % n] for i in range(n)})
        else:
            out.update({kb[i]: ka[j] for i, j in zip(*linear_sum_assignment(cost))})
    return out


def _part_tracks(meshers: Sequence[Any]) -> list[dict[tuple[str, int], int]]:
    """Per station, each partial layer part's track: the number it keeps along the span.

    At the first station a part's track is its own number; a part at a later station
    that is none of the station before's starts a new track.
    """
    points = [_part_points(me) for me in meshers]
    tracks: list[dict[tuple[str, int], int]] = [{key: key[1] for key in points[0]}]
    count: dict[str, int] = {}
    for label, j in points[0]:
        count[label] = max(count.get(label, 0), j + 1)
    for k in range(1, len(meshers)):
        same = _match_parts(points[k - 1], points[k])
        here: dict[tuple[str, int], int] = {}
        for key in sorted(points[k]):
            if key in same:
                here[key] = tracks[k - 1][same[key]]
            else:
                here[key] = count.get(key[0], 0)
                count[key[0]] = here[key] + 1
        tracks.append(here)
    return tracks


def _run_end_anchor(meshers: Sequence[Any]) -> Any:
    """The name of a run end that every one of ``meshers`` has once, or ``None``."""
    names = [me.run_end_names() for me in meshers]
    common = [n for n in names[0] if all(ns.count(n) == 1 for ns in names)]
    return min(common, key=repr) if common else None


@dataclass
class _PartEvent:
    """A partial layer (a cap) one of whose parts starts or stops at a station where the layer steps in thickness.

    ``key`` is the layer; ``tracks`` its parts that are on one side of the station only;
    ``have[k]`` whether station ``k``'s own section has them (the thin side); ``station``
    the station the mesh has the event at, the first without them; ``reference`` the
    station with them next to it. The layer is two sub-layers, innermost first: the
    thick side's, and the thin side's. ``split[k]`` are their shares of the layer at
    station ``k``, and ``there`` and ``cavity`` what ``_span_split`` gives for a layer of
    ``layers=``: the thin side's sub-layer runs to the event's station, where it has
    closed, and the thick side's starts there with the cavity beside its end face.
    """

    key: str
    tracks: tuple[int, ...]
    have: list[bool]
    station: int
    reference: int
    split: list[tuple[float, float]]
    there: np.ndarray
    cavity: np.ndarray


def _part_events(geo: Any, Z: np.ndarray, meshers: Sequence[Any], h: float | None, rows: int, order: int,
                 tracks: Sequence[Mapping[tuple[str, int], int]], layers: Mapping[str, Any]) -> list[_PartEvent]:
    """The partial layers with a part that starts or stops along the chunk (a cap where a web ends).

    The geometry this joins is the one a web's end gives: the layer thins as the cavity
    at the web closes, to a sliver at the event, where the part past the web's place
    stops and the rest of the layer is at its full thickness. The mesh has the event at
    the first station past it (a ``clamp`` event says how far that is, and the sliver's
    thickness, which the mesh closes on that station). Another change of a part is
    refused by name.
    """
    from implicit_geometry_kernel.mesh.solid.section import _Mesher

    K = len(Z)
    life: dict[tuple[str, int], list[bool]] = {}
    for k in range(K):
        for (label, _), track in tracks[k].items():
            life.setdefault((label, track), [False] * K)[k] = True
    by_key: dict[str, list[int]] = {}
    for (label, track), on in sorted(life.items()):
        if not all(on):
            by_key.setdefault(label, []).append(track)
    out = []
    for key, ending in sorted(by_key.items()):
        have = life[key, ending[0]]
        changes = [k for k in range(K - 1) if have[k] != have[k + 1]]
        if len(changes) != 1 or any(life[key, t] != have for t in ending):
            raise TopologyChangeError(
                f"layer {key!r}: parts of it start or stop at more than one station of the chunk "
                f"(tracks {ending}); one such station a layer is joined")
        if key in layers:
            raise TopologyChangeError(
                f"layer {key!r}: a part of it starts or stops in the chunk, where the layered solid gives the layer "
                "its own two sub-layers; layers= cannot split it too")
        k_c = changes[0]
        station, reference = (k_c + 1, k_c) if have[k_c] else (k_c, k_c + 1)
        n_have = len(meshers[reference].partial[key])
        z_have, z_not = float(Z[reference]), float(Z[station])
        gauge_have = _layer_gauge(meshers[reference].graph, key)
        gauge_not = _layer_gauge(meshers[station].graph, key)
        for _ in range(_STEP_BISECTIONS):
            z_try = 0.5 * (z_have + z_not)
            me = _Mesher(geo.section_at(z_try), h, int(rows), int(order), None, "all")
            pair = [me, meshers[station]]
            past = parts_past_webs(pair, _part_tracks(pair))[0]
            if len(me.partial.get(key, ())) + sum(cut[0] == key for cut in past) == n_have:
                z_have, gauge_have = z_try, _layer_gauge(me.graph, key)
            else:
                z_not, gauge_not = z_try, _layer_gauge(me.graph, key)
        if gauge_have is None or gauge_not is None or not gauge_have <= _STEP_SHARE * gauge_not:
            raise TopologyChangeError(
                f"layer {key!r}: a part of it stops between z = {Z[k_c]:.6g} and {Z[k_c + 1]:.6g} (near z = "
                f"{0.5 * (z_have + z_not):.6g}) with the layer {gauge_have!r} m thick on the side with the part and "
                f"{gauge_not!r} m on the other; the layered solid joins a part that ends where the layer has thinned "
                f"to at most {_STEP_SHARE:g} of its thickness past the event (a web's end, where the cavity closes)")
        emit_event("clamp", "mesh.solid.layered", "layer's part ends at the station past the event; its sliver closes there",
                   layer=key, z_event=float(0.5 * (z_have + z_not)), z_station=float(Z[station]),
                   moved_m=float(abs(Z[station] - 0.5 * (z_have + z_not))), sliver_m=float(gauge_have))
        there = np.array([[not have[k], have[k] or k == station] for k in range(K)])
        cavity = np.zeros((K - 1, 2), bool)
        cavity[k_c, 0] = True
        split = [(0.0, 1.0) if have[k] else (1.0, 0.0) for k in range(K)]
        out.append(_PartEvent(key, tuple(ending), list(have), station, reference, split, there, cavity))
    return out


@dataclass
class _FaceStep:
    """A partial layer's end face that steps along the arc at one station.

    ``face`` is the face (layer key, part, end); ``station`` the station it steps at;
    ``wide[k]`` whether station ``k``'s own section has the layer at its wider; ``at[k]``
    the narrow and the wide face's arc coordinate over the loop length at station ``k``
    (one is the section's own face, the other carried at the step's offset); ``names``
    the two columns' names.
    """

    face: tuple[str, int, int]
    station: int
    wide: list[bool]
    at: list[tuple[float, float]]
    names: tuple[Any, Any]
    #: +1 if the face is the layer's end at the larger arc coordinate, else -1
    sense: int = 1
    #: the wide station nearest the step
    reference: int = 0
    #: per station, measured from the layer's other end in ``sense`` (over the loop
    #: length): 0, the narrow face, the wide face, the next run end past them
    lines: list[tuple[float, float, float, float]] = field(default_factory=list)
    #: per station, the layer's other end (arc coordinate over the loop length)
    far: list[float] = field(default_factory=list)
    #: the face's slant at the reference station: its inner corner's arc coordinate less its outer's, over the loop length
    slant: float = 0.0


def _face_steps(geo: Any, Z: np.ndarray, meshers: Sequence[Any], h: float | None, rows: int, order: int,
                tracks: Sequence[Mapping[tuple[str, int], int]]) -> list[_FaceStep]:
    """The end faces of partial layers (caps) that step along the arc at a station.

    A face whose arc coordinate (over the loop's length) in the middle of a bay is the
    one at an end of the bay, and at the other end differs by more than the merge
    distance, steps at that other end: the geometry has no ramp there. The face's
    coordinate just before the step is the line through the near end's and the middle's.
    """
    from implicit_geometry_kernel.mesh.solid.section import _Mesher

    def faces(me: Any, track: Mapping[tuple[str, int], int]) -> dict[tuple[str, int, int], float]:
        return {(key[0], track[key[0], key[1]], key[2]): float(f.a) / me.loop.length
                for key, f in zip(me._face_ranges, me._faces) if (key[0], key[1]) in track}

    def wrap(x: float) -> float:
        return (x + 0.5) % 1.0 - 0.5

    # the loop's origin is a run end, which can be another past a station where a web
    # ends: arc coordinates are compared from a run end every section has
    anchor = _run_end_anchor(meshers)

    def origin(me: Any) -> float | None:
        if anchor is None:
            return 0.0
        names = me.run_end_names()
        return float(me.loop.a0[names.index(anchor)]) / me.loop.length if names.count(anchor) == 1 else None

    points = [_part_points(me) for me in meshers]
    probed: dict[tuple[float, int], dict] = {}

    def probe(z: float, k: int) -> dict[tuple[str, int, int], float]:
        """The faces at ``z`` by the tracks of station ``k``, from the anchor; none if the section has not the anchor."""
        if (z, k) not in probed:
            me = _Mesher(geo.section_at(z), h, int(rows), int(order), None, "all")
            same = _match_parts(points[k], _part_points(me))
            zero = origin(me)
            probed[z, k] = {} if zero is None else {
                key: a - zero for key, a in faces(me, {q: tracks[k][p] for q, p in same.items()}).items()}
        return probed[z, k]

    K = len(Z)
    own = [faces(me, tracks[k]) for k, me in enumerate(meshers)]
    zeros = [origin(me) or 0.0 for me in meshers]
    rel = [{key: a - zeros[k] for key, a in own[k].items()} for k in range(K)]
    slants = [{(key[0], tracks[k][key[0], key[1]], key[2]): wrap((float(f.a_inner) - float(f.a)) / me.loop.length)
               for key, f in zip(me._face_ranges, me._faces)} for k, me in enumerate(meshers)]
    found: dict[tuple[str, int, int], tuple[int, int, float]] = {}
    for k in range(K - 1):
        for key in own[k].keys() & own[k + 1].keys():
            d = wrap(rel[k + 1][key] - rel[k][key])
            # (less than a wall thickness is not a step: a face is put on a run end that
            # near it at one station and not at the next)
            L_k = meshers[k].loop.length
            if abs(d) * L_k <= max(meshers[k].merge, float(meshers[k].loop.gauge_at(own[k][key] % 1.0 * L_k))):
                continue
            z_mid = 0.5 * float(Z[k] + Z[k + 1])
            if key not in probe(z_mid, k):
                continue
            dm = wrap(probe(z_mid, k)[key] - rel[k][key])
            if abs(dm) < _STEP_SHARE * abs(d):
                # steps at station k + 1, whose own section is past the step
                step = (k + 1, k, wrap(rel[k][key] + 2.0 * dm - rel[k + 1][key]))
            elif abs(dm - d) < _STEP_SHARE * abs(d):
                # steps at station k, whose own section is before the step
                step = (k, k, wrap(rel[k][key] - (rel[k + 1][key] - 2.0 * (d - dm))))
            else:
                continue
            # where in the bay the geometry steps: the mesh has it at the station (a clamp
            # event says how far that is, if it is not there)
            z_lo, z_hi = float(Z[k]), float(Z[k + 1])
            for _ in range(_STEP_BISECTIONS):
                z_try = 0.5 * (z_lo + z_hi)
                u = probe(z_try, k).get(key)
                if u is None:
                    break
                if abs(wrap(u - rel[k][key])) < abs(wrap(u - rel[k + 1][key])):
                    z_lo = z_try
                else:
                    z_hi = z_try
            moved = abs(0.5 * (z_lo + z_hi) - float(Z[step[0]]))
            if moved > (float(Z[k + 1]) - float(Z[k])) * 2.0 ** (1 - _STEP_BISECTIONS):
                emit_event("clamp", "mesh.solid.layered", "end face's step moved onto the station",
                           layer=key[0], z_step=float(0.5 * (z_lo + z_hi)), z_station=float(Z[step[0]]),
                           moved_m=float(moved))
            if key in found:
                raise TopologyChangeError(
                    f"layer {key[0]!r}: its end face steps at z = {Z[found[key][0]]:.6g} and again at "
                    f"z = {Z[step[0]]:.6g}; one step of an end face along the span is joined")
            found[key] = step
    out = []
    for key, (station, last_before, delta) in sorted(found.items()):
        # delta: the face before the step less the face after it; the layer is wider
        # before the step if its end moves into its own range after it
        if any(key not in faces_k for faces_k in own):
            raise TopologyChangeError(
                f"layer {key[0]!r}: its end face steps at z = {Z[station]:.6g} and its part of the layer is not at "
                "every station; a step of a part that starts or stops along the chunk is not joined yet")
        before_wide = (delta > 0.0) == (key[2] == 1)
        wide, at = [], []
        for k in range(K):
            before = k <= last_before
            wide.append(before == before_wide)
            other = own[k][key] + (-delta if before else delta)
            at.append((other, own[k][key]) if wide[k] else (own[k][key], other))
        sense = 1 if key[2] == 1 else -1
        lines: list[tuple[float, float, float, float]] = []
        fars: list[float] = []
        snap = [face_snap(me, next(r for r in me._face_ranges if (r[0], tracks[k].get((r[0], r[1])), r[2]) == key))
                if wide[k] else 0.0 for k, me in enumerate(meshers)]
        beyond = end_beyond(meshers, own, key, at, sense, snap)
        for k in range(K):
            far = own[k][(key[0], key[1], 1 - key[2])]
            fars.append(far)
            x_n, x_w = ((sense * (at[k][j] - far)) % 1.0 for j in (0, 1))
            if beyond is None or not 0.0 < x_n < x_w:
                lines.clear()
                break
            lines.append((0.0, float(x_n), float(x_w), beyond[k]))
        if not lines:
            # past the layer's own other end, or no run end beyond it: left as one line of
            # the mesh (the face crosses the bay on a slant), which the event says, unless
            # the builder refuses the stations' topology
            emit_event("clamp", "mesh.solid.layered", "end face's step is not joined: the face crosses its bay on a slant",
                       layer=key[0], z_station=float(Z[station]), moved_m=float(abs(delta) * meshers[station].loop.length))
            continue
        wides = [k for k in range(K) if wide[k]]
        reference = min(wides, key=lambda k: abs(k - station))
        out.append(_FaceStep(key, station, wide, at, (("step", *key, 0), ("step", *key, 1)), sense, reference, lines, fars,
                             slants[reference].get(key, 0.0)))
    return out


def _wedge_columns(meshers: Sequence[Any], loop_a: Sequence[Sequence[float]]
                   ) -> tuple[set[int], list[list[tuple[float, Any]]]]:
    """The shell columns the trailing-edge wedge takes in along the chunk, and the columns in their place.

    In the wedge the two walls meet on the medial axis: the section mesher pairs each
    column of one side with a column of its own on the other, and the shell's columns of
    that other side are not columns of the solid there. A shell column that is in the
    wedge at one station and outside it at another would be a column at some stations
    only, so it is a column at none. The wedge's own first column (where the walls
    meet) is at every station; between it and the next column out on each side stand
    ``n`` columns at equal shares of that distance, ``n`` the most any station needs to
    keep the shell's spacing. Returns the shell columns left out and, per station, the
    ``(a, name)`` of those columns, named ``("wedge", side, q)``; both empty where the
    wedge has the same shell columns at every station.
    """
    K = len(meshers)
    none: tuple[set[int], list[list[tuple[float, Any]]]] = (set(), [[] for _ in range(K)])
    if not all(getattr(me, "wedge_pairs", False) for me in meshers):
        return none
    n_col = len(loop_a[0])
    state = np.zeros((K, n_col), int)       # 0 outside, 1 kept in the wedge (its first side), 2 not a column there
    near = np.zeros((K, n_col), bool)
    for k, me in enumerate(meshers):
        L = me.loop.length
        a_s, tip, a_p = me.wedge
        reach, first_side = (a_p - a_s) % L, (tip - a_s) % L
        for i, a in enumerate(loop_a[k]):
            u = (float(a) - a_s) % L
            if me.merge < u < first_side - me.merge:
                state[k, i] = 1
            elif u <= reach + _SUM_ROUNDOFF:
                state[k, i] = 2
            near[k, i] = (float(a) - a_s + 2.0 * me.merge) % L <= reach + 4.0 * me.merge
    if np.all(state == state[0]):
        return none
    out = {i for i in range(n_col) if near[:, i].any() and not np.all(state[:, i] == 1)}
    gaps: list[tuple[float, float]] = []
    for k, me in enumerate(meshers):
        L = me.loop.length
        a_s, _, a_p = me.wedge
        others = [float(a) % L for a, name in me.sources_found if not (name[0] == "col" and name[1] in out)]
        reach = (a_p - a_s) % L
        before = [(a_s - a) % L for a in others if (a - a_s) % L > reach + _SUM_ROUNDOFF]
        after = [(a - a_p) % L for a in others if (a - a_s) % L > reach + _SUM_ROUNDOFF]
        gaps.append((float(min(before, default=0.0)), float(min(after, default=0.0))))
    cols: list[list[tuple[float, Any]]] = [[] for _ in range(K)]
    for side in (0, 1):
        n = max(int(np.ceil(gaps[k][side] / meshers[k].h - _SUM_ROUNDOFF)) for k in range(K)) - 1
        for k, me in enumerate(meshers):
            L = me.loop.length
            a_s, _, a_p = me.wedge
            for q in range(n):
                share = (q + 1) / (n + 1)
                a = a_s - gaps[k][0] * (1.0 - share) if side == 0 else a_p + gaps[k][1] * share
                cols[k].append((float(a % L), ("wedge", side, q)))
    return out, cols


def _layer_gauge(graph: Any, key: str) -> float | None:
    """The thickness of layer ``key`` in a section's shell graph (a loop run's, else a web's)."""
    for r in graph.loop:
        for name, t in zip(r.layers, getattr(r, "layer_thicknesses_m", ())):
            if name == key:
                return float(t)
    for r in graph.webs:
        if len(r.points) < 2:
            continue
        th = tuple(getattr(r, "layer_thicknesses_m", ()) or ()) or (float(r.thickness),)
        if len(th) != len(r.layers):
            th = tuple([float(r.thickness) / len(r.layers)] * len(r.layers))
        for name, t in zip(r.layers, th):
            if name == key:
                return float(t)
    return None


def _build(geo: Any, shell: Any, h: float | None, order: int, rows_per_layer: int, fld: Any,
           layers: Mapping[str, Sequence[SpanLayer]] | None = None) -> LayeredSolidMesh:
    from implicit_geometry_kernel.mesh.solid.section import _Mesher

    cols = _shell_columns(shell, geo)
    Z = np.asarray(sorted(cols), float)
    K = len(Z)
    if K < 2:
        raise ValueError("the shell mesh has fewer than two stations")
    #: per station, the loop columns that are not there (the shell's count has changed) by
    #: the column each has closed onto
    #: and per web: the numbers of its columns that are there, and by each that is not the
    #: way along the web to the line it has closed onto
    shut_cols, web_ids, web_way = _column_tracks(shell, cols, Z)

    def web_id(k: int, web: str, n: int) -> list[int]:
        """The numbers along the span of web ``web``'s shell columns at station ``k``."""
        return web_ids[k].get(web, list(range(n)))

    def mesher(k: int, extra: Sequence[tuple[float, Any]] = (), split: Sequence[str] = (),
               plan: Sequence[Sequence[Any]] | None = None, hits: Any = None,
               ghosts: Mapping[tuple[str, int, int], tuple[float, float]] | None = None,
               own_split: Mapping[str, Sequence[float]] | None = None) -> Any:
        loop, webs = cols[float(Z[k])]
        keep = [i for i in range(len(loop)) if i not in on_step and i not in wedge_out and i not in shut_cols[k]]
        extra = [*cap_cols[k], *wedge_cols[k], *extra]
        a = [x for x, _ in first_cols[k]] + [loop_a[k][i] for i in keep] + [x for x, _ in extra]
        names = [n for _, n in first_cols[k]] + [("col", i) for i in keep] + [n for _, n in extra]
        m = _Mesher(geo.section_at(float(Z[k])), h, int(rows_per_layer), int(order),
                    (splits[k] if own_split is None else own_split) or None, "all",
                    columns=a, web_columns={w: [d for q, (_, d) in zip(web_id(k, w, len(v)), v) if q not in web_out.get(w, ())]
                                            for w, v in webs.items()},
                    web_column_ids={w: [q for q in web_id(k, w, len(v)) if q not in web_out.get(w, ())]
                                    for w, v in webs.items()},
                    column_names=names, split_webs=split, merge_plan=plan,
                    hit_plan=hits, ghost_faces=ghosts, ghost_parts=ghost_parts[k], web_junctions=junction_lines,
                    part_cuts=part_cuts[k])
        return m, m.build()

    splits, there, cavity = _span_split(geo, Z, layers or {})
    #: per station the shell columns' arc coordinates (moved where a cap's face steps), and
    #: the columns that name a column before the shell's do (a stepped cap's two faces)
    loop_a = [[x for _, x in cols[float(z)][0]] for z in Z]
    first_cols: list[list[tuple[float, Any]]] = [[] for _ in range(K)]
    #: the shell columns that stand on a stepped cap's face: the face's column is theirs
    on_step: set[int] = set()
    #: per station, the end faces of a layer's parts where a part starts or stops along
    #: the chunk, as columns named ``("cap", layer key, track, end)``: a part's own face
    #: where it is, and where it is not the place its face has by the shell's columns
    cap_cols: list[list[tuple[float, Any]]] = [[] for _ in range(K)]
    #: per station and layer key, the parts the section has not and another station has (by those columns' names)
    ghost_parts: list[dict[str, list[tuple[Any, Any]]]] = [{} for _ in range(K)]
    #: per station, the parts that are cut in two at a web's foot: ``(layer key, part, arc coordinate)``
    part_cuts: list[list[tuple[str, int, float]]] = [[] for _ in range(K)]
    #: the web ends (web, end) whose junction is a row line of the web at every station
    junction_lines: list[tuple[str, int]] = []

    #: the shell columns the trailing-edge wedge takes in at some station and not at every
    #: one: none of them is a column of the solid, at any station
    wedge_out: set[int] = set()
    #: per web, its shell columns that are one line with another of the web's at some station:
    #: none of them is a column of the solid, at any station
    web_out: dict[str, set[int]] = {}
    #: per station, the columns that stand for them between the wedge and the next column
    #: out on each side, named ``("wedge", side, q)``
    wedge_cols: list[list[tuple[float, Any]]] = [[] for _ in range(K)]

    # first pass: the webs at each station, and each web's foot columns where it is
    first = [mesher(k) for k in range(K)]
    wedge_out, wedge_cols = _wedge_columns([me for me, _ in first], loop_a)
    # likewise a shell column of a web that is one line with another of the web's lines (a
    # cap's row line across it, or its end) at some station: on a taper the web gets
    # shorter and its columns near those lines
    web_kept: dict[str, set[int]] = {}
    web_lost: dict[str, set[int]] = {}
    for k, (me, _) in enumerate(first):
        for name, wnames, _ in me._web_names.values():
            kept = {n[1] for n in wnames if n[0] == "col"}
            web_kept.setdefault(name, set()).update(kept)
            web_lost.setdefault(name, set()).update(
                set(web_id(k, name, len(cols[float(Z[k])][1].get(name, ())))) - kept)
    for name in web_kept:
        varies = web_kept[name] & web_lost[name]
        if varies:
            web_out[name] = varies
    if wedge_out or web_out:
        first = [mesher(k) for k in range(K)]
    # a part of a layer (a cap between two webs) that starts or stops along the chunk
    tracks = _part_tracks([me for me, _ in first])
    # a cap that runs on past a web at some stations and ends at it at others (the last web's
    # end): what is past the web is a part that starts or stops
    past_web = parts_past_webs([me for me, _ in first], tracks)
    if any(past_web):
        part_cuts[:] = past_web
        first = [mesher(k) for k in range(K)]
        tracks = _part_tracks([me for me, _ in first])
    part_events = _part_events(geo, Z, [me for me, _ in first], h, rows_per_layer, order, tracks, layers or {})
    for ev in part_events:
        there[ev.key] = ev.there
        cavity[ev.key] = ev.cavity
        for k in range(K):
            splits[k][ev.key] = list(ev.split[k])
    # a web whose junction with the loop is a run end at one station (the last web of a
    # cap there) has the junction's row line at every station
    at_run_end = [set(me._junctions().values()) for me, _ in first]
    some = set().union(*at_run_end)
    webs_at = [{r.name for r in me.graph.webs if len(r.points) >= 2} for me, _ in first]
    if any(x not in at_run_end[k] for k in range(K) for x in some if x[0] in webs_at[k]):
        junction_lines = sorted(some)
    if part_events or junction_lines:
        # with the sub-layers the events give the layer (the rows are counted with them) and those lines
        first = [mesher(k) for k in range(K)]
    present = [{r.name for r in me.graph.webs if len(r.points) >= 2} for me, _ in first]
    every = set().union(*present)
    windowed = sorted(w for w in every if any(w not in p for p in present))
    full = [k for k in range(K) if present[k] == every]
    if not full:
        raise TopologyChangeError(f"no station has every web {sorted(every)}; the layered solid needs one")
    feet = {w: _foot_offsets(first, cols, Z, w) for w in windowed}

    # columns that are one column at any station are one column at every station: a cap
    # end face, a web row line's foot and a shell column that lie within the merge
    # distance of each other at one station and not at the next would change the
    # section's topology along the span (decision 0018: a line of the mesh persists)
    # a cap whose end face steps along the arc at a station (wider on one side of it):
    # both faces are columns at every station, and on the narrow side the cap's rows
    # run on to the wide side's face as lines of the mesh (the cavity's there)
    #: per station, a face's key there (layer key, the mesher's part, end) by its key along the span (layer key, track, end)
    local = [{(label, tracks[k][label, part], end): (label, part, end) for label, part, end in me._face_ranges}
             for k, (me, _) in enumerate(first)]
    face_steps = _face_steps(geo, Z, [me for me, _ in first], h, rows_per_layer, order, tracks)
    ghosts: list[dict[tuple[str, int, int], tuple[float, float]]] = [{} for _ in range(K)]
    own_groups: list[list[tuple[Any, ...]]] = [[] for _ in range(K)]
    sources = [list(me.sources_found) for me, _ in first]
    for step in face_steps:
        # the shell's columns from the layer's other end to the next run end past the
        # step keep their places between the four lines (other end, narrow face, wide
        # face, run end) that they have at the wide station nearest the step: the shell
        # ramps them over the bay the step is in
        r = step.reference
        L_r = first[r][0].loop.length
        # a face that stands on a web row line's foot at its own stations stands on that
        # foot at the others too (not at the carried offset, which only nears it on a taper)
        for which, own_side in ((1, True), (0, False)):
            ks = [k for k in range(K) if step.wide[k] == own_side]
            k_ref = min(ks, key=lambda k: abs(k - step.station))
            me_ref = first[k_ref][0]
            a_ref = step.at[k_ref][which] % 1.0 * me_ref.loop.length
            on = [n for a, n in me_ref.sources_found if n[0] == "foot"
                  and abs((a - a_ref + 0.5 * me_ref.loop.length) % me_ref.loop.length - 0.5 * me_ref.loop.length) <= me_ref.merge]
            for k in range(K):
                at_k = dict((n, a) for a, n in first[k][0].sources_found)
                if step.wide[k] != own_side and on and on[0] in at_k:
                    pair = list(step.at[k])
                    pair[which] = float(at_k[on[0]]) / first[k][0].loop.length
                    step.at[k] = (pair[0], pair[1])
                    x_n, x_w = (((step.sense * (u - step.far[k])) % 1.0) for u in step.at[k])
                    step.lines[k] = (0.0, x_n, x_w, step.lines[k][3])
        x_r = np.asarray(step.lines[r], float)
        snap_r = face_snap(first[r][0], local[r][step.face]) / L_r
        moved = {}
        for i, a in enumerate(cols[float(Z[r])][0]):
            x = (step.sense * (a[1] / L_r - step.far[r])) % 1.0
            # a shell column on the run end a face stands on is on the face
            if any(abs(x - y) <= snap_r for y in x_r[1:3]):
                on_step.add(i)
                continue
            if _STEP_SHARE * first[r][0].merge / L_r < x < x_r[3] - _STEP_SHARE * first[r][0].merge / L_r:
                moved[i] = x
        for k in range(K):
            me = first[k][0]
            L_k = me.loop.length
            x_k = np.asarray(step.lines[k], float)
            for i, x in moved.items():
                loop_a[k][i] = float((step.far[k] + step.sense * np.interp(x, x_r, x_k)) % 1.0) * L_k
            a_n, a_w = (float(u) % 1.0 * L_k for u in step.at[k])
            first_cols[k] += [(a_n, step.names[0]), (a_w, step.names[1])]
            if not step.wide[k]:
                # with the slant the face has at the wide station (against a web's face it is the web's)
                ghosts[k][local[k][step.face]] = (a_w, step.slant * L_k)
            # the run end the section's own face stands by (within the face's snap distance)
            # and the face are one column with the step's: this station's own groups, as
            # the same run end and face are by the other of the two columns on the other
            # side of the step
            near = face_snap(me, local[k][step.face])
            a_own = a_w if step.wide[k] else a_n
            ranked = sorted(range(len(me._faces)), key=lambda q: (float(me._faces[q].a) % L_k, me._faces[q].depth))
            face_name = ("face", ranked.index(me._face_ranges.index(local[k][step.face])))
            run_ends = [n for a, n in sources[k] if n[0] == "end" and abs((a - a_own + 0.5 * L_k) % L_k - 0.5 * L_k) <= near]
            if step.wide[k]:
                own_groups[k].append((*run_ends, face_name, step.names[1]))
            else:
                own_groups[k] += [(*run_ends, step.names[0]), (face_name, step.names[1])]
            sources[k] = [(loop_a[k][n[1]] % L_k if n[0] == "col" else a, n) for a, n in sources[k]
                          if n != face_name and n not in run_ends and not (n[0] == "col" and n[1] in on_step)] + [(a_n, step.names[0]), (a_w, step.names[1])]
    if part_events:
        if face_steps:
            raise TopologyChangeError(
                f"layer {face_steps[0].face[0]!r}: its end face steps at z = {Z[face_steps[0].station]:.6g} in a chunk "
                "where a part of a layer starts or stops; the two are not joined in one chunk yet")
        # a face's rank round the loop is another where a part is not: every end face is a
        # column named by its part's track, at every station, and the part that is not at
        # a station has there the lines of its faces (from the shell's columns, as an
        # absent web's feet are) and its rows closed between them
        ending = {(ev.key, t): ev for ev in part_events for t in ev.tracks}
        for k, (me, _) in enumerate(first):
            L_k = me.loop.length
            ranked = sorted(range(len(me._faces)), key=lambda q: (float(me._faces[q].a) % L_k, me._faces[q].depth))
            rename = {}
            for (label, track, end), key_k in sorted(local[k].items()):
                q = me._face_ranges.index(key_k)
                cap_name = ("cap", label, track, end)
                cap_cols[k].append((float(me._faces[q].a) % L_k, cap_name))
                own_groups[k].append((("face", ranked.index(q)), cap_name))
                rename[("face", ranked.index(q))] = cap_name
            sources[k] = [(a, rename.get(n, n)) for a, n in sources[k]]
            for (label, track), ev in sorted(ending.items()):
                if (label, track, 0) in local[k]:
                    continue
                r = ev.reference
                me_r = first[r][0]
                L_r = me_r.loop.length
                la_r = np.array([x for _, x in cols[float(Z[r])][0]])
                ends_: list[Any] = []
                for end in (0, 1):
                    a_r = float(me_r._faces[me_r._face_ranges.index(local[r][label, track, end])].a)
                    d = (la_r - a_r + 0.5 * L_r) % L_r - 0.5 * L_r
                    j_col = int(np.argmin(np.abs(d)))
                    cap_name = ("cap", label, track, end)
                    a_k = float(cols[float(Z[k])][0][j_col][1] - d[j_col]) % L_k
                    cap_cols[k].append((a_k, cap_name))
                    sources[k].append((a_k, cap_name))
                    ends_.append(cap_name)
                ghost_parts[k].setdefault(label, []).append((ends_[0], ends_[1]))
        for cols_k in cap_cols:
            cols_k.sort(key=lambda c: c[1])     # two parts that touch share a column: the first's name, at every station
    # a shell column of the loop that is beside a web's foot at one station and in it or past
    # it at another (the foot stands on the cap's inner face, and a leaning web's moves
    # along the loop as the cap's depth and the wall's slope do) is a column at none
    crossed = crossed_columns(sources, [me for me, _ in first])
    wedge_out |= crossed
    sources = [[(a, n) for a, n in s if not (n[0] == "col" and n[1] in crossed)] for s in sources]
    plan = _merge_plan([(sources[k], me.loop.length, me.merge, me.h, float(Z[k]))
                        for k, (me, _) in enumerate(first)])

    # likewise a loop node on a web's outer line (a cap's end face against the web's
    # face) at any station is the web's node at every station
    hit_plan: dict[str, set] = {}
    for k, (me, _) in enumerate(first):
        # (a column that is a stepped face's at this station has the step's name in the second pass)
        renamed = {}
        for g in _joined([*plan, *own_groups[k]]):
            heads = [x[0] for x in g]
            if "step" in heads:
                renamed.update({n: g[heads.index("step")] for n in g})
            elif "cap" in heads and "col" not in heads:
                given = [n for _, n in cap_cols[k] if n in g]
                renamed.update({n: given[0] for n in g})
        for web, found in me.web_hits_found.items():
            hit_plan.setdefault(web, set()).update(
                (x[0], (renamed.get(x[1][0], x[1][0]), *x[1][1:])) for x in found if x[1] is not None)

    # second pass: every station in the one topology
    def second(k: int, own_split: Mapping[str, Sequence[float]] | None = None) -> Any:
        extra = [(loop_a[k][j] + d, name)
                 for w in windowed if w not in present[k] for j, d, name in feet[w].get(k, ())]
        return mesher(k, extra, windowed, _joined([*plan, *(g for g in own_groups[k] if len(g) > 1)]), hit_plan,
                      ghosts[k], own_split)

    meshes = []
    meshers = []
    for k in range(K):
        made = second(k)
        meshers.append(made[0])
        meshes.append(made[1])
    # the base station has every sub-layer with a thickness (its own, or a ramp's pocket)
    whole = [k for k in full if all(p > 0.0 for parts in splits[k].values() for p in parts)]
    topology = None
    if not whole and part_events:
        # where a layer's part ends and the layer steps in thickness, no station has both
        # of the layer's sub-layers (the thin side's and the thick side's) with a
        # thickness: the one topology is that of a station with the part, meshed with
        # the layer in two halves. Its own section is meshed as every other station's is
        keys = {ev.key for ev in part_events}
        both = [k for k in full if all(ev.have[k] for ev in part_events)
                and all(p > 0.0 for key, parts in splits[k].items() if key not in keys for p in parts)]
        if both:
            whole = [both[len(both) // 2]]
            topology = second(whole[0], {**splits[whole[0]], **{key: [1.0, 1.0] for key in keys}})
    if not whole:
        raise TopologyChangeError("no station has every web and every sub-layer of layers=; the layered solid "
                                  "needs one (a sub-layer that starts where another has stopped is not joined yet)")
    # and has every stepped cap at its wide: the cap's elements between its two faces are the cap's there
    whole = [k for k in whole if all(step.wide[k] for step in face_steps)]
    if whole and (any(shut_cols) or any(web_way)) and not [k for k in whole if not shut_cols[k] and not web_way[k]]:
        raise TopologyChangeError("no station has every column of the shell mesh (a count rises in one place and "
                                  "falls in another along the chunk); the layered solid needs one")
    whole = [k for k in whole if not shut_cols[k] and not web_way[k]]
    if not whole:
        raise TopologyChangeError("no station has every web, every sub-layer of layers= and every cap that steps "
                                  "in width at its widest; the layered solid needs one")
    b = whole[len(whole) // 2]
    base_me, base = (meshers[b], meshes[b]) if topology is None else topology
    NB = base.n_nodes
    ident = base.node_ident

    def absent_web(x: Any, k: int) -> bool:
        """``x`` names a node of a web that is not at station ``k``."""
        if x is None:
            return False
        if x[0] == "web":
            return x[1] not in present[k]
        if x[0] == "mid":
            return any(absent_web(y, k) for y in x[1:])
        return False

    # the nodes of each windowed web's elements: where the web is absent, those the
    # station does not have (mid-side nodes of the band's edges between loop nodes) are
    # placed with the core's, as the web's own nodes are
    of_web: dict[str, set[int]] = {w: set() for w in windowed}
    for el, name in zip(base.elements, base.region):
        if name in of_web:
            of_web[name].update(int(i) for i in el)

    # a web's row lines are the same lines in the same order at every station: the line
    # through its junction with the loop is on its mid-line, and a web whose sub-layers
    # stop so that the mid-line moves into another sub-layer has another set of lines
    for k in range(K):
        for w, (names, j_on, _) in meshers[k].web_lines.items():
            ref = base_me.web_lines.get(w)
            if ref is not None and (tuple(names), j_on) != (tuple(ref[0]), ref[1]):
                raise TopologyChangeError(
                    f"web {w!r} has the row lines {list(names)} (junction on {j_on}) at z = {Z[k]:.6g} and "
                    f"{list(ref[0])} (junction on {ref[1]}) at z = {Z[b]:.6g}: its mid-line is in another sub-layer "
                    "there, or a loop station has moved across a row line. Sub-layers of a web that stop must leave "
                    "the mid-line in the sub-layer (or on the line) it is in")
    for k in range(K):      # a side of a leaning web still stands on a cap's outer corner here (BG-303)
        try:
            meshers[k]._check_regions(meshes[k].region_areas(), kind="web")
        except ValueError as wrong:
            raise ValueError(f"layered_solid_mesh: at z = {Z[k]:.6g} {wrong}") from None
    base_hits = base_me.web_hit_names
    base_feet = base_me.web_foot_names
    base_rows = {name: len(d) for name, d in zip(base_me.column_names, base_me._col_named)}
    base_sides = base_me.web_hit_sides
    base_side_of = {tuple(name): (w, r, flag) for w, by_row in base_sides.items()
                    for r, sides in by_row.items() for flag, name in sides.items()}
    col_alias: dict[Any, Any] = {}
    #: per part that is cut at a web's foot, the wall columns under that web but the cut's own:
    #: ``{column: (web, row line, the cut's column)}``; ``under_web`` holds those of the parts not at the station
    under_cut = columns_under_webs(base_me, base_feet, part_cuts[b])
    under_web: dict[Any, tuple[str, int, Any]] = {}
    web_shut: dict[str, dict[int, Any]] = {}
    web_first: dict[str, np.ndarray] = {}
    sides_k: dict[str, dict[int, dict[int, Any]]] = {}
    hits_k: dict[str, dict[int, set]] = {}
    feet_k: dict[str, tuple[list, list]] = {}

    def alias(x: Any, where: Mapping[Any, int], rows: Mapping[Any, np.ndarray], sides: bool = True) -> Any:
        """The name at a station of base node ``x``: its own, or where a sub-layer has no
        thickness there the node its row line has closed onto (the next row line out).
        ``rows`` are the station's row-line depths by column name."""
        if x is None:
            return x
        if x[0] == "loop" and x[1] in under_web:
            # the cap that ran on under this web has stopped at it: the web runs beside the
            # cap's end face to the skin, and what was the cap's row under it is the web's
            w, q_line, cut_col = under_web[x[1]]
            y = alias(("loop", cut_col, x[2]), where, rows)
            for r, names in hits_k.get(w, {}).items():
                if tuple(y[1:]) in names:
                    return ("web", w, int(web_first[w][q_line]), ("hit", r))
        if x[0] == "web" and x[1] in web_first and int(x[2]) < len(web_first[x[1]]):
            # a web's row line that has closed onto the one before it is that line here
            x = ("web", x[1], int(web_first[x[1]][int(x[2])]), x[3])
        if x[0] == "web" and isinstance(x[3], tuple) and x[3][0] == "col" and x[3][1] in web_shut.get(x[1], {}):
            # a web's column that is not here has closed onto the next line along the web:
            # another column, a row line that crosses the web, or the web's end
            onto = web_shut[x[1]][x[3][1]]
            if onto[0] == "end":
                ends_k = feet_k.get(x[1], ())
                if int(onto[1]) < len(ends_k) and int(x[2]) < len(ends_k[int(onto[1])]) \
                        and ends_k[int(onto[1])][int(x[2])] is not None:
                    return ("loop",) + tuple(ends_k[int(onto[1])][int(x[2])])
            x = ("web", x[1], x[2], onto)
        if x[0] == "mid":
            pass   # by its ends, below: an end's row line may have another rank here
        elif x[0] == "loop" and x[1] in col_alias:
            pass   # its column is another's here, below
        elif x in where and not (x[0] == "web" and isinstance(x[3], tuple) and x[3][0] == "hit"):
            return x
        if sides and x[0] == "loop" and tuple(x[1:]) in base_side_of:
            # a loop node on a web's face (a cap's row line that ends on the face): where
            # the cap is not on that side of the web here and the line still crosses the
            # web from its other face, the node is the web's own on that face
            w, r_b, flag = base_side_of[tuple(x[1:])]
            other = base_sides[w][r_b].get(1 - flag)
            ids = web_first.get(w)
            if other is not None and ids is not None:
                y = alias(("loop",) + tuple(other), where, rows, False)
                for r, names in hits_k.get(w, {}).items():
                    if tuple(y[1:]) in names and flag not in sides_k.get(w, {}).get(r, {}):
                        return ("web", w, int(ids[0] if flag == 0 else ids[-1]), ("hit", r))
        if x[0] == "loop":
            if x[1] in col_alias:
                # the foot column of a web's row line that has closed is the column of the
                # line it closed onto: the strip of wall between the two has shut
                other = col_alias[x[1]]
                if other not in rows or len(rows[other]) < base_rows.get(x[1], np.inf):
                    return x   # row lines are counted from the outer mould line: the other column has them all
                x = ("loop", other, x[2])
            lines = rows.get(x[1])
            if lines is None or int(x[2]) >= len(lines):
                return x
            d = lines[int(x[2])]
            if x[1][0] == "pair" and d >= lines[-1] and x[1][1] in rows:
                # a paired column's innermost node is its partner's (the medial node)
                return ("loop", x[1][1], int(np.argmax(rows[x[1][1]] >= rows[x[1][1]][-1])))
            return ("loop", x[1], int(np.argmax(lines >= d)))
        elif x[0] == "web" and isinstance(x[3], tuple) and x[3][0] == "hit":
            # a web's row line stands on loop nodes: it is the row line of those nodes here
            here_ = [alias(("loop",) + tuple(name), where, rows)
                     for name in sorted(base_hits.get(x[1], {}).get(int(x[3][1]), ()), key=repr)]
            for y in here_:
                for r, names in hits_k.get(x[1], {}).items():
                    if tuple(y[1:]) in names:
                        # on a line that is the web's face here, the loop node itself
                        ids = web_first.get(x[1])
                        flag = None if ids is None else 0 if int(x[2]) == int(ids[0]) else \
                            1 if int(x[2]) == int(ids[-1]) else None
                        on = None if flag is None else sides_k.get(x[1], {}).get(r, {}).get(flag)
                        return ("loop",) + tuple(on) if on is not None else ("web", x[1], x[2], ("hit", r))
            for y in here_:
                # it has closed onto the web's end: the loop node this line of the web ends on
                for feet in feet_k.get(x[1], ()):
                    if tuple(y[1:]) in feet and int(x[2]) < len(feet) and feet[int(x[2])] is not None:
                        return ("loop",) + tuple(feet[int(x[2])])
            return x
        elif x[0] == "mid":
            ends = [alias(y, where, rows) for y in x[1:]]
            if ends[0] == ends[1]:
                return ends[0]
            y = ("mid",) + tuple(sorted(ends, key=repr))
            if y in where:
                return y
        return x

    # the base elements of a layer's part that is not at every station: past the event
    # its rows are lines of the mesh, and what is between them the cavity's
    ended: dict[int, _PartEvent] = {}
    if part_events:
        L_b = base_me.loop.length
        centre = np.array([base.nodes[[int(i) for i in el[:4 if kind[0] == "Q" else 3]]].mean(axis=0)
                           for el, kind in zip(base.elements, base.kinds)])
        a_el, _ = base_me.loop.locate_many(centre)
        for ev in part_events:
            for track in ev.tracks:
                lo, hi = base_me.partial[ev.key][local[b][ev.key, track, 0][1]]
                inside = (a_el - lo) % L_b < (hi - lo) % L_b
                for e_in in np.flatnonzero(inside & np.array([rk not in ("core", "web") for rk in base.region_kind])):
                    ended[int(e_in)] = ev
    #: their mid-side nodes: an edge of a row that has shut to a triangle past the event
    #: (one end on the web's face, the other on the wall) is no edge of that station's own
    #: mesh, and its mid-side node is the middle of its ends there
    ended_mids = {int(i): ev for e_in, ev in ended.items() if base.layer[e_in] == ev.key
                  for i in base.elements[e_in][(4 if base.kinds[e_in][0] == "Q" else 3):]}
    #: the base elements under a web of a part that is cut at the web's foot, by the web's own
    #: element beside them: past the event the web runs on beside the cap's end face
    under_el = elements_under_webs(base, under_cut)
    base_index = {x: i for i, x in enumerate(ident) if x is not None}
    pos = np.empty((K, NB, 2))
    station_node = -np.ones((K, NB), int)
    canon = np.tile(np.arange(NB), (K, 1))
    closed_at: list[bool] = []
    for k in range(K):
        m = meshes[k]
        there_k = {x: i for i, x in enumerate(m.node_ident) if x is not None}
        closed_at.append(bool(splits[k]) and any(p <= 0.0 for parts in splits[k].values() for p in parts)
                         or bool(shut_cols[k]) or bool(web_way[k]))
        bridge: dict[int, tuple[int, int]] = {}
        if closed_at[k]:
            where = {}
            rows = {name: np.asarray(d, float) for name, d in zip(meshers[k].column_names, meshers[k]._col_named)}
            hits_k = meshers[k].web_hit_names
            feet_k = meshers[k].web_foot_names
            web_first = {w: v[2] for w, v in meshers[k].web_lines.items()}
            sides_k = meshers[k].web_hit_sides
            col_alias = {}
            under_web = {name: at for ev in part_events if not ev.have[k] for name, at in under_cut.get(ev.key, {}).items()}
            # a shell column that is not here has closed onto the next line of the mesh on
            # the side of the column it ended beside (a web's foot or a cap's face may stand between)
            order_b = list(base_me.column_names)
            for t, onto in shut_cols[k].items():
                if ("col", t) not in order_b:
                    continue    # (not a column of the solid at any station)
                i_t = order_b.index(("col", t))
                L_b = base_me.loop.length
                way = 1 if (loop_a[b][onto] - loop_a[b][t] + 0.5 * L_b) % L_b - 0.5 * L_b > 0.0 else -1
                for hop in range(1, len(order_b)):
                    name_b = order_b[(i_t + way * hop) % len(order_b)]
                    if not (name_b[0] == "col" and name_b[1] in shut_cols[k]):
                        col_alias[("col", t)] = name_b
                        break
            web_shut = {w: {q: None for q in ways} for w, ways in web_way[k].items()}
            for w_name, wnames_b, _ in base_me._web_names.values():
                for q, way in web_way[k].get(w_name, {}).items():
                    if ("col", q) not in wnames_b:
                        web_shut[w_name].pop(q, None)
                        continue
                    i_q = wnames_b.index(("col", q))
                    while True:
                        i_q += way
                        name_b = wnames_b[i_q]
                        if not (name_b[0] == "col" and name_b[1] in web_way[k][w_name]):
                            web_shut[w_name][q] = name_b
                            break
            for w, ends in feet_k.items():
                for end_b, end_k in zip(base_feet.get(w, ()), ends):
                    for nb_, nk_ in zip(end_b, end_k):
                        if nb_ is not None and nk_ is not None and nb_[0] != nk_[0]:
                            col_alias[nb_[0]] = nk_[0]
            for i, x in enumerate(ident):
                y = alias(x, there_k, rows)
                if y is not None and y in there_k:
                    where[x] = there_k[y]
                elif i in ended_mids and not ended_mids[i].have[k] and x is not None and x[0] == "mid" \
                        and all(q in base_index for q in x[1:]):
                    bridge[i] = (base_index[x[1]], base_index[x[2]])
            # base nodes that are one node here take one number: the one that keeps its
            # own name, else the first
            first_of: dict[int, int] = {}
            for i, x in enumerate(ident):
                j = where.get(x) if x is not None else None
                if j is not None and (j not in first_of or there_k.get(x) == j):
                    first_of.setdefault(j, i)
                    if there_k.get(x) == j:
                        first_of[j] = i
            for i, x in enumerate(ident):
                j = where.get(x) if x is not None else None
                if j is not None:
                    canon[k, i] = first_of[j]
        else:
            where = there_k
        gone = set().union(*[of_web[w] for w in windowed if w not in present[k]]) if windowed else set()
        known = np.array([x is not None and not absent_web(x, k) and not (i in gone and x not in where)
                          and i not in bridge for i, x in enumerate(ident)])
        missing = [x for x, kn in zip(ident, known) if kn and x not in where]
        reached = {where[x] for x in ident if x is not None and x in where}
        new_here = [x for x, i in there_k.items() if i not in reached]
        extra_n = len(new_here)
        if missing or extra_n:
            raise TopologyChangeError(
                f"the section at z = {Z[k]:.6g} does not have the topology of z = {Z[b]:.6g} "
                f"({len(missing)} wall nodes missing, {extra_n} new; first {(missing or new_here)[:6]}): a layer, cap "
                "or trailing-edge closure that starts or stops is not joined yet")
        wall = np.full((NB, 2), np.nan)
        idx = np.array([where[x] for x, kn in zip(ident, known) if kn], int)
        wall[known] = m.nodes[idx] - base.nodes[known]
        station_node[k, known] = idx
        pos[k] = base.nodes + _extend(base, wall)
        for i, (p_, q_) in bridge.items():
            pos[k][i] = 0.5 * (pos[k][p_] + pos[k][q_])
        if closed_at[k] and _core_folds(base, pos[k], canon[k]):
            # carried with the wall, a core triangle has folded: place the cores' own nodes
            # from the wall alone instead
            pos[k] = _relax_cores(base, pos[k])
        if closed_at[k]:
            # a core's mid-side nodes have no names: two of its edges that are one edge
            # here (their ends have closed) share one, and an edge that has shut is its end
            first_mid: dict[frozenset, int] = {}
            for el, rk in zip(base.elements, base.region_kind):
                if rk != "core" or len(el) <= 3:
                    continue
                for i in range(3):
                    m_, a_, b_ = int(el[3 + i]), int(canon[k, int(el[i])]), int(canon[k, int(el[(i + 1) % 3])])
                    if ident[m_] is not None:
                        continue
                    canon[k, m_] = a_ if a_ == b_ else first_mid.setdefault(frozenset((a_, b_)), m_)

    # element t per station (a wall element's run parameter moves along the span)
    corner_names = [_corner_names(base, e) for e in range(base.n_elements)]
    t_at = np.empty((K, base.n_elements))
    for k in range(K):
        m = meshes[k]
        by_corners = {_corner_names(m, e): e for e in range(m.n_elements)}
        for e in range(base.n_elements):
            j = by_corners.get(corner_names[e]) if corner_names[e] is not None else None
            t_at[k, e] = m.element_t[j] if j is not None else base.element_t[e]

    # nodes: every section node at every station, then the spanwise mid-side nodes
    xyz = [np.column_stack([pos[k], np.full(NB, Z[k])]) for k in range(K)]
    nodes = list(xyz)
    station = [np.full(NB, k) for k in range(K)]
    section_node = [np.arange(NB) for _ in range(K)]
    quad = order == 2
    #: the shell has five-node elements: the wall under each is prisms
    prisms = any(len(el) == 5 for el in shell.elements)
    prism_wedges: list[tuple[int, int, list[tuple[int, int, int]], int]] = []
    if quad:
        for k in range(K - 1):
            nodes.append(0.5 * (xyz[k] + xyz[k + 1]))
            station.append(np.full(NB, -1))
            section_node.append(np.arange(NB))
    X = np.vstack(nodes)

    def at(k: int, i: int) -> int:
        return k * NB + int(canon[k, int(i)])

    def mid(k: int, i: int) -> int:
        # a node that has closed onto another at both stations has closed onto it between them
        j = int(canon[k, int(i)]) if canon[k, int(i)] == canon[k + 1, int(i)] else int(i)
        return K * NB + k * NB + j

    def away(e: int, k: int) -> bool:
        """Base element ``e`` is of a sub-layer that is not in the bay from station ``k``."""
        on = there.get(base.layer[e])
        return on is not None and not (on[k, int(base.sublayer[e])] and on[k + 1, int(base.sublayer[e])])

    elements: list[np.ndarray] = []
    kinds: list[str] = []
    collapsed: list[bool] = []
    bays: list[int] = []
    sec_el: list[int] = []
    frame_el: list[int] = []        # the base element whose frame each element has
    region: list[str] = []
    rkind: list[str] = []
    layer: list[str] = []
    cores = [_CoreLookup(m) for m in meshes]
    # the base elements of each stepped cap between its two faces
    between: dict[int, _FaceStep] = {}
    if face_steps:
        L_b = base_me.loop.length
        centre = np.array([base.nodes[[int(i) for i in el[:4 if kind[0] == "Q" else 3]]].mean(axis=0)
                           for el, kind in zip(base.elements, base.kinds)])
        a_el, _ = base_me.loop.locate_many(centre)
        for step in face_steps:
            lo, hi = sorted(float(u) * L_b for u in step.at[b])
            wall = np.array([rk not in ("core", "web") for rk in base.region_kind])
            for e_in in np.flatnonzero(wall & (a_el > lo) & (a_el < hi)):
                between[int(e_in)] = step
    counterpart: dict[int, dict[Any, int]] = {}
    for k in range(K - 1):
        here = present[k] & present[k + 1]
        s_k = k if len(present[k]) <= len(present[k + 1]) else k + 1
        for e, (el, kind) in enumerate(zip(base.elements, base.kinds)):
            filled = False
            if there and away(e, k):
                # past its end face: the pocket of the ramp, then nothing. Where the
                # geometry steps instead (no ramp), the space beside the end face is the
                # cavity's, and the row is the core's in that bay
                steps = cavity.get(base.layer[e])
                filled = steps is not None and bool(steps[k, int(base.sublayer[e])])
                if not filled:
                    continue
            ghost = between.get(e)
            if ghost is not None and (ghost.wide[k] and ghost.wide[k + 1] or k < ghost.station and ghost.wide[k]
                                      or k >= ghost.station and ghost.wide[k + 1]):
                ghost = None   # the cap's own material in this bay
            nc = 4 if kind[0] == "Q" else 3
            c = [int(x) for x in el[:nc]]
            conn = [at(k, i) for i in c] + [at(k + 1, i) for i in c]
            ms: list[int] = []
            if quad:
                ms = [int(x) for x in el[nc:]]
                conn += [at(k, i) for i in ms] + [at(k + 1, i) for i in ms] + [mid(k, i) for i in c]
            kind3 = _SWEPT[kind]
            shut = False
            if (there or any(shut_cols) or any(web_way)) and len(set(conn[:2 * nc])) < 2 * nc:
                # a row line of this element has closed onto its neighbour at a station
                # (a sub-layer beside it stops): a row that is closed at both is not there,
                # a quadrilateral closed at one is a wedge, and a triangle closed at one
                # keeps its kind with one edge shut (flagged)
                lo, hi = [at(k, i) for i in c], [at(k + 1, i) for i in c]
                if len(set(lo)) < 3 and len(set(hi)) < 3:
                    continue
                if nc == 4 and max(len(set(lo)), len(set(hi))) == 3:
                    # one edge of the quadrilateral has shut at both stations (a row line
                    # that closes onto the next between two columns): a triangle's wedge
                    made = _closed_edge(c, ms if quad else None, lo, hi, k, at, mid, X)
                    shut = min(len(set(lo)), len(set(hi))) < 3
                elif nc == 4:
                    if len(set(lo)) < nc and len(set(hi)) < nc:
                        continue
                    made = _closed_hex(c, ms if quad else None, lo, hi, k, at, mid, el, X)
                if nc == 4:
                    if made is None:
                        raise TopologyChangeError(
                            f"an element of {base.region[e]!r} between z = {Z[k]:.6g} and {Z[k + 1]:.6g} closes at one "
                            "corner only where a sub-layer stops; that is not joined yet")
                    conn, kind3 = made
                    if prisms and len(set(lo)) + len(set(hi)) == 6:
                        # under a five-node shell element: this wedge and the hexahedron on the
                        # other side of the column that ends are one prism (joined below)
                        k_shut, open_, shut_ = (k + 1, lo, hi) if len(set(hi)) < 4 else (k, hi, lo)
                        trip = []
                        for ix in range(4):
                            for iy in range(ix + 1, 4):
                                if shut_[ix] == shut_[iy]:
                                    stays = [w for w in (ix, iy) if int(canon[k_shut, c[w]]) == c[w]]
                                    if len(stays) == 1:
                                        i_end = iy if stays[0] == ix else ix
                                        trip.append((open_[stays[0]], open_[i_end], shut_[ix]))
                        if len(trip) == 2:
                            prism_wedges.append((len(elements), k, trip, e))
                else:
                    shut = True
            elements.append(np.asarray(conn, int))
            kinds.append(kind3)
            collapsed.append(shut)
            bays.append(k)
            sec_el.append(e)
            frame_el.append(e)
            name, rk, lay = base.region[e], base.region_kind[e], base.layer[e]
            web_gone = rk != "core" and name in windowed and name not in here
            if filled:
                # the core beside it at the station without the sub-layer, found from where
                # the row is at the other
                on_k = there[lay][k, int(base.sublayer[e])]
                k_with, k_without = (k, k + 1) if on_k else (k + 1, k)
                hit = cores[k_without].find(pos[k_with][c].mean(axis=0))
                j_sub, n_sub = int(base.sublayer[e]), there[lay].shape[1]
                beside = j_sub in (0, n_sub - 1) if rk == "web" else (j_sub == 0 and int(base.stack_position[e]) == 0)
                if hit is None or not beside:
                    raise TopologyChangeError(
                        f"layer {lay!r}: its sub-layer {int(base.sublayer[e])} starts or stops at a step of the "
                        f"geometry between z = {Z[k]:.6g} and {Z[k + 1]:.6g}, and the space beside its end face is "
                        "not the cavity's (only a sub-layer next to the cavity can step; one with layers inside it "
                        "needs the geometry's ramp)")
                name, rk, lay = hit
            elif ghost is not None:
                # what the narrow side's own section has there: the wall without the
                # layer, and in the layer's rows (lines of the mesh only) the cavity
                k_n = k + 1 if not ghost.wide[k + 1] else k
                if k_n not in counterpart:
                    counterpart[k_n] = {_corner_names(meshes[k_n], q): q for q in range(meshes[k_n].n_elements)}
                q = counterpart[k_n].get(corner_names[e]) if corner_names[e] is not None else None
                if q is None:
                    raise TopologyChangeError(
                        f"layer {ghost.face[0]!r} steps in width at z = {Z[ghost.station]:.6g}: an element of "
                        f"{name!r} between its two end faces is not in the section at z = {Z[k_n]:.6g}")
                m_n = meshes[k_n]
                if m_n.layer[q] != ghost.face[0]:
                    name, rk, lay = m_n.region[q], m_n.region_kind[q], m_n.layer[q]
                else:
                    if int(m_n.stack_position[q]) != 0:
                        raise TopologyChangeError(
                            f"layer {lay!r} steps in width at z = {Z[ghost.station]:.6g} with a layer inside it; only "
                            "a wall's innermost layer can, the space it leaves being the cavity's")
                    hit = cores[k_n].find(pos[k_n][c].mean(axis=0))
                    if hit is not None:
                        name, rk, lay = hit
            elif e in ended and not (ended[e].have[k] or ended[e].have[k + 1]):
                if lay == ended[e].key and e in under_el:
                    frame_el[-1] = under_el[e]
                    name, rk, lay = base.region[under_el[e]], base.region_kind[under_el[e]], base.layer[under_el[e]]
                elif lay == ended[e].key:
                    hit = cores[k].find(pos[k][c].mean(axis=0))
                    if hit is None:
                        raise TopologyChangeError(
                            f"layer {lay!r}: past the station its part stops at, a row of the part between z = "
                            f"{Z[k]:.6g} and {Z[k + 1]:.6g} is not beside the cavity")
                    name, rk, lay = hit
                else:
                    # the wall under the part is the run's that the section has there
                    if k not in counterpart:
                        counterpart[k] = {_corner_names(meshes[k], q): q for q in range(meshes[k].n_elements)}
                    q = counterpart[k].get(corner_names[e]) if corner_names[e] is not None else None
                    if q is None:
                        raise TopologyChangeError(
                            f"layer {ended[e].key!r}: past the station its part stops at, an element of {name!r} "
                            f"under the part is not in the section at z = {Z[k]:.6g}")
                    name, rk, lay = meshes[k].region[q], meshes[k].region_kind[q], meshes[k].layer[q]
            elif rk == "core" or web_gone:
                hit = cores[s_k].find(pos[s_k][c].mean(axis=0))
                if hit is not None:
                    name, rk, lay = hit
            region.append(name)
            rkind.append(rk)
            layer.append(lay)

    if prism_wedges:
        dropped = _join_prisms(prism_wedges, elements, kinds, bays, sec_el, layer, region, base, X)
        if dropped:
            keep_el = [i for i in range(len(elements)) if i not in dropped]
            elements = [elements[i] for i in keep_el]
            kinds = [kinds[i] for i in keep_el]
            collapsed = [collapsed[i] for i in keep_el]
            bays = [bays[i] for i in keep_el]
            sec_el = [sec_el[i] for i in keep_el]
            frame_el = [frame_el[i] for i in keep_el]
            region = [region[i] for i in keep_el]
            rkind = [rkind[i] for i in keep_el]
            layer = [layer[i] for i in keep_el]

    # keep only the nodes the elements use
    used = np.zeros(len(X), bool)
    for el in elements:
        used[el] = True
    new = -np.ones(len(X), int)
    new[used] = np.arange(int(used.sum()))
    elements = [new[el] for el in elements]
    st = np.concatenate(station)[used]
    sn = np.concatenate(section_node)[used]

    shell_of = _shell_links(base, meshes, cols, Z, float(h or 0.0), [float(me.loop.length) for me, _ in first])
    node_shell = np.array([shell_of[s][i] if s >= 0 else -1 for s, i in zip(st, sn)], int)

    # frames at each bay's middle; none on a core
    e1 = np.full((len(elements), 3), np.nan)
    e3 = np.full((len(elements), 3), np.nan)
    sec_el_arr = np.asarray(sec_el, int)
    frame_arr = np.asarray(frame_el, int)
    bay_arr = np.asarray(bays, int)
    wall_el = np.array([k != "core" for k in rkind])
    for k in range(K - 1):
        zm = 0.5 * (Z[k] + Z[k + 1])
        framed = _with_frames(replace(base, z=float(zm), element_t=0.5 * (t_at[k] + t_at[k + 1])), fld)
        sel = np.flatnonzero((bay_arr == k) & wall_el)
        e1[sel], e3[sel] = framed.e1[frame_arr[sel]], framed.e3[frame_arr[sel]]

    mesh = LayeredSolidMesh(Z, X[used], tuple(elements), tuple(kinds), bay_arr, sec_el_arr, base,
                            st, sn, node_shell, tuple(region), tuple(rkind), tuple(layer), e1, e3,
                            tuple(meshes), station_node, collapsed=np.asarray(collapsed, bool))
    # an element turned inside out is refused, never handed on: a core's triangles are
    # those of one station, carried to the others with the wall, and can fold where the
    # core's shape changes much along the chunk
    jac = mesh.min_jacobian()
    worst = int(np.argmin(jac))
    if not jac[worst] > 0.0:
        k = int(bay_arr[worst])
        raise ValueError(
            f"{int(np.sum(~(jac > 0.0)))} elements of the layered solid are inside out; the worst is a "
            f"{kinds[worst]} of {region[worst]!r} between z = {Z[k]:.6g} and {Z[k + 1]:.6g} with Jacobian "
            f"{jac[worst]:.3g} (it must be positive). Shorter chunks keep a core's triangles valid.")
    return mesh


def _merge_plan(stations: Sequence[tuple[Sequence[tuple[float, Any]], float, float, float, float]]
                ) -> list[tuple[Any, ...]]:
    """The groups of column sources that share a column at any station.

    ``stations`` gives per station its sources ``(a, name)``, its loop length, its merge
    distance, its element size and its ``z``. Two sources within the merge distance at
    one station are joined; the groups are the classes of that relation over all the
    stations (so it is transitive), each in the order its names were first seen.

    A group whose members stand more than an element apart at some station is not one
    line of the mesh: the names do not mean the same thing at the two stations (a cap or
    a closure that starts or stops renumbers them), and the builder refuses with the
    distance and its margin over the element size.
    """
    parent: dict[Any, Any] = {}

    def find(x: Any) -> Any:
        while parent.setdefault(x, x) != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    seen: list[Any] = []
    for sources, length, tol, _, _ in stations:
        ordered = sorted(sources, key=lambda s: s[0])
        for a, name in ordered:
            if name not in parent:
                seen.append(name)
            find(name)
        for i, (a, name) in enumerate(ordered):
            b, other = ordered[(i + 1) % len(ordered)]
            if (b - a) % length <= tol:
                parent[find(other)] = find(name)
    groups: dict[Any, list[Any]] = {}
    for name in seen:
        groups.setdefault(find(name), []).append(name)
    plan = [tuple(g) for g in groups.values() if len(g) > 1]
    for sources, length, _, h, z in stations:
        where = dict((name, a) for a, name in sources)
        for group in plan:
            here = [where[n] for n in group if n in where]
            if len(here) < 2:
                continue
            apart = float(max(abs((x - here[0] + 0.5 * length) % length - 0.5 * length) for x in here))
            if apart > h:
                raise TopologyChangeError(
                    f"the section at z = {z:.6g} does not have the topology of the other stations: the columns "
                    f"{list(group)[:4]} are one column by the stations' merges and stand {apart:.3g} m apart here, "
                    f"{apart - h:.3g} m more than the element size {h:.3g} m; a layer, cap or trailing-edge closure "
                    "that starts or stops is not joined yet")
    return plan


def _joined(groups: Sequence[Sequence[Any]]) -> list[tuple[Any, ...]]:
    """``groups`` with those that share a member made one, members in the order first seen."""
    out: list[list[Any]] = []
    for group in groups:
        hit = [g for g in out if any(n in g for n in group)]
        merged = [n for g in hit for n in g]
        merged += [n for n in group if n not in merged]
        out = [g for g in out if not any(g is x for x in hit)] + [merged]
    return [tuple(g) for g in out]


def _foot_offsets(first: list, cols: dict, Z: np.ndarray, web: str) -> dict[int, list[tuple[int, float, Any]]]:
    """Per station without ``web``: its foot columns as ``(shell loop column, offset, name)``.

    The offsets are taken at the nearest station that has the web, from the shell's
    loop column nearest the web's foot (the shell's persistent foot line).
    """
    have = [k for k, (me, _) in enumerate(first) if any(r.name == web for r in me.graph.webs)]
    out: dict[int, list[tuple[int, float, Any]]] = {}
    ref: dict[int, list[tuple[int, float, Any]]] = {}
    for p in have:
        me, _ = first[p]
        L = me.loop.length
        loop = cols[float(Z[p])][0]
        la = np.array([x for _, x in loop])
        entries = []
        for a, name in zip(me.stations, me.column_names):
            if isinstance(name, tuple) and name[:2] == ("foot", web):
                d = (la - a + 0.5 * L) % L - 0.5 * L
                j = int(np.argmin(np.abs(d)))
                entries.append((j, -float(d[j]), name))
        ref[p] = entries
    for k in range(len(Z)):
        if k in ref or not have:
            continue
        p = min(have, key=lambda q: abs(float(Z[q] - Z[k])))
        out[k] = ref[p]
    return out


class _CoreLookup:
    """Which core element of a station's own mesh holds a point (a core's name where cells merge)."""

    def __init__(self, mesh: SectionSolidMesh) -> None:
        self.tris = []
        for el, kind, name, rk, lay in zip(mesh.elements, mesh.kinds, mesh.region, mesh.region_kind, mesh.layer):
            if rk == "core":
                nc = 4 if kind[0] == "Q" else 3
                self.tris.append((mesh.nodes[np.asarray(el[:nc], int)], (name, rk, lay)))

    def find(self, p: np.ndarray) -> tuple[str, str, str] | None:
        best, best_d = None, np.inf
        for P, tag in self.tris:
            c = P.mean(axis=0)
            d = float(np.linalg.norm(c - p))
            inside = all(_cross2(P[i], P[(i + 1) % len(P)], p) >= -_SNAP for i in range(len(P)))
            if inside:
                return tag
            if d < best_d:
                best, best_d = tag, d
        return best


_SNAP = DEFAULT_TOLERANCES.coincident


def _cross2(a: np.ndarray, b: np.ndarray, p: np.ndarray) -> float:
    return float((b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]))


def _corner_names(mesh: SectionSolidMesh, e: int) -> Any:
    el, kind = mesh.elements[e], mesh.kinds[e]
    nc = 4 if kind[0] == "Q" else 3
    names = [mesh.node_ident[int(i)] for i in el[:nc]]
    return None if any(x is None for x in names) else frozenset(names)


def _shell_links(base: SectionSolidMesh, meshes: list[SectionSolidMesh], cols: dict, Z: np.ndarray,
                 h: float, lengths: Sequence[float]) -> list[np.ndarray]:
    """Per station, per base node: the shell node of its column, or -1.

    ``lengths`` is each station's loop length: the loop's arc coordinate is periodic, so a
    shell node at ``a = L`` lies on the column at ``a = 0``.
    """
    out = []
    tol = _LINK * (h or 1.0)
    for k, z in enumerate(Z):
        m = meshes[k]
        where = {x: i for i, x in enumerate(m.node_ident) if x is not None}
        loop, webs = cols[float(z)]
        la = np.array([a for _, a in loop]) if loop else np.zeros(0)
        ln = np.array([i for i, _ in loop], int) if loop else np.zeros(0, int)
        link = -np.ones(base.n_nodes, int)
        for i, name in enumerate(base.node_ident):
            j = where.get(name) if name is not None else None
            if j is None or not np.isfinite(m.node_a[j]):
                continue
            host = m.node_host[j]
            if host == "loop" and la.size:
                d = np.abs(la - m.node_a[j])
                d = np.minimum(d, np.abs(float(lengths[k]) - d))
                q = int(np.argmin(d))
                if d[q] <= tol:
                    link[i] = ln[q]
            elif host in webs:
                pts = webs[host]
                d = np.abs(np.array([x for _, x in pts]) - m.node_a[j])
                q = int(np.argmin(d))
                if d[q] <= tol:
                    link[i] = pts[q][0]
        # a loop column is one column whatever its slant (a cap's end face): every node
        # of it names the shell node any of its nodes lies under
        by_column: dict[Any, int] = {}
        for i, name in enumerate(base.node_ident):
            if name is not None and name[0] == "loop" and link[i] >= 0:
                by_column.setdefault(name[1], int(link[i]))
        for i, name in enumerate(base.node_ident):
            if name is not None and name[0] == "loop" and name[1] in by_column:
                link[i] = by_column[name[1]]
        out.append(link)
    return out
