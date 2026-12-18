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
it its elements are the core's. Any other topology change along the span (a cap or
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

from implicit_geometry_kernel.mesh.solid.section import (
    SectionSolidMesh,
    _extend,
    _with_frames,
)
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__ = ["LayeredSolidMesh", "TopologyChangeError", "layered_solid_mesh"]

_SWEPT = {"Q4": "Hex8", "Q8": "Hex20", "T3": "Wedge6", "T6": "Wedge15"}
_TINY = float(np.finfo(float).tiny)
_LINK = DEFAULT_TOLERANCES.fidelity  # a column on a shell node: within this fraction of h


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
        ``"Hex8"``, ``"Hex20"``, ``"Wedge6"`` or ``"Wedge15"``.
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
_RULES = {"Hex8": _HEX_RULE, "Hex20": _HEX_RULE, "Wedge6": _WEDGE_RULE, "Wedge15": _WEDGE_RULE}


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


# ------------------------------------------------------------------ builder
def _shell_columns(shell: Any, geo: Any) -> dict[float, tuple[list[tuple[int, float]], dict[str, list[tuple[int, float]]]]]:
    """Per shell station: its loop nodes ``(node, a)`` and per web ``(node, distance along the web)``."""
    from implicit_geometry_kernel.mesh.shell.fields import node_parameters

    host, arc = node_parameters(shell, geo)
    nodes = np.asarray(shell.nodes, float)
    stations = np.asarray(sorted(set(float(z) for z in shell.stations)), float)
    out: dict[float, tuple[list[tuple[int, float]], dict[str, list[tuple[int, float]]]]] = {
        float(z): ([], {}) for z in stations}
    offsets: dict[float, dict[str, float]] = {}
    for i, (h, a) in enumerate(zip(host, arc)):
        if not h or not np.isfinite(a):
            continue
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
        from implicit_geometry_kernel.mesh.shell.shell_mesh import shell_mesh

        shell = shell_mesh(geo, h=float(h), zs=zs)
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

    def mesher(k: int, extra: Sequence[tuple[float, Any]] = (), split: Sequence[str] = (),
               plan: Sequence[Sequence[Any]] | None = None, hits: Any = None) -> Any:
        loop, webs = cols[float(Z[k])]
        a = [x for _, x in loop] + [x for x, _ in extra]
        names = [("col", i) for i in range(len(loop))] + [n for _, n in extra]
        m = _Mesher(geo.section_at(float(Z[k])), h, int(rows_per_layer), int(order), splits[k] or None, "all",
                    columns=a, web_columns={w: [d for _, d in v] for w, v in webs.items()},
                    column_names=names, split_webs=split, merge_plan=plan,
                    hit_plan=hits)
        return m, m.build()

    splits, there, cavity = _span_split(geo, Z, layers or {})

    # first pass: the webs at each station, and each web's foot columns where it is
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
    plan = _merge_plan([(me.sources_found, me.loop.length, me.merge, me.h, float(Z[k]))
                        for k, (me, _) in enumerate(first)])

    # likewise a loop node on a web's outer line (a cap's end face against the web's
    # face) at any station is the web's node at every station
    hit_plan: dict[str, set] = {}
    for me, _ in first:
        for web, found in me.web_hits_found.items():
            hit_plan.setdefault(web, set()).update(x for x in found if x[1] is not None)

    # second pass: every station in the one topology
    meshes = []
    meshers = []
    for k in range(K):
        extra = [(cols[float(Z[k])][0][j][1] + d, name)
                 for w in windowed if w not in present[k] for j, d, name in feet[w].get(k, ())]
        made = mesher(k, extra, windowed, plan, hit_plan)
        meshers.append(made[0])
        meshes.append(made[1])
    # the base station has every sub-layer with a thickness (its own, or a ramp's pocket)
    whole = [k for k in full if all(p > 0.0 for parts in splits[k].values() for p in parts)]
    if not whole:
        raise TopologyChangeError("no station has every web and every sub-layer of layers=; the layered solid "
                                  "needs one (a sub-layer that starts where another has stopped is not joined yet)")
    b = whole[len(whole) // 2]
    base = meshes[b]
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
            ref = meshers[b].web_lines.get(w)
            if ref is not None and (tuple(names), j_on) != (tuple(ref[0]), ref[1]):
                raise TopologyChangeError(
                    f"web {w!r} has the row lines {list(names)} (junction on {j_on}) at z = {Z[k]:.6g} and "
                    f"{list(ref[0])} (junction on {ref[1]}) at z = {Z[b]:.6g}: its mid-line is in another sub-layer "
                    "there, or a loop station has moved across a row line. Sub-layers of a web that stop must leave "
                    "the mid-line in the sub-layer (or on the line) it is in")
    base_hits = meshers[b].web_hit_names
    base_feet = meshers[b].web_foot_names
    base_rows = {name: len(d) for name, d in zip(meshers[b].column_names, meshers[b]._col_named)}
    col_alias: dict[Any, Any] = {}
    web_first: dict[str, np.ndarray] = {}
    sides_k: dict[str, dict[int, dict[int, Any]]] = {}
    hits_k: dict[str, dict[int, set]] = {}
    feet_k: dict[str, tuple[list, list]] = {}

    def alias(x: Any, where: Mapping[Any, int], rows: Mapping[Any, np.ndarray]) -> Any:
        """The name at a station of base node ``x``: its own, or where a sub-layer has no
        thickness there the node its row line has closed onto (the next row line out).
        ``rows`` are the station's row-line depths by column name."""
        if x is None:
            return x
        if x[0] == "web" and x[1] in web_first and int(x[2]) < len(web_first[x[1]]):
            # a web's row line that has closed onto the one before it is that line here
            x = ("web", x[1], int(web_first[x[1]][int(x[2])]), x[3])
        if x[0] == "mid":
            pass   # by its ends, below: an end's row line may have another rank here
        elif x[0] == "loop" and x[1] in col_alias:
            pass   # its column is another's here, below
        elif x in where and not (x[0] == "web" and isinstance(x[3], tuple) and x[3][0] == "hit"):
            return x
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
            for name in base_hits.get(x[1], {}).get(int(x[3][1]), ()):
                y = alias(("loop",) + tuple(name), where, rows)
                for r, names in hits_k.get(x[1], {}).items():
                    if tuple(y[1:]) in names:
                        # on a line that is the web's face here, the loop node itself
                        ids = web_first.get(x[1])
                        flag = None if ids is None else 0 if int(x[2]) == int(ids[0]) else \
                            1 if int(x[2]) == int(ids[-1]) else None
                        on = None if flag is None else sides_k.get(x[1], {}).get(r, {}).get(flag)
                        return ("loop",) + tuple(on) if on is not None else ("web", x[1], x[2], ("hit", r))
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

    pos = np.empty((K, NB, 2))
    station_node = -np.ones((K, NB), int)
    canon = np.tile(np.arange(NB), (K, 1))
    closed_at: list[bool] = []
    for k in range(K):
        m = meshes[k]
        there_k = {x: i for i, x in enumerate(m.node_ident) if x is not None}
        closed_at.append(bool(splits[k]) and any(p <= 0.0 for parts in splits[k].values() for p in parts))
        if closed_at[k]:
            where = {}
            rows = {name: np.asarray(d, float) for name, d in zip(meshers[k].column_names, meshers[k]._col_named)}
            hits_k = meshers[k].web_hit_names
            feet_k = meshers[k].web_foot_names
            web_first = {w: v[2] for w, v in meshers[k].web_lines.items()}
            sides_k = meshers[k].web_hit_sides
            col_alias = {}
            for w, ends in feet_k.items():
                for end_b, end_k in zip(base_feet.get(w, ()), ends):
                    for nb_, nk_ in zip(end_b, end_k):
                        if nb_ is not None and nk_ is not None and nb_[0] != nk_[0]:
                            col_alias[nb_[0]] = nk_[0]
            for i, x in enumerate(ident):
                y = alias(x, there_k, rows)
                if y is not None and y in there_k:
                    where[x] = there_k[y]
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
                          for i, x in enumerate(ident)])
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
    region: list[str] = []
    rkind: list[str] = []
    layer: list[str] = []
    cores = [_CoreLookup(m) for m in meshes]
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
            nc = 4 if kind[0] == "Q" else 3
            c = [int(x) for x in el[:nc]]
            conn = [at(k, i) for i in c] + [at(k + 1, i) for i in c]
            ms: list[int] = []
            if quad:
                ms = [int(x) for x in el[nc:]]
                conn += [at(k, i) for i in ms] + [at(k + 1, i) for i in ms] + [mid(k, i) for i in c]
            kind3 = _SWEPT[kind]
            shut = False
            if there and len(set(conn[:2 * nc])) < 2 * nc:
                # a row line of this element has closed onto its neighbour at a station
                # (a sub-layer beside it stops): a row that is closed at both is not there,
                # a quadrilateral closed at one is a wedge, and a triangle closed at one
                # keeps its kind with one edge shut (flagged)
                lo, hi = [at(k, i) for i in c], [at(k + 1, i) for i in c]
                if len(set(lo)) < nc and len(set(hi)) < nc:
                    continue
                if nc == 4:
                    made = _closed_hex(c, ms if quad else None, lo, hi, k, at, mid, el, X)
                    if made is None:
                        raise TopologyChangeError(
                            f"an element of {base.region[e]!r} between z = {Z[k]:.6g} and {Z[k + 1]:.6g} closes at one "
                            "corner only where a sub-layer stops; that is not joined yet")
                    conn, kind3 = made
                else:
                    shut = True
            elements.append(np.asarray(conn, int))
            kinds.append(kind3)
            collapsed.append(shut)
            bays.append(k)
            sec_el.append(e)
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
            elif rk == "core" or web_gone:
                hit = cores[s_k].find(pos[s_k][c].mean(axis=0))
                if hit is not None:
                    name, rk, lay = hit
            region.append(name)
            rkind.append(rk)
            layer.append(lay)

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
    bay_arr = np.asarray(bays, int)
    wall_el = np.array([k != "core" for k in rkind])
    for k in range(K - 1):
        zm = 0.5 * (Z[k] + Z[k + 1])
        framed = _with_frames(replace(base, z=float(zm), element_t=0.5 * (t_at[k] + t_at[k + 1])), fld)
        sel = np.flatnonzero((bay_arr == k) & wall_el)
        e1[sel], e3[sel] = framed.e1[sec_el_arr[sel]], framed.e3[sec_el_arr[sel]]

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
