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
whatever its coordinates. A fill region (a sandwich core) keeps the first station's
triangles; at the other stations its interior nodes follow the wall by the discrete
harmonic extension. A topology change along the span (a web or cap that starts or
ends, a ply drop, a trailing-edge closure that changes its count) is not joined yet:
the builder stops there with the two stations named. Decision 0050 rules 7 and 12;
provisional (U5).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from typing import Any, ClassVar

import numpy as np

from implicit_geometry_kernel.mesh.solid.section import (
    SectionSolidMesh,
    _extend,
    _with_frames,
    section_solid_mesh,
)
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__ = ["LayeredSolidMesh", "layered_solid_mesh"]

_SWEPT = {"Q4": "Hex8", "Q8": "Hex20", "T3": "Wedge6", "T6": "Wedge15"}
_LINK = DEFAULT_TOLERANCES.fidelity  # a column on a shell node: within this fraction of h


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
        Per element, the element of :attr:`section` it sweeps: region, kind, layer, stack
        position, sub-layer and row are that element's.
    section:
        The section mesh at ``z[0]``, the topology every station shares.
    node_station:
        Per node, the station index it lies on, or ``-1`` for a spanwise mid-side node.
    node_section:
        Per node, the node of :attr:`section` it is (at its station).
    node_shell:
        Per node, the shell mesh node whose column it lies on, or ``-1`` (a column of the
        solid's own: a web face, a cap end face, a paired trailing-edge column; a fill
        node).
    e1, e3:
        ``(E, 3)`` the frame E of each wall element at its bay's middle, from the blade
        field (decision 0050 rule 6); NaN in a fill region or without a field.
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
    e1: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))
    e3: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))

    FIELD_FRAMES: ClassVar[dict] = {
        "z": ("blade", "scalar"), "nodes": ("blade", "point"), "elements": (None, "scalar"),
        "bay": (None, "scalar"), "section_element": (None, "scalar"), "node_station": (None, "scalar"),
        "node_section": (None, "scalar"), "node_shell": (None, "scalar"),
        "e1": ("xyz", "vector"), "e3": ("xyz", "vector"),
    }
    FIELD_ATLAS: ClassVar[dict] = {"E": "basis"}

    @property
    def n_nodes(self) -> int:
        return int(len(self.nodes))

    @property
    def n_elements(self) -> int:
        return int(len(self.elements))

    @property
    def region(self) -> tuple[str, ...]:
        """Per element, its section element's region (the shell-graph partition or core)."""
        reg = self.section.region
        return tuple(reg[int(i)] for i in self.section_element)

    @property
    def layer(self) -> tuple[str, ...]:
        """Per element, its section element's layer key."""
        lay = self.section.layer
        return tuple(lay[int(i)] for i in self.section_element)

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
        N = np.empty(20)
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
    N = np.empty(15)
    for h, c in ((0, -1.0), (1, 1.0)):
        for i in range(3):
            N[3 * h + i] = 0.5 * lam[i] * ((2 * lam[i] - 1) * (1 + c * z) - (1 - z * z))
            j = (i + 1) % 3
            N[6 + 3 * h + i] = 2.0 * lam[i] * lam[j] * (1 + c * z)
    N[12:15] = lam * (1 - z * z)
    return N


def _dshape(kind: str, p: np.ndarray, eps: float = 1e-6) -> np.ndarray:
    """``(n, 3)`` derivatives of the shape functions at ``p`` (central differences, exact to round-off for these polynomials)."""
    out = np.empty((len(_shape(kind, p)), 3))
    for d in range(3):
        e = np.zeros(3)
        e[d] = eps
        out[:, d] = (_shape(kind, p + e) - _shape(kind, p - e)) / (2 * eps)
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
) -> LayeredSolidMesh:
    """The blade's layered solid mesh on the stations and columns of its shell mesh (decision 0049; provisional, U5).

    Parameters
    ----------
    geo:
        The :class:`~implicit_geometry_kernel.BladeGeometry`.
    shell:
        Its :class:`~implicit_geometry_kernel.mesh.ShellMesh`; built with ``h`` (and ``zs``)
        when not given.
    h:
        The shell's edge length (metres) when ``shell`` is built here; also the element
        size of the fill regions' triangles. Default: the shell's recipe ``h``.
    order:
        1 for ``Hex8``/``Wedge6``, 2 for ``Hex20``/``Wedge15``.
    rows_per_layer:
        Element rows through each layer.
    field:
        The :class:`~implicit_geometry_kernel.blade.BladeField` (or the blade) for the
        elements' frames ``e1``, ``e3``; default the blade's own field.
    zs:
        Stations for a shell built here.

    Raises
    ------
    TopologyChangeError
        Where the section topology changes between two stations (not joined yet).
    """
    from implicit_geometry_kernel.blade.field import BladeField

    if shell is None:
        if h is None:
            raise ValueError("give the shell mesh or its edge length h")
        from implicit_geometry_kernel.mesh.shell.shell_mesh import shell_mesh

        shell = shell_mesh(geo, h=float(h), zs=zs)
    if h is None:
        h = float(getattr(getattr(shell, "recipe", None), "h", 0.0) or 0.0) or None
    fld = field if isinstance(field, BladeField) else BladeField(field if field is not None else geo)
    cols = _shell_columns(shell, geo)
    Z = np.asarray(sorted(cols), float)
    if len(Z) < 2:
        raise ValueError("the shell mesh has fewer than two stations")

    meshes: list[SectionSolidMesh] = []
    for z in Z:
        loop, webs = cols[float(z)]
        meshes.append(section_solid_mesh(
            geo.section_at(float(z)), element_size=h, rows_per_layer=rows_per_layer, order=order,
            columns=[a for _, a in loop], web_columns={k: [d for _, d in v] for k, v in webs.items()}))
    base = meshes[0]
    NB = base.n_nodes
    ident = base.node_ident
    named = np.array([x is not None for x in ident])
    corner_names = [_corner_names(base, e) for e in range(base.n_elements)]

    # positions of the base topology at every station
    pos = np.empty((len(Z), NB, 2))
    pos[0] = base.nodes
    for k in range(1, len(Z)):
        m = meshes[k]
        where = {x: i for i, x in enumerate(m.node_ident) if x is not None}
        missing = [x for x in ident if x is not None and x not in where]
        extra = len(where) - int(named.sum())
        if missing or extra:
            raise TopologyChangeError(
                f"the section topology changes between z = {Z[k - 1]:.6g} and z = {Z[k]:.6g} "
                f"({len(missing)} wall nodes of the first station missing, {max(extra, 0)} new); "
                "the layered solid does not join topology changes yet")
        wall = np.full((NB, 2), np.nan)
        idx = np.array([where[x] for x in ident if x is not None], int)
        wall[named] = m.nodes[idx] - base.nodes[named]
        pos[k] = base.nodes + _extend(base, wall)

    # element t per station (a wall element's run parameter moves along the span)
    t_at = np.empty((len(Z), base.n_elements))
    t_at[0] = base.element_t
    for k in range(1, len(Z)):
        m = meshes[k]
        by_corners = {_corner_names(m, e): e for e in range(m.n_elements)}
        for e in range(base.n_elements):
            j = by_corners.get(corner_names[e]) if corner_names[e] is not None else None
            t_at[k, e] = m.element_t[j] if j is not None else base.element_t[e]

    # nodes: every section node at every station, then the spanwise mid-side nodes
    K = len(Z)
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
        return k * NB + int(i)

    def mid(k: int, i: int) -> int:
        return K * NB + k * NB + int(i)

    elements: list[np.ndarray] = []
    kinds: list[str] = []
    bays: list[int] = []
    sec_el: list[int] = []
    for k in range(K - 1):
        for e, (el, kind) in enumerate(zip(base.elements, base.kinds)):
            nc = 4 if kind[0] == "Q" else 3
            c = [int(x) for x in el[:nc]]
            conn = [at(k, i) for i in c] + [at(k + 1, i) for i in c]
            if quad:
                ms = [int(x) for x in el[nc:]]
                conn += [at(k, i) for i in ms] + [at(k + 1, i) for i in ms] + [mid(k, i) for i in c]
            elements.append(np.asarray(conn, int))
            kinds.append(_SWEPT[kind])
            bays.append(k)
            sec_el.append(e)

    # keep only the nodes the elements use
    used = np.zeros(len(X), bool)
    for el in elements:
        used[el] = True
    new = -np.ones(len(X), int)
    new[used] = np.arange(int(used.sum()))
    elements = [new[el] for el in elements]
    st = np.concatenate(station)[used]
    sn = np.concatenate(section_node)[used]

    # each node's shell node: the shell node of its column, at its station
    shell_of = _shell_links(base, meshes, cols, Z, float(h or 0.0))
    node_shell = np.array([shell_of[s][i] if s >= 0 else -1 for s, i in zip(st, sn)], int)

    # frames at each bay's middle
    e1 = np.full((len(elements), 3), np.nan)
    e3 = np.full((len(elements), 3), np.nan)
    sec_el_arr = np.asarray(sec_el, int)
    bay_arr = np.asarray(bays, int)
    for k in range(K - 1):
        zm = 0.5 * (Z[k] + Z[k + 1])
        framed = _with_frames(replace(base, z=float(zm), element_t=0.5 * (t_at[k] + t_at[k + 1])), fld)
        sel = np.flatnonzero(bay_arr == k)
        e1[sel], e3[sel] = framed.e1[sec_el_arr[sel]], framed.e3[sec_el_arr[sel]]

    return LayeredSolidMesh(Z, X[used], tuple(elements), tuple(kinds), bay_arr, sec_el_arr, base,
                            st, sn, node_shell, e1, e3)


def _corner_names(mesh: SectionSolidMesh, e: int) -> Any:
    el, kind = mesh.elements[e], mesh.kinds[e]
    nc = 4 if kind[0] == "Q" else 3
    names = [mesh.node_ident[int(i)] for i in el[:nc]]
    return None if any(x is None for x in names) else frozenset(names)


def _shell_links(base: SectionSolidMesh, meshes: list[SectionSolidMesh], cols: dict, Z: np.ndarray,
                 h: float) -> list[np.ndarray]:
    """Per station, per base node: the shell node of its column, or -1."""
    out = []
    tol = _LINK * (h or 1.0)
    for k, z in enumerate(Z):
        m = meshes[k]
        where = {x: i for i, x in enumerate(m.node_ident) if x is not None}
        loop, webs = cols[float(z)]
        la = np.array([a for _, a in loop]) if loop else np.zeros(0)
        ln = np.array([i for i, _ in loop], int) if loop else np.zeros(0, int)
        L = None
        link = -np.ones(base.n_nodes, int)
        for i, name in enumerate(base.node_ident):
            if name is None or name[0] == "mid":
                continue
            j = where.get(name)
            if j is None:
                continue
            if name[0] == "loop" and la.size:
                if L is None:
                    L = float(np.max(la)) + 1.0
                d = np.abs(la - m.node_a[j])
                q = int(np.argmin(d))
                if d[q] <= tol:
                    link[i] = ln[q]
            elif name[0] == "web":
                pts = webs.get(m.node_host[j], [])
                if pts:
                    d = np.abs(np.array([x for _, x in pts]) - m.node_a[j])
                    q = int(np.argmin(d))
                    if d[q] <= tol:
                        link[i] = pts[q][0]
        out.append(link)
    return out
