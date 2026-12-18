"""A probe of the shell mesh: the mesh's own section in a plane (decision 0041, plan CR11).

``probe_mesh(mesh, z)`` cuts the skin, web and trailing-edge bond elements of a :class:`ShellMesh` with the plane
of constant ``z`` (or any plane, given by a point and a normal) and returns a
:class:`MeshSection`: one segment per element the plane crosses, each with the element
id, its partition, surface and laminate data, and, for each of its two ends, the mesh
edge it lies on and the weight along that edge, so any nodal field interpolates onto
the section without a search.

At a mesh station the section is made of the mesh's own station nodes, exactly; between
stations it is the plane through the mesh's straight-edged elements, so it is within the
mesh's own error of the blade field there. A shell model reads its results on a section
this way instead of finding nodes by their distance from a station.

Skin, web and trailing-edge bond elements are cut. A member that starts at a station
(a web, or the bond where the closure has just pinched) is in that station's section:
its first edge is taken from the bay above. Ribs and the tip closure lie in planes of
their own and are left out.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import ArrayLike

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__ = ["MeshSection", "MeshSegment", "probe", "probe_mesh"]

_SHEET = ("skin", "web", "trailing_edge_bond")


@dataclass(frozen=True)
class MeshSegment:
    """Where the plane crosses one element.

    ``points`` ``(2, 3)`` are blade-frame positions; ``edges`` ``(2, 2)`` the node ids of
    the mesh edge each end lies on and ``weights`` ``(2,)`` the weight of the edge's
    second node (``p = (1 - w) x_a + w x_b``). An end at a node has ``w`` 0 or 1.
    """

    element: int
    partition: str
    surface: str
    name: str
    points: np.ndarray
    edges: np.ndarray
    weights: np.ndarray
    thickness: float
    eccentricity: float
    layers: tuple[str, ...]
    layer_thicknesses: tuple[float, ...]
    layer_angles: tuple[float, ...] = ()
    """The element's layer fibre angles (rad about its E's ``e1``; :attr:`ShellMesh.layer_angles`), or empty."""

    def interpolate(self, nodal: ArrayLike) -> np.ndarray:
        """A nodal field ``(n_nodes, ...)`` at the segment's two ends."""
        f = np.asarray(nodal, float)
        a, b = f[self.edges[:, 0]], f[self.edges[:, 1]]
        w = self.weights.reshape((2,) + (1,) * (f.ndim - 1))
        return (1.0 - w) * a + w * b


@dataclass(frozen=True)
class MeshSection:
    """The section of a shell mesh in a plane. See :func:`probe_mesh`."""

    origin: np.ndarray
    normal: np.ndarray
    segments: tuple[MeshSegment, ...]
    at_station: bool

    @property
    def z(self) -> float:
        return float(self.origin[2])

    def points(self) -> np.ndarray:
        """All segment ends, ``(2 n, 3)``."""
        if not self.segments:
            return np.zeros((0, 3))
        return np.vstack([s.points for s in self.segments])

    def by_partition(self) -> dict[str, tuple[MeshSegment, ...]]:
        out: dict[str, list[MeshSegment]] = {}
        for s in self.segments:
            out.setdefault(s.partition, []).append(s)
        return {k: tuple(v) for k, v in out.items()}


def _element_cut(ids: tuple[int, ...], h: np.ndarray, tol: float) -> list[tuple[int, int, float]]:
    """The (node a, node b, weight) points where the plane meets an element's edges."""
    pts: list[tuple[int, int, float]] = []
    loop = list(dict.fromkeys(ids))  # collapsed corners appear once
    n = len(loop)
    for k in range(n):
        a, b = loop[k], loop[(k + 1) % n]
        ha, hb = h[a], h[b]
        if abs(ha) <= tol:
            hit = (a, a, 0.0)
        elif abs(hb) <= tol:
            continue  # taken as the next edge's first node
        elif (ha < 0.0) != (hb < 0.0):
            hit = (a, b, float(ha / (ha - hb)))
        else:
            continue
        key = hit[0] if hit[2] == 0.0 else None
        if key is not None and any(p[0] == key and p[2] == 0.0 for p in pts):
            continue
        pts.append(hit)
    return pts


def probe_mesh(mesh: Any, z: float | None = None, *, origin: ArrayLike | None = None,
          normal: ArrayLike | None = None) -> MeshSection:
    """The section of ``mesh`` in the plane ``z`` = const, or through ``origin`` normal to ``normal``.

    An element is cut when its nodes lie on both sides of the plane or the plane passes
    through one of its edges; an element that only touches the plane at its lower edge
    is left to the element below it, so a station is cut once.

    A :class:`~implicit_geometry_kernel.mesh.QuadraticShellMesh` is cut through its
    corner mesh (``mesh.linear``, whose node ids it keeps): segment ends lie on the
    straight corner edges, and the mid-side node of a cut edge is ``mesh.mid_edge``'s.
    """
    if (z is None) == (origin is None):
        raise ValueError("give z, or origin and normal")
    if origin is None:
        o = np.array([0.0, 0.0, float(z)])  # type: ignore[arg-type]
        nv = np.array([0.0, 0.0, 1.0])
    else:
        o = np.asarray(origin, float).reshape(3)
        nv = np.asarray(normal if normal is not None else (0.0, 0.0, 1.0), float).reshape(3)
        nv = nv / np.linalg.norm(nv)
    mesh = getattr(mesh, "linear", mesh)  # a quadratic mesh: its corners
    X = np.asarray(mesh.nodes, float)
    scale = max(1.0, float(np.abs(X).max()))
    tol = DEFAULT_TOLERANCES.coincident_at(scale)
    h = (X - o) @ nv
    h = np.where(np.abs(h) <= tol, 0.0, h)
    sheet = [i for i, s in enumerate(mesh.surface) if s in _SHEET]
    root = _all_above(h, mesh, sheet)  # the plane is the mesh's root: cut the bay above it
    segs: list[MeshSegment] = []
    at_station = False
    for i in sheet:
        ids = mesh.elements[i]
        hi = h[list(ids)]
        lo_, hi_ = float(hi.min()), float(hi.max())
        crosses = lo_ < 0.0 < hi_
        lower_edge = lo_ < 0.0 and hi_ == 0.0  # the plane runs along the element's upper edge
        root_edge = root and lo_ == 0.0 < hi_
        if not (crosses or lower_edge or root_edge):
            continue
        cut = _element_cut(ids, h, tol)
        if len(cut) < 2:
            continue
        if lower_edge or root_edge:
            at_station = True
        cut = cut[:2]
        edges = np.array([[a, b] for a, b, _ in cut], int)
        w = np.array([c[2] for c in cut], float)
        segs.append(_segment(mesh, X, i, edges, w))
    if at_station and not root:
        segs.extend(_starting_here(mesh, X, h, sheet, segs))
    return MeshSection(o, nv, tuple(segs), at_station)


def _segment(mesh: Any, X: np.ndarray, i: int, edges: np.ndarray, w: np.ndarray) -> MeshSegment:
    P = (1.0 - w)[:, None] * X[edges[:, 0]] + w[:, None] * X[edges[:, 1]]
    return MeshSegment(
        element=i, partition=mesh.partition[i], surface=mesh.surface[i], name=mesh.name[i], points=P,
        edges=edges, weights=w, thickness=float(mesh.thickness[i]), eccentricity=float(mesh.eccentricity[i]),
        layers=tuple(mesh.layers[i]) if mesh.layers else (),
        layer_thicknesses=tuple(mesh.layer_thicknesses[i]) if mesh.layer_thicknesses else (),
        layer_angles=tuple(getattr(mesh, "layer_angles", ())[i]) if getattr(mesh, "layer_angles", ()) else (),
    )


def _starting_here(mesh: Any, X: np.ndarray, h: np.ndarray, sheet: list[int],
                   segs: list[MeshSegment]) -> list[MeshSegment]:
    """Segments on station edges that only the bay above owns.

    A member that starts at this station (a web, or the trailing-edge bond where the
    closure has just pinched) has no element below the plane, so the cut of the bay
    below misses its first edge; it is taken from the element above.
    """
    have = {frozenset((int(s.edges[0, 0]), int(s.edges[1, 0]))) for s in segs if not s.weights.any()}
    out: list[MeshSegment] = []
    for i in sheet:
        ids = list(dict.fromkeys(mesh.elements[i]))
        hi = h[ids]
        if not (float(hi.min()) == 0.0 < float(hi.max())):
            continue
        for k, a in enumerate(ids):
            b = ids[(k + 1) % len(ids)]
            key = frozenset((a, b))
            if h[a] == 0.0 and h[b] == 0.0 and key not in have:
                have.add(key)
                out.append(_segment(mesh, X, i, np.array([[a, a], [b, b]], int), np.zeros(2)))
    return out


def _all_above(h: np.ndarray, mesh: Any, sheet: list[int]) -> bool:
    """True when no sheet node lies below the plane: the plane is the mesh's root."""
    nodes = np.unique(np.concatenate([np.asarray(mesh.elements[i]) for i in sheet])) if sheet else np.zeros(0, int)
    return bool(nodes.size) and float(h[nodes].min()) >= 0.0


probe = probe_mesh  # old name; ``mesh.probe`` warns until 0.9.17
