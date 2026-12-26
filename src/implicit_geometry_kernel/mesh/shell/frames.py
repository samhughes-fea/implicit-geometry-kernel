"""Geometric frames on a shell mesh: oriented normals, reference frames, directors, seam checks.

Geometry only (decision 0001): a frame here is a rotation built from the
surface and a reference direction the caller chooses. The kernel names no
fibre or ply; a consumer turns the angle it reports into a ply angle.

Every value comes from the partition's analytic
:class:`~implicit_geometry_kernel.blade.patch.PartitionPatch` (decision 0017),
oriented so that the normal agrees with the element normals of the
:class:`~implicit_geometry_kernel.mesh.shell.ShellMesh` (out of the section on
the skin, towards the trailing edge on webs, ``+z`` on ribs and the tip).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar, Sequence

import numpy as np

from implicit_geometry_kernel._numeric import unit_rows

from implicit_geometry_kernel.mesh.shell.fields import element_normals, surface_tensors

_FLAT = ("rib", "tip_closure")


def _members(mesh, partition: str) -> list[int]:
    members = [i for i, p in enumerate(mesh.partition) if p == partition]
    if not members:
        raise ValueError(f"no elements on partition {partition!r}")
    return members


def _node_mesh_normals(mesh, members: Sequence[int], elnorm: np.ndarray) -> dict[int, np.ndarray]:
    acc: dict[int, np.ndarray] = {}
    for i in members:
        for k in mesh.elements[i]:
            acc[k] = acc.get(k, 0.0) + elnorm[i]
    return acc


@dataclass(frozen=True)
class ReferenceFrames:
    """Orthonormal frames at sample points of one partition.

    ``frame`` holds the laminate frame E at each point, rows in ``xyz``
    (``FIELD_FRAMES``, plan CR14), so ``frames.typed_field(rf, "frame")`` maps to
    any kernel frame and a vector in E maps out with these bases.

    Attributes
    ----------
    partition:
        The partition sampled.
    node, element, xi, eta, weight:
        Where each frame is, as on ``mesh.shell.fields.TensorSamples``.
    frame:
        ``(n, 3, 3)``; rows ``e1``, ``e2``, ``e3``. ``e3`` is the surface normal
        in the mesh's sense, ``e1`` the reference axis projected onto the
        tangent plane, ``e2 = e3 x e1``.
    angle:
        Angle from the partition's own ``t`` direction (``x_t``, in the tangent
        plane) to ``e1``, about ``e3``, radians. On ribs and the tip, from ``+x``.
    fallback:
        True where the reference axis was within ``tol`` of the normal and the
        fallback axis was projected instead.
    """

    FIELD_FRAMES: ClassVar[dict] = {
        "node": (None, "scalar", "index"), "element": (None, "scalar", "index"), "xi": (None, "parametric", "1"),
        "eta": (None, "parametric", "1"), "weight": (None, "scalar", "1"), "frame": ("xyz", "vector", "1"),
        "angle": (None, "scalar", "rad"), "fallback": (None, "scalar", "index"),
    }
    FIELD_ATLAS: ClassVar[dict] = {"E": "frame"}

    partition: str
    node: np.ndarray
    element: np.ndarray
    xi: np.ndarray
    eta: np.ndarray
    weight: np.ndarray
    frame: np.ndarray
    angle: np.ndarray
    fallback: np.ndarray


def _project(axis, fallback, normal: np.ndarray, tol: float, force: bool = False) -> tuple[np.ndarray, np.ndarray]:
    a = np.broadcast_to(np.asarray(axis, float), normal.shape)
    b = np.broadcast_to(np.asarray(fallback, float), normal.shape)
    pa = a - np.einsum("ij,ij->i", a, normal)[:, None] * normal
    na = np.linalg.norm(pa, axis=1)
    use_b = (na < tol * np.linalg.norm(a, axis=1)) | force
    pb = b - np.einsum("ij,ij->i", b, normal)[:, None] * normal
    e1 = np.where(use_b[:, None], pb, pa)
    norm = np.linalg.norm(e1, axis=1, keepdims=True)
    if np.any(norm[:, 0] < 1e-12):
        raise ValueError("both the reference axis and the fallback axis are normal to the surface somewhere")
    return e1 / norm, use_b


def axis_directions(geo, z: Sequence[float] | np.ndarray) -> np.ndarray:
    """The reference axis tangent ``d3`` at each ``z``, ``(n, 3)`` unit: the default reference axis of E.

    Decision 0044: the laminate frame E takes ``e1`` from the blade's reference axis
    tangent projected onto the surface, so on a prebent or swept blade the ply
    reference follows the axis. On a straight axis the tangent is ``+z`` exactly.
    With no ``geo`` it is ``+z``.
    """
    zq = np.atleast_1d(np.asarray(z, float)).ravel()
    if geo is None:
        return np.tile([0.0, 0.0, 1.0], (zq.size, 1))
    from implicit_geometry_kernel.blade.reference_axis import reference_axis

    return np.asarray(reference_axis(geo).tangent(list(zq)), float).reshape(zq.size, 3)


def chord_directions(geo, z: Sequence[float] | np.ndarray) -> np.ndarray:
    """The section's chord direction at each ``z``, leading edge to trailing edge, as placed.

    ``(cos tau, -sin tau, 0)`` with ``tau`` the placement twist: the twisted chord in a
    plane of constant ``z``, the same ``e1`` as
    :func:`~implicit_geometry_kernel.blade.reference_axis_frames` before its projection
    normal to a bent axis.

    Parameters
    ----------
    geo : object
        The blade geometry.
    z : collections.abc.Sequence or numpy.ndarray
        Span positions, in metres.

    Returns
    -------
    numpy.ndarray
        Unit chord directions in xyz, shape ``(len(z), 3)``.
    """
    tau = np.radians([geo._placement_twist(float(geo.interpolate(float(zi))[1])) for zi in np.ravel(z)])
    return np.stack([np.cos(tau), -np.sin(tau), np.zeros_like(tau)], axis=1)


@dataclass(frozen=True)
class ElementAxes:
    """One reference frame per element, at its centroid.

    ``e1`` and ``e3`` are in ``xyz`` (``FIELD_FRAMES``, plan CR14); :attr:`basis`
    gives the per-element laminate frame E.

    Attributes
    ----------
    e1:
        ``(n_elements, 3)``: the reference axis projected onto the element plane,
        unit.
    e3:
        ``(n_elements, 3)``: the element normal (``mesh.shell.fields.element_normals``).
    edge_angle:
        ``(n_elements,)``, radians: angle from the element's first edge (node 0 to
        node 1, projected onto its plane) to ``e1``, positive about ``e3``.
    fallback:
        True where the reference axis was within ``tol`` of the normal (ribs and
        the tip closure under the default ``+z``) and the section's chord was
        projected instead.
    """

    FIELD_FRAMES: ClassVar[dict] = {
        "e1": ("xyz", "vector", "1"), "e3": ("xyz", "vector", "1"),
        "edge_angle": (None, "scalar", "rad"), "fallback": (None, "scalar", "index"),
    }
    FIELD_ATLAS: ClassVar[dict] = {"E": "basis"}

    @property
    def basis(self) -> np.ndarray:
        """The laminate frame E of each element, ``(n_elements, 3, 3)``, rows ``e1``, ``e3 x e1``, ``e3`` in ``xyz``."""
        e1, e3 = np.asarray(self.e1, float), np.asarray(self.e3, float)
        return np.stack([e1, np.cross(e3, e1), e3], axis=1)

    e1: np.ndarray
    e3: np.ndarray
    edge_angle: np.ndarray
    fallback: np.ndarray


def element_axes(mesh, geo=None, *, axis: Sequence[float] | None = None, tol: float = 1e-3) -> ElementAxes:
    """The reference axis on every element, and its angle from the element's first edge.

    The whole-mesh, per-element companion of :func:`reference_frames`: ``e1`` is
    the reference axis projected onto the element plane. By default the reference
    axis is the blade's axis tangent ``d3`` at the element's centroid ``z``
    (:func:`axis_directions`, decision 0044; ``+z`` on a straight axis or with no
    ``geo``); a given ``axis`` is one fixed global direction. On a rib or the tip
    closure under the default axis, and wherever the projection is below
    ``tol |axis|``, the twisted chord of the section at the element's centroid ``z``
    (:func:`chord_directions`, decision 0026) is projected instead, or ``+x`` with no
    ``geo``. ``edge_angle`` is the angle of ``e1`` from the element's first edge,
    which is how a solver orients a shell element's material axes. Geometry only: a
    consumer adds its ply angle.
    """
    nodes = np.asarray(mesh.nodes, float)
    e3 = element_normals(mesh)
    n = len(mesh.elements)
    if n == 0:
        empty = np.zeros((0, 3))
        return ElementAxes(empty, empty, np.zeros(0), np.zeros(0, bool))
    centroid_z = np.array([nodes[list(e), 2].mean() for e in mesh.elements])
    a = axis_directions(geo, centroid_z) if axis is None else np.broadcast_to(np.asarray(axis, float), e3.shape)
    pa = a - np.einsum("ij,ij->i", a, e3)[:, None] * e3
    fallback = np.linalg.norm(pa, axis=1) < tol * np.linalg.norm(a, axis=1)
    if axis is None:  # a rib or the tip closure takes the chord, also where a bent axis leans out of its normal
        fallback |= np.array([kind in _FLAT for kind in mesh.surface], bool)
    if np.any(fallback):
        b = (chord_directions(geo, centroid_z[fallback]) if geo is not None
             else np.tile([1.0, 0.0, 0.0], (int(fallback.sum()), 1)))
        nb = e3[fallback]
        pa[fallback] = b - np.einsum("ij,ij->i", b, nb)[:, None] * nb
    norm = np.linalg.norm(pa, axis=1)
    if np.any(norm < 1e-12):
        raise ValueError("both the reference axis and the chord are normal to an element")
    e1 = pa / norm[:, None]
    first = np.array([nodes[e[1]] - nodes[e[0]] for e in mesh.elements])
    first -= np.einsum("ij,ij->i", first, e3)[:, None] * e3
    first = unit_rows(first, what="in-plane first element edge")
    angle = np.arctan2(np.einsum("ij,ij->i", np.cross(first, e1), e3), np.einsum("ij,ij->i", first, e1))
    return ElementAxes(e1, e3, angle, fallback)


def _sample_z(mesh, node: np.ndarray, element: np.ndarray) -> np.ndarray:
    xyz = np.asarray(mesh.nodes, float)
    zs = np.empty(len(node))
    for k, (n, e) in enumerate(zip(node, element)):
        zs[k] = xyz[n, 2] if n >= 0 else float(np.mean(xyz[list(mesh.elements[e]), 2]))
    return zs


def reference_frames(mesh, geo, *, partition: str, axis: Sequence[float] | None = None,
                     fallback: Sequence[float] | None = None, at: str = "nodes", order: int = 2,
                     tol: float = 1e-3, n_t: int = 33) -> ReferenceFrames:
    """Frames from a global reference axis projected onto the surface, on one partition.

    ``e3`` is the surface normal oriented like the mesh's element normals;
    ``e1 = P axis / |P axis|`` with ``P = 1 - e3 e3^T``; where ``|P axis|`` is
    below ``tol |axis|`` (the axis is nearly normal, as ``+z`` is on a rib),
    ``fallback`` is projected instead and the point is flagged. The default
    axis is the blade's reference axis tangent ``d3`` at the point's ``z``
    (:func:`axis_directions`, decision 0044), which runs along the span on skin
    and webs and is ``+z`` on a straight axis; under it every point of a rib or the
    tip closure takes the fallback. The default fallback is
    the section's twisted chord at the point's ``z`` (:func:`chord_directions`,
    decision 0026), so a rib or the tip closure takes the chord of the section it
    sits in; with no ``geo`` it is ``+x``. A given ``fallback`` is used as it is.

    ``at`` is ``"nodes"``, ``"centroids"`` or ``"gauss"`` on skin, web and
    stringer partitions, as in
    ``mesh.shell.fields.surface_tensors``. Rib and
    tip-closure partitions are flat in a plane of constant z: their frames are
    exact, at nodes or centroids only.

    Parameters
    ----------
    mesh : ShellMesh
        The shell mesh.
    geo : object
        The blade geometry, for the chord fallback; ``None`` falls back to ``+x``.
    partition : str
        Name of the partition to frame.
    axis : collections.abc.Sequence, optional
        One fixed global reference axis projected onto the surface; ``None`` (the
        default) is the blade's axis tangent at each point's ``z``.
    fallback : collections.abc.Sequence, optional
        Axis used where ``axis`` is nearly normal; ``None`` uses the section chord.
    at : str, optional
        ``"nodes"``, ``"centroids"`` or ``"gauss"``.
    order : int, optional
        Gauss order when ``at="gauss"``.
    tol : float, optional
        Fraction of ``|axis|`` below which the fallback is used.
    n_t : int, optional
        Samples across the partition used to place Gauss points.

    Returns
    -------
    ReferenceFrames
    """
    members = _members(mesh, partition)
    elnorm = element_normals(mesh)
    if all(mesh.surface[i] in _FLAT for i in members):
        if at not in ("nodes", "centroids"):
            raise ValueError("rib and tip-closure frames are given at nodes or centroids")
        if at == "nodes":
            node = np.array(sorted({k for i in members for k in mesh.elements[i]}), int)
            element = np.full(node.size, -1)
        else:
            element = np.asarray(members, int)
            node = np.full(element.size, -1)
        sign = np.sign(np.mean(elnorm[members, 2])) or 1.0
        e3 = np.tile([0.0, 0.0, sign], (node.size, 1))
        tdir = np.tile([1.0, 0.0, 0.0], (node.size, 1))
        nan = np.full(node.size, np.nan)
        xi = eta = weight = nan
    else:
        samples = surface_tensors(mesh, geo, partition=partition, at=at, order=order, n_t=n_t)
        st = samples.tensors
        node, element = samples.node, samples.element
        xi, eta, weight = samples.xi, samples.eta, samples.weight
        if at == "nodes":
            acc = _node_mesh_normals(mesh, members, elnorm)
            ref = np.array([acc[k] for k in node])
        else:
            ref = elnorm[element]
        flip = np.where(np.einsum("ij,ij->i", st.normal, ref) < 0.0, -1.0, 1.0)
        e3 = st.normal * flip[:, None]
        tdir = st.x_t / np.linalg.norm(st.x_t, axis=1, keepdims=True)
    zs = _sample_z(mesh, np.asarray(node, int), np.asarray(element, int))
    if fallback is not None:
        back = np.asarray(fallback, float)
    elif geo is not None:
        back = chord_directions(geo, zs)
    else:
        back = np.array([1.0, 0.0, 0.0])
    flat = axis is None and all(mesh.surface[i] in _FLAT for i in members)
    e1, used = _project(axis_directions(geo, zs) if axis is None else axis, back, e3, tol, force=flat)
    e2 = np.cross(e3, e1)
    frame = np.stack([e1, e2, e3], axis=1)
    angle = np.arctan2(np.einsum("ij,ij->i", np.cross(tdir, e1), e3), np.einsum("ij,ij->i", tdir, e1))
    return ReferenceFrames(partition, np.asarray(node, int), np.asarray(element, int), np.asarray(xi, float),
                           np.asarray(eta, float), np.asarray(weight, float), frame, angle, used)


def nodal_directors(mesh, geo, *, partitions: Sequence[str] | None = None, n_t: int = 33) -> dict[str, np.ndarray]:
    """One unit director per node per partition, from the patch, in the mesh's normal sense.

    Every element of a partition sees the same director at a shared node, so
    a curved-shell element's director field is continuous inside a partition.
    At a seam each side keeps its own (a fold such as a web foot or a sharp
    trailing edge is a real corner). Rib and tip-closure nodes get ``+-z``
    exactly, as their elements' normals.

    Returns
    -------
    dict
        ``{partition: (n_nodes, 3)}``; NaN at nodes off the partition.
    """
    names = sorted(set(mesh.partition)) if partitions is None else list(partitions)
    n = len(mesh.nodes)
    out: dict[str, np.ndarray] = {}
    for part in names:
        rf = reference_frames(mesh, geo, partition=part, at="nodes", n_t=n_t)
        d = np.full((n, 3), np.nan)
        d[rf.node] = rf.frame[:, 2]
        out[part] = d
    return out


@dataclass(frozen=True)
class SeamReport:
    """Normal jump across one partition boundary of the skin.

    ``line`` is the skeleton key, ``partitions`` the two skin partitions that
    meet there, ``max_angle_deg`` the largest angle between their oriented
    patch normals at the line's shared nodes, and ``n_nodes`` how many nodes
    were compared.
    """

    line: tuple
    partitions: tuple[str, str]
    max_angle_deg: float
    n_nodes: int


def check_seams(mesh, geo, *, n_t: int = 33) -> tuple[SeamReport, ...]:
    """Normal jumps across every skin partition boundary of a partition mesh.

    The skin's outer surface is smooth across a partition boundary (a cap
    edge, a band edge), so the two partitions' normals there should agree; a
    jump measures how well each side's patch reproduces the shared surface.
    Web feet (``junction``) and the loop seam (``ring_start``, a sharp
    trailing edge) are real corners and are not checked. Needs the skeleton
    of the partition mesher; a ruled-strip mesh gives an empty result.
    """
    directors: dict[str, np.ndarray] = {}
    skin = {p for p, s in zip(mesh.partition, mesh.surface) if s == "skin"}
    node_parts: dict[int, set] = {}
    for p, conn in zip(mesh.partition, mesh.elements):
        if p in skin:
            for k in conn:
                node_parts.setdefault(k, set()).add(p)
    out = []
    for line in getattr(mesh, "skeleton", ()):
        if line.kind != "partition_boundary":
            continue
        nodes = [int(k) for k, held in zip(line.node, line.held) if k >= 0 and not held]
        pairs: dict[tuple[str, str], list[float]] = {}
        for k in nodes:
            parts = sorted(node_parts.get(k, ()))
            if len(parts) != 2:
                continue
            for p in parts:
                if p not in directors:
                    directors[p] = nodal_directors(mesh, geo, partitions=[p], n_t=n_t)[p]
            a, b = directors[parts[0]][k], directors[parts[1]][k]
            if np.all(np.isfinite(a)) and np.all(np.isfinite(b)):
                pairs.setdefault((parts[0], parts[1]), []).append(float(np.degrees(np.arccos(np.clip(a @ b, -1, 1)))))
        for pair, angles in pairs.items():
            out.append(SeamReport(tuple(line.key), pair, max(angles), len(angles)))
    return tuple(out)


__all__ = ["ElementAxes", "ReferenceFrames", "SeamReport", "check_seams", "chord_directions", "element_axes",
           "element_normals", "nodal_directors", "reference_frames"]
