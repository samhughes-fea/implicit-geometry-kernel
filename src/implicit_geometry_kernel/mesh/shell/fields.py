"""Per-element (t, z) coordinates, thickness fields and per-node thickness on a shell mesh.

Decision 0014 makes thickness a field ``t = f(s, z)`` on each partition, with
``t`` the normalised arc length across the partition. These helpers place every
skin and web element on its partition's (t, z) patch, sample
:class:`~implicit_geometry_kernel.structure.ThicknessField` objects there, and
give each node a thickness. Properties only: node positions never change
(decision 0016).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping, Sequence

import numpy as np


from implicit_geometry_kernel._numeric import segment_param
from implicit_geometry_kernel.geos import signed_area
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

from implicit_geometry_kernel.blade.loft.parallel_cuts import shell_graph_at
from implicit_geometry_kernel.mesh.extent_checks import extent_problems
from implicit_geometry_kernel.mesh.shell.face_coordinates import FACE_HOST, RUN_SURFACES, face_coordinates
from implicit_geometry_kernel.blade.hosts import check_rule_on_piece, piece_map, region_of, resolve_insets
from implicit_geometry_kernel.blade.skeleton import run_t


def _project_t(points: np.ndarray, xy: np.ndarray) -> float:
    """Normalised arc length of the closest point on a polyline to ``xy``."""
    pts = np.asarray(points, float)[:, :2]
    if len(pts) < 2:
        return 0.0
    tt = run_t(pts)
    a, b = pts[:-1], pts[1:]
    ab = b - a
    w = segment_param(np.einsum("ij,ij->i", xy[None, :] - a, ab), np.einsum("ij,ij->i", ab, ab))
    foot = a + w[:, None] * ab
    k = int(np.argmin(np.linalg.norm(foot - xy[None, :], axis=1)))
    return float(tt[k] + w[k] * (tt[k + 1] - tt[k]))


#: Surfaces that lie in a plane of constant ``z``; every other element is on a run of the shell graph.
_PLANE_SURFACES = ("rib", "tip_closure")

#: How far into its bay, as a share of the way to the element's centroid, a node is read on a partition
#: that its own row no longer has.
_INSIDE_BAY = 1e-6

#: Mesh rows searched for an element's partition where the section at the element
#: has none: the two ends of its bay and one row either side.
_NEAR_ROWS = 4


def element_tz(mesh, geo) -> tuple[np.ndarray, np.ndarray]:
    """``(t, z)`` of each element's centroid on its partition's patch.

    ``t`` is NaN for rib and tip-closure elements, which have no (t, z) patch.
    ``z`` is the centroid's span position. Where the element's partition is not in
    the section there, both are read where it is: the mean over the element's
    nodes that have the partition (BG-136), and with no such node the closest
    point on the partition at the nearest mesh station that has it (BG-201). A
    layer or a field given on the partition is then looked up on its span.
    """
    nodes = np.asarray(mesh.nodes, float)
    n = len(mesh.elements)
    t = np.full(n, np.nan)
    z = np.empty(n)
    cache: dict = {}
    for i, conn in enumerate(mesh.elements):
        c = nodes[list(conn)].mean(axis=0)
        z[i] = float(c[2])
        if mesh.surface[i] in _PLANE_SURFACES:
            continue
        key = round(float(c[2]), 9)
        graph = cache.get(key)
        if graph is None:
            graph = shell_graph_at(geo, float(c[2]))
            cache[key] = graph
        runs = {r.name: r for r in (*graph.loop, *graph.webs, *graph.branches)}
        run = runs.get(mesh.partition[i])
        if run is not None:
            t[i] = _project_t(np.asarray(run.points, float), c[:2])
            continue
        # An element that lies in one station's plane (where partitions merge on a
        # row) has its centroid off the mid-surface; its nodes are on it.
        at_nodes = np.array([_node_t_on(geo, cache, mesh.partition[i], nodes[j]) for j in conn])
        if np.isfinite(at_nodes).any():
            on = np.isfinite(at_nodes)
            z_on = nodes[list(conn), 2][on]
            # The mean of equal numbers can round past them, off the partition's end.
            t[i], z[i] = float(at_nodes[on].mean()), float(np.clip(z_on.mean(), z_on.min(), z_on.max()))
            continue
        for zj in sorted(_mesh_stations(mesh), key=lambda v: abs(v - z[i]))[:_NEAR_ROWS]:
            t_row = _node_t_on(geo, cache, mesh.partition[i], np.array([c[0], c[1], zj]))
            if np.isfinite(t_row):
                t[i], z[i] = t_row, zj
                break
    return t, z


def sample_thickness(mesh, geo, fields: Mapping[str, Any]) -> np.ndarray:
    """Element thickness with ``fields`` (``{partition name: ThicknessField}``) applied.

    Elements on a partition in ``fields`` take the field at their centroid's
    (t, z); every other element keeps :attr:`ShellMesh.thickness`.
    """
    out = np.array(mesh.thickness, float, copy=True)
    if not fields:
        return out
    t, z = element_tz(mesh, geo)
    for i, part in enumerate(mesh.partition):
        field = fields.get(part)
        if field is not None and np.isfinite(t[i]):
            out[i] = float(np.asarray(field(t[i], z[i])))
    if np.any(out < 0.0):
        raise ValueError("a thickness field returned a negative thickness")
    return out


def node_thickness(mesh, thickness: np.ndarray | None = None, *, partition: str | None = None) -> np.ndarray:
    """Area-weighted mean thickness of the elements around each node, metres.

    ``thickness`` defaults to :attr:`ShellMesh.thickness`. With ``partition``,
    only that partition's elements count, so a node on a partition boundary gets
    that side's value (no averaging across the step); nodes off the partition
    are NaN.
    """
    th = np.asarray(mesh.thickness if thickness is None else thickness, float)
    nodes = np.asarray(mesh.nodes, float)
    total = np.zeros(len(nodes))
    weight = np.zeros(len(nodes))
    for i, conn in enumerate(mesh.elements):
        if partition is not None and mesh.partition[i] != partition:
            continue
        pts = nodes[list(conn)]
        c = pts.mean(axis=0)
        area = 0.0
        for a, b in zip(pts, np.roll(pts, -1, axis=0)):
            area += 0.5 * float(np.linalg.norm(np.cross(a - c, b - c)))
        for j in conn:
            total[j] += area * th[i]
            weight[j] += area
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(weight > 0.0, total / weight, np.nan)


def _patch_for(mesh, geo, patches: dict, part: str, n_t: int, curvature_tol: float):
    """The partition's patch over the mesh stations where it exists (cached in ``patches``), or None."""
    from implicit_geometry_kernel.blade.patch import PartitionPatch

    patch = patches.get(part, False)
    if patch is not False:
        return patch
    present = []
    for zs in sorted(float(v) for v in mesh.stations):
        graph = shell_graph_at(geo, zs)
        if any(r.name == part for r in (*graph.loop, *graph.webs, *graph.branches)):
            present.append(zs)
    try:
        patch = PartitionPatch(geo, part, present, n_t=n_t, sampling="flag", curvature_tol=curvature_tol)
    except ValueError as exc:
        from implicit_geometry_kernel.provenance import emit_event
        emit_event("fallback", "mesh.shell.fields", "no partition patch for this part, so it has no surface tensors", error=str(exc))
        patch = None
    patches[part] = patch
    return patch


_ISOTROPIC = ("FLAT", "UMBILIC")


def _curvature_frame(sp: Mapping[str, np.ndarray], flip: np.ndarray) -> dict[str, np.ndarray]:
    """Signed principal curvatures and a right-handed principal frame (decision 0029).

    ``sp`` holds :meth:`PartitionPatch.surface_many` values; ``flip`` is True
    where the reported normal is the opposite of the patch normal
    ``x_t x x_z``. There the curvatures change sign and swap places, so
    ``k1 <= k2`` still holds and ``d1`` stays the direction of ``k1``. ``d1``
    is turned to point along increasing ``t`` (``d1 . x_t >= 0``), so
    ``theta`` lies in ``(-pi/2, pi/2]``; on ``FLAT`` and ``UMBILIC`` points it
    is the unit ``x_t`` and ``theta`` is 0. ``d2 = normal x d1`` and ``b`` is
    the curvature tensor ``k1 d1 d1^T + k2 d2 d2^T`` in the blade frame.
    """
    flip = np.asarray(flip, bool)
    sign = np.where(flip, -1.0, 1.0)
    normal = sp["normal"] * sign[:, None]
    k1 = np.where(flip, -sp["k2"], sp["k1"]) + 0.0
    k2 = np.where(flip, -sp["k1"], sp["k2"]) + 0.0
    tu = sp["x_t"] / np.linalg.norm(sp["x_t"], axis=1, keepdims=True)
    iso = np.isin(np.asarray(sp["kind"], dtype=object), _ISOTROPIC)
    d1 = np.where(flip[:, None], sp["d2"], sp["d1"])
    d1 = np.where(iso[:, None], tu, d1)
    d1 = d1 - np.einsum("ij,ij->i", d1, normal)[:, None] * normal
    d1 = d1 / np.linalg.norm(d1, axis=1, keepdims=True)
    d1 = d1 * np.where(np.einsum("ij,ij->i", d1, tu) < 0.0, -1.0, 1.0)[:, None]
    d2 = np.cross(normal, d1)
    theta = np.arctan2(np.einsum("ij,ij->i", np.cross(tu, d1), normal), np.einsum("ij,ij->i", tu, d1))
    theta = np.where(iso, 0.0, theta)
    b = k1[:, None, None] * np.einsum("ni,nj->nij", d1, d1) + k2[:, None, None] * np.einsum("ni,nj->nij", d2, d2)
    return {"k1": k1, "k2": k2, "theta": theta, "kind": np.asarray(sp["kind"], dtype=object),
            "d1": d1, "d2": d2, "normal": normal, "b": b}


#: Frame and kind of each key of :func:`element_curvature` and :func:`node_curvature`
#: (plan CR14): pass it to ``frames.typed_field(out, key, declared=CURVATURE_FIELD_FRAMES)``.
CURVATURE_FIELD_FRAMES: dict = {
    "k1": (None, "scalar", "1/m"), "k2": (None, "scalar", "1/m"), "theta": (None, "scalar", "rad"), "kind": (None, "scalar", "index"),
    "d1": ("xyz", "vector", "1"), "d2": ("xyz", "vector", "1"), "normal": ("xyz", "vector", "1"), "b": ("xyz", "tensor", "1/m"),
}
#: Frame and kind of each key of :func:`node_frame` (plan CR14).
NODE_FRAME_FIELD_FRAMES: dict = {"e1": ("xyz", "vector", "1"), "e2": ("xyz", "vector", "1"), "normal": ("xyz", "vector", "1")}


def _empty_curvature(n: int, fill: float = np.nan) -> dict[str, np.ndarray]:
    """Curvature dict of :func:`element_curvature` / :func:`node_curvature` filled with ``fill``."""
    return {"k1": np.full(n, fill), "k2": np.full(n, fill), "theta": np.full(n, fill),
            "kind": np.array([""] * n, dtype=object), "d1": np.full((n, 3), fill),
            "d2": np.full((n, 3), fill), "normal": np.full((n, 3), fill), "b": np.full((n, 3, 3), fill)}


def _put(out: dict[str, np.ndarray], idx, values: Mapping[str, np.ndarray]) -> None:
    for key, val in values.items():
        out[key][idx] = val


def _flat_plane(n: int, normal_sign: np.ndarray | float = 1.0) -> dict[str, np.ndarray]:
    """Curvature dict of ``n`` points on a plane of constant z (ribs, tip closure): exact zeros."""
    s = np.broadcast_to(np.asarray(normal_sign, float), (n,))
    normal = np.zeros((n, 3))
    normal[:, 2] = s
    d1 = np.tile([1.0, 0.0, 0.0], (n, 1))
    return {"k1": np.zeros(n), "k2": np.zeros(n), "theta": np.zeros(n),
            "kind": np.array(["FLAT"] * n, dtype=object), "d1": d1, "d2": np.cross(normal, d1),
            "normal": normal, "b": np.zeros((n, 3, 3))}


def _check_orient(orient: str) -> None:
    if orient not in ("patch", "mesh"):
        raise ValueError("orient must be 'patch' or 'mesh'")


def node_curvature(mesh, geo, *, partition: str, n_t: int = 33, curvature_tol: float = 1e-6,
                   orient: str = "patch") -> dict[str, np.ndarray]:
    """Principal curvatures, directions and kind at each node of one partition (decisions 0017, 0029).

    Each node of ``partition``'s elements is placed on the partition's patch at
    its own (t, z) and evaluated there, so a node on a partition boundary gets
    that side's curvature (no averaging across the boundary). Nodes off the
    partition are NaN with kind ``""``. Rib and tip-closure partitions are flat:
    their nodes get exact zeros and ``FLAT``.

    ``orient`` chooses the normal the signs are measured against, as in
    :func:`element_curvature`; with ``"mesh"`` a node's reference is the sum of
    the normals of the partition's elements around it, as in :func:`node_frame`.

    Returns the same keys as :func:`element_curvature`.

    .. versionchanged:: 0.9.9
        Added ``orient`` and the keys ``d1``, ``d2``, ``normal`` and ``b``;
        ``theta`` lies in ``(-pi/2, pi/2]``.
    """
    _check_orient(orient)
    n = len(mesh.nodes)
    out = _empty_curvature(n)
    members = [i for i, p in enumerate(mesh.partition) if p == partition]
    if not members:
        raise ValueError(f"no elements on partition {partition!r}")
    on = sorted({k for i in members for k in mesh.elements[i]})
    acc: dict[int, np.ndarray] = {}
    if orient == "mesh":
        elnorm = element_normals(mesh)
        for i in members:
            for k in mesh.elements[i]:
                acc[k] = acc.get(k, 0.0) + elnorm[i]
    if all(mesh.surface[i] in ("rib", "tip_closure") for i in members):
        sign = np.array([1.0 if orient == "patch" or acc[k][2] >= 0.0 else -1.0 for k in on])
        _put(out, on, _flat_plane(len(on), sign))
        return out
    patch = _patch_for(mesh, geo, {}, partition, n_t, curvature_tol)
    nodes = np.asarray(mesh.nodes, float)
    cache: dict = {}
    on_arr = np.asarray(on, int)
    tk = np.array([_node_t_on(geo, cache, partition, nodes[k]) for k in on_arr])
    ok = np.isfinite(tk) if patch is not None else np.zeros(on_arr.size, bool)
    out["kind"][on_arr[~ok]] = "UNSET"
    if ok.any():
        idx = on_arr[ok]
        sp = patch.surface_many(tk[ok], nodes[idx, 2])
        if orient == "mesh":
            ref = np.array([acc[int(k)] for k in idx])
            flip = np.einsum("ij,ij->i", sp["normal"], ref) < 0.0
        else:
            flip = np.zeros(idx.size, bool)
        _put(out, idx, _curvature_frame(sp, flip))
    return out


def element_normals(mesh) -> np.ndarray:
    """Unit normal of every element by Newell's method, in the element's node order, ``(n_elements, 3)``."""
    nodes = np.asarray(mesh.nodes, float)
    out = np.zeros((len(mesh.elements), 3))
    for i, conn in enumerate(mesh.elements):
        p = nodes[list(conn)]
        q = np.roll(p, -1, axis=0)
        n = np.array([
            np.sum((p[:, 1] - q[:, 1]) * (p[:, 2] + q[:, 2])),
            np.sum((p[:, 2] - q[:, 2]) * (p[:, 0] + q[:, 0])),
            np.sum((p[:, 0] - q[:, 0]) * (p[:, 1] + q[:, 1])),
        ])
        out[i] = n / max(float(np.linalg.norm(n)), 1e-300)
    return out


def node_frame(mesh, geo, *, partition: str, n_t: int = 33, orient: str = "mesh") -> dict[str, np.ndarray]:
    """Orthonormal surface frame at each node of one partition, from its analytic patch.

    Each node of ``partition``'s elements is placed on the partition's
    :class:`~implicit_geometry_kernel.blade.patch.PartitionPatch` at its own
    (t, z), as :func:`node_curvature` does, so a node on a partition boundary
    gets that side's frame. ``e1`` is the unit tangent across the partition
    (increasing ``t``), ``normal`` the unit surface normal ``x_t x x_z``
    normalised, and ``e2 = normal x e1`` completes a right-handed frame
    (roughly along the span). Rib and tip-closure nodes lie in a plane of
    constant z: ``normal`` is ``+z``, ``e1`` is ``+x`` and ``e2`` is ``+y``,
    exactly. Nodes off the partition, or where no patch could be built, are NaN.

    The patch normal follows the partition's own ``t`` direction, which need
    not match the element normals of the mesh (those follow the orientation
    rule of :class:`~implicit_geometry_kernel.mesh.ShellMesh`); flip
    ``normal`` and ``e2`` together where a consumer needs the element sense,
    or pass ``orient="mesh"``, which does that at every node whose patch
    normal points against the mean normal of the partition's elements there.
    On the skin and webs of the test blades the patch normal points against
    the element normals everywhere.

    .. versionchanged:: 0.9.8
        The default ``orient`` is ``"mesh"`` (it was ``"patch"``, with a
        ``DeprecationWarning`` in 0.9.7).

    Returns
    -------
    dict
        ``e1``, ``e2`` and ``normal``, each ``(n_nodes, 3)``.
    """
    if orient not in ("patch", "mesh"):
        raise ValueError("orient must be 'patch' or 'mesh'")
    n = len(mesh.nodes)
    e1 = np.full((n, 3), np.nan)
    e2 = np.full((n, 3), np.nan)
    normal = np.full((n, 3), np.nan)
    members = [i for i, p in enumerate(mesh.partition) if p == partition]
    if not members:
        raise ValueError(f"no elements on partition {partition!r}")
    on = sorted({k for i in members for k in mesh.elements[i]})
    if all(mesh.surface[i] in ("rib", "tip_closure") for i in members):
        e1[on] = (1.0, 0.0, 0.0)
        e2[on] = (0.0, 1.0, 0.0)
        normal[on] = (0.0, 0.0, 1.0)
        return {"e1": e1, "e2": e2, "normal": normal}
    patch = _patch_for(mesh, geo, {}, partition, n_t, 1e-6)
    if patch is None:
        return {"e1": e1, "e2": e2, "normal": normal}
    nodes = np.asarray(mesh.nodes, float)
    cache: dict = {}
    on_arr = np.asarray(on, int)
    tk = np.array([_node_t_on(geo, cache, partition, nodes[k]) for k in on_arr])
    ok = np.isfinite(tk)
    if ok.any():
        idx = on_arr[ok]
        d = patch.derivatives_many(tk[ok], nodes[idx, 2])
        nk = np.cross(d["x_t"], d["x_z"])
        nk = nk / np.linalg.norm(nk, axis=1, keepdims=True)
        a = d["x_t"] / np.linalg.norm(d["x_t"], axis=1, keepdims=True)
        if orient == "mesh":
            elnorm = element_normals(mesh)
            acc: dict[int, np.ndarray] = {}
            for i in members:
                for k in mesh.elements[i]:
                    acc[k] = acc.get(k, 0.0) + elnorm[i]
            ref = np.array([acc[int(k)] for k in idx])
            nk = nk * np.where(np.einsum("ij,ij->i", nk, ref) < 0.0, -1.0, 1.0)[:, None]
        normal[idx] = nk
        e1[idx] = a
        e2[idx] = np.cross(nk, a)
    return {"e1": e1, "e2": e2, "normal": normal}


def element_curvature(mesh, geo, *, n_t: int = 33, curvature_tol: float = 1e-6,
                      orient: str = "patch") -> dict[str, np.ndarray]:
    """Principal curvatures, directions and kind at each element centroid (decisions 0017, 0029).

    Skin and web elements are evaluated on a :class:`~implicit_geometry_kernel.blade.patch.PartitionPatch`
    of their partition, built over the mesh stations where the partition exists
    and interpolated along the span like the blade (``span_interp``). Rib and
    tip-closure elements lie in a plane of constant z, so they are ``FLAT`` with
    exactly zero curvature by construction.

    The curvature contract (decision 0029): a curvature is positive where the
    surface bends towards ``normal``. With ``orient="patch"`` (the default)
    ``normal`` is the patch normal ``x_t x x_z`` (``+z`` on ribs and the tip
    closure); with ``orient="mesh"`` it is turned to agree with each element's
    own normal (``element_normals``, the node order of the mesh), the sense
    a shell element's local frame uses. A shallow-shell element reads its
    curvature tensor from ``b`` (or from ``k1``, ``k2`` and ``d1``) with
    ``orient="mesh"``.

    Parameters
    ----------
    mesh:
        A :class:`~implicit_geometry_kernel.mesh.ShellMesh`, linear or curved.
    geo:
        The blade the mesh was made from.
    n_t:
        Samples across each partition for its patch.
    curvature_tol:
        Curvatures below this magnitude (1/m) are exactly zero and set the kind.
    orient:
        ``"patch"`` or ``"mesh"``: the normal the signs are measured against.

    Returns
    -------
    dict
        ``k1``, ``k2`` (1/m, ``k1 <= k2``, signed against ``normal``),
        ``theta`` (radians in ``(-pi/2, pi/2]``, from the partition's t
        direction to ``d1`` about ``normal``; 0 where ``FLAT`` or ``UMBILIC``)
        and ``kind`` (``FLAT``, ``SINGLY``, ``DOUBLY``, ``UMBILIC``; ``UNSET``
        only where a patch could not be built), each ``(n_elements,)``;
        ``d1`` (unit first principal direction in the blade frame, along
        increasing ``t``; the unit ``x_t`` where ``FLAT`` or ``UMBILIC``),
        ``d2 = normal x d1`` and ``normal`` (unit), each ``(n_elements, 3)``;
        and ``b``, the curvature tensor ``k1 d1 d1^T + k2 d2 d2^T`` in the
        blade frame, ``(n_elements, 3, 3)``. ``UNSET`` elements are NaN.

    .. versionchanged:: 0.9.9
        Added ``orient`` and the keys ``d1``, ``d2``, ``normal`` and ``b``;
        ``theta`` lies in ``(-pi/2, pi/2]`` (the same line as before, which
        could be reported a half turn apart).
    """
    _check_orient(orient)
    n = len(mesh.elements)
    out = _empty_curvature(n)
    elnorm = element_normals(mesh) if orient == "mesh" else None
    flat = [i for i in range(n) if mesh.surface[i] in _PLANE_SURFACES]
    if flat:
        sign = 1.0 if elnorm is None else np.where(elnorm[flat, 2] < 0.0, -1.0, 1.0)
        _put(out, flat, _flat_plane(len(flat), sign))
    t, z = element_tz(mesh, geo)
    patches: dict = {}
    by_part: dict = {}
    for i, part in enumerate(mesh.partition):
        if mesh.surface[i] not in _PLANE_SURFACES:
            by_part.setdefault(part, []).append(i)
    for part, members in by_part.items():
        idx = np.asarray(members, int)
        patch = _patch_for(mesh, geo, patches, part, n_t, curvature_tol)
        ok = np.isfinite(t[idx]) if patch is not None else np.zeros(idx.size, bool)
        out["kind"][idx[~ok]] = "UNSET"
        if ok.any():
            good = idx[ok]
            sp = patch.surface_many(t[good], z[good])
            if elnorm is None:
                flip = np.zeros(good.size, bool)
            else:
                flip = np.einsum("ij,ij->i", sp["normal"], elnorm[good]) < 0.0
            _put(out, good, _curvature_frame(sp, flip))
    return out


#: Gauss-Legendre points and weights on [-1, 1], by order.
_GAUSS_1D = {
    1: (np.array([0.0]), np.array([2.0])),
    2: (np.array([-1.0, 1.0]) / np.sqrt(3.0), np.array([1.0, 1.0])),
    3: (np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)]), np.array([5.0, 8.0, 5.0]) / 9.0),
}
#: Triangle rule (area coordinates of the second and third corner) and weights summing to 1/2.
_TRI_RULE = (np.array([[1.0 / 6.0, 1.0 / 6.0], [2.0 / 3.0, 1.0 / 6.0], [1.0 / 6.0, 2.0 / 3.0]]), np.full(3, 1.0 / 6.0))


@dataclass(frozen=True)
class TensorSamples:
    """:class:`~implicit_geometry_kernel.blade.patch.SurfaceTensors` sampled on a shell mesh.

    One row per sample point. ``node`` is the node id (``-1`` off nodes);
    ``element`` the element id (``-1`` at nodes); ``xi``, ``eta`` and
    ``weight`` the element's own coordinates and quadrature weight at a Gauss
    point (a quad on [-1, 1]^2, a triangle on the unit triangle; NaN elsewhere).
    ``tensors`` holds the values at each point's (t, z) on the partition patch.
    ``area`` is the surface area a Gauss point stands for, m^2: ``weight``
    times the element's (t, z) Jacobian times the patch area element, so
    ``area.sum()`` integrates the partition's true surface area (NaN at nodes
    and centroids).
    """

    partition: str
    node: np.ndarray
    element: np.ndarray
    xi: np.ndarray
    eta: np.ndarray
    weight: np.ndarray
    tensors: Any
    area: np.ndarray


def _corner_tz(mesh, geo, partition: str, members: Sequence[int]) -> dict[int, tuple[float, float]]:
    """(t, z) of every corner node of ``members`` on the partition's run at the node's station."""
    nodes = np.asarray(mesh.nodes, float)
    cache: dict = {}
    out: dict[int, tuple[float, float]] = {}
    for i in members:
        for k in mesh.elements[i]:
            if k not in out:
                out[k] = (_node_t_on(geo, cache, partition, nodes[k]), float(nodes[k, 2]))
    return out


def _corner_t_past_ends(mesh, geo, partition: str, conn, t: np.ndarray) -> np.ndarray:
    """Corner ``t`` on a loop partition from the nodes' arc positions: below 0 or above 1 past its ends."""
    arc = np.asarray(getattr(mesh, "node_arc", ()), float)
    host = tuple(getattr(mesh, "node_host", ()))
    nodes = np.asarray(mesh.nodes, float)
    if len(arc) != len(nodes) or any(host[k] != "loop" for k in conn):
        return t
    out = np.array(t, float)
    for q, k in enumerate(conn):
        every = shell_graph_at(geo, float(nodes[k, 2])).arc_intervals()
        if partition not in every:
            return t
        a0, a1 = every[partition]
        ring = max(b for _a, b in every.values())
        a = float(arc[k])
        a += ring * round((0.5 * (a0 + a1) - a) / ring)  # the turn of the loop nearest the partition
        out[q] = (a - a0) / (a1 - a0)
    return out


def surface_tensors(mesh, geo, *, partition: str, at: str = "nodes", order: int = 2,
                    n_t: int = 33) -> TensorSamples:
    """Fundamental forms, shape operator, H, K and area element on one partition (decision 0017).

    Values come from the partition's analytic
    :class:`~implicit_geometry_kernel.blade.patch.PartitionPatch`, never from
    the mesh nodes.

    Parameters
    ----------
    mesh:
        A :class:`~implicit_geometry_kernel.mesh.shell.ShellMesh` (linear; the
        curved mesh of :func:`~implicit_geometry_kernel.mesh.quadratic_shell_mesh`
        has the same corners and its mid-side nodes sit at the corners' mean
        (t, z), so its Gauss points are these).
    geo:
        The blade the mesh was made from.
    partition:
        A skin, web, stringer or trailing-edge bond partition name.
    at:
        ``"nodes"`` (each node of the partition's elements at its own (t, z),
        so a node on a partition boundary takes this side's values),
        ``"centroids"`` (each element at the mean (t, z) of its corners) or
        ``"gauss"`` (Gauss points of each element: an ``order`` x ``order``
        Gauss-Legendre rule on quads, the 3-point rule on triangles, placed by
        the element's bilinear or linear map in (t, z)).
    order:
        Gauss points per direction on quads (1, 2 or 3).

    Returns
    -------
    TensorSamples

    Raises
    ------
    ValueError
        If the partition has no elements, is a rib or tip closure (flat, no
        (t, z) patch), has no patch, or ``at`` or ``order`` is unknown.
    """
    if at not in ("nodes", "centroids", "gauss"):
        raise ValueError("at must be 'nodes', 'centroids' or 'gauss'")
    if order not in _GAUSS_1D:
        raise ValueError("order must be 1, 2 or 3")
    members = [i for i, p in enumerate(mesh.partition) if p == partition]
    if not members:
        raise ValueError(f"no elements on partition {partition!r}")
    if any(mesh.surface[i] in ("rib", "tip_closure") for i in members):
        raise ValueError(f"partition {partition!r} is a rib or tip face: flat, with no (t, z) patch")
    patch = _patch_for(mesh, geo, {}, partition, n_t, 1e-6)
    if patch is None:
        raise ValueError(f"no patch could be built for partition {partition!r}")
    tz = _corner_tz(mesh, geo, partition, members)
    shared = tuple(getattr(mesh, "partition_shares", ()) or ())
    node: list[int] = []
    elem: list[int] = []
    xi: list[float] = []
    eta: list[float] = []
    wt: list[float] = []
    jacs: list[float] = []
    ts: list[float] = []
    zs: list[float] = []
    if at == "nodes":
        for k in sorted(tz):
            if np.isfinite(tz[k][0]):
                node.append(k)
                ts.append(tz[k][0])
                zs.append(tz[k][1])
    else:
        g, w = _GAUSS_1D[order]
        for i in members:
            conn = mesh.elements[i]
            c = np.array([tz[k] for k in conn])
            if not np.all(np.isfinite(c)):
                continue
            if at == "centroids" and shared and len(shared[i]) > 1:
                # corners past the partition's end are read there, so the centroid is the element's own (R9.42);
                # at Gauss points the corners stay on the partition, whose area the element then integrates
                c[:, 0] = _corner_t_past_ends(mesh, geo, partition, conn, c[:, 0])
            if at == "centroids":
                pts = [(np.nan, np.nan, np.nan, c.mean(axis=0), np.nan)]
            elif len(conn) == 4:
                pts = []
                for a, wa in zip(g, w):
                    for b, wb in zip(g, w):
                        n = 0.25 * np.array([(1 - a) * (1 - b), (1 + a) * (1 - b), (1 + a) * (1 + b), (1 - a) * (1 + b)])
                        dn = 0.25 * np.array([[-(1 - b), (1 - b), (1 + b), -(1 + b)],
                                              [-(1 - a), -(1 + a), (1 + a), (1 - a)]])
                        pts.append((a, b, wa * wb, n @ c, abs(np.linalg.det(dn @ c))))
            elif len(conn) == 3:
                jt = abs(np.linalg.det(np.array([c[1] - c[0], c[2] - c[0]])))
                pts = [(a, b, ww, (1 - a - b) * c[0] + a * c[1] + b * c[2], jt) for (a, b), ww in zip(*_TRI_RULE)]
            else:
                continue
            for a, b, ww, p, jac in pts:
                node.append(-1)
                elem.append(i)
                xi.append(a)
                eta.append(b)
                wt.append(ww)
                jacs.append(jac)
                ts.append(float(min(max(p[0], 0.0), 1.0)))
                zs.append(float(p[1]))
    m = len(ts)
    if at != "nodes":
        node = [-1] * m
    else:
        elem = [-1] * m
        xi = eta = wt = jacs = [np.nan] * m
    tensors = patch.tensors(np.asarray(ts), np.asarray(zs))
    area = np.asarray(wt, float) * np.asarray(jacs, float) * tensors.area_element
    return TensorSamples(partition, np.asarray(node, int), np.asarray(elem, int), np.asarray(xi, float),
                         np.asarray(eta, float), np.asarray(wt, float), tensors, area)


def geometric_error(mesh, geo=None, *, curvature: dict | None = None, field: Any = None, n_t: int = 33) -> np.ndarray:
    """Each element's distance from the mid-surface it replaces: estimated (R9.23) or measured (R9.24).

    With ``field`` (a :class:`~implicit_geometry_kernel.blade.BladeField` of the same
    blade) the distance is *measured*: each element's centroid is located on the field
    (``BladeField.locate``, R11.18) and its ``|n|`` returned, exact to the solve
    tolerance against the field (about 0.04 s per element). Without it, the
    distance is *estimated* from the curvature:

    A flat element whose edges span ``l1`` and ``l2`` across a surface of curvature
    tensor ``b`` departs from it by about the sum of its two sagittas,
    ``(|d1^T b d1| + |d2^T b d2|) / 8`` with ``d1``, ``d2`` the element's mean edge
    vectors (the two pairs of opposite edges of a quadrilateral; for a triangle, the
    largest edge sagitta). The estimate is exact to leading order in ``l |k|`` on a
    cylinder and a sphere, and zero on ribs and the tip closure, which are planar.

    Parameters
    ----------
    mesh : ShellMesh
        A linear or curved shell mesh, nodes in ``xyz`` (m). A curved element is
        measured through its corner nodes, so its value bounds its corner facets,
        not its curved geometry.
    geo : BladeGeometry, optional
        The blade the mesh was made from; needed unless ``curvature`` is given.
    curvature : dict, optional
        The output of :func:`element_curvature` (its ``b``, ``(n_elements, 3, 3)``
        in ``xyz``, 1/m), to reuse one already computed.
    field : BladeField, optional
        Measure instead of estimate. Rib and tip-closure elements, which lie in
        their own plane, are zero.
    n_t : int, optional
        Samples across each partition for :func:`element_curvature`. Default 33.

    Returns
    -------
    numpy.ndarray
        ``(n_elements,)`` distances in metres; an estimate is NaN where the
        curvature is ``UNSET``.

    Raises
    ------
    ValueError
        When neither ``geo`` nor ``curvature`` is given.
    """
    if field is not None:
        nodes = np.asarray(mesh.nodes, float)
        out = np.zeros(len(mesh.elements))
        shell = [i for i, sf in enumerate(mesh.surface) if sf in ("skin", "web")]
        if shell:
            centres = np.array([nodes[list(mesh.elements[i][:4] if len(mesh.elements[i]) in (4, 8, 9)
                                          else mesh.elements[i][:3])].mean(0) for i in shell])
            out[shell] = np.abs(field.locate(centres).n)
        return out
    if curvature is None:
        if geo is None:
            raise ValueError("geometric_error needs the blade (geo) or a curvature dict from element_curvature")
        curvature = element_curvature(mesh, geo, n_t=n_t)
    b = np.asarray(curvature["b"], float)
    nodes = np.asarray(mesh.nodes, float)
    out = np.zeros(len(mesh.elements))
    for i, el in enumerate(mesh.elements):
        corners = nodes[list(el[:4] if len(el) in (4, 8, 9) else el[:3])]
        bi = b[i]
        if len(corners) == 4:
            d1 = 0.5 * ((corners[1] - corners[0]) + (corners[2] - corners[3]))
            d2 = 0.5 * ((corners[3] - corners[0]) + (corners[2] - corners[1]))
            out[i] = (abs(float(d1 @ bi @ d1)) + abs(float(d2 @ bi @ d2))) / 8.0
        else:
            edges = corners[[1, 2, 0]] - corners
            out[i] = float(np.max(np.abs(np.einsum("ki,ij,kj->k", edges, bi, edges)))) / 8.0
    return out


def area_report(mesh, geo, *, n_t: int = 33) -> dict[str, dict[str, float]]:
    """True surface area of each skin, web and stringer partition against its mesh area.

    The true area is :meth:`~implicit_geometry_kernel.blade.patch.PartitionPatch.area`
    of the partition's patch over the mesh stations where it exists (R8.21);
    the mesh area sums the elements' own areas (``element_quality["area"]``).
    A flat-faceted mesh of a curved surface converges to the patch area at
    second order in the element size; the curved mesh of
    :func:`~implicit_geometry_kernel.mesh.quadratic_shell_mesh` faster.

    Returns
    -------
    dict
        ``{partition: {"patch": m^2, "mesh": m^2, "rel_error": (mesh - patch) / patch}}``;
        partitions with no patch are left out.
    """
    q = mesh.element_quality
    areas = np.asarray(q["area"], float) if len(q) else np.array([
        0.5 * float(np.linalg.norm(sum(np.cross(a, b) for a, b in zip(p, np.roll(p, -1, axis=0)))))
        for p in (np.asarray(mesh.nodes, float)[list(c)] for c in mesh.elements)])
    out: dict[str, dict[str, float]] = {}
    patches: dict = {}
    # an element that covers a second partition counts on each at its share (R9.42)
    shared = tuple(getattr(mesh, "partition_shares", ()) or ())
    on: dict[str, list[tuple[int, float]]] = {}
    for i, part in enumerate(mesh.partition):
        if mesh.surface[i] not in ("rib", "tip_closure"):
            for name, share in (shared[i] if shared else ((part, 1.0),)):
                on.setdefault(name, []).append((i, float(share)))
    for part in sorted(on):
        patch = _patch_for(mesh, geo, patches, part, n_t, 1e-6)
        if patch is None:
            continue
        true = patch.area()
        meshed = float(sum(areas[i] * share for i, share in on.get(part, ())))
        out[part] = {"patch": true, "mesh": meshed, "rel_error": (meshed - true) / true}
    return out


@dataclass(frozen=True)
class SubPartitionAssignment:
    """Per-element properties after applying sub-partitions (decision 0016).

    Attributes
    ----------
    band:
        Sub-partition name of each element, ``""`` where none applies.
    thickness:
        Element thickness, metres: the band's where one applies, else the input.
    eccentricity:
        ``(n_elements, 2)`` offset ``(normal, tangential)`` in metres: the band's
        where one applies, else ``(ShellMesh.eccentricity, 0)``.
    straddles:
        True where an element has nodes strictly inside and strictly outside a band, so the
        step falls inside the element rather than on a mesh line. The ruled-strip
        mesher does not place lines at band edges; the partition mesher (plan
        row L6) will.
    """

    band: np.ndarray
    thickness: np.ndarray
    eccentricity: np.ndarray
    straddles: np.ndarray


def _node_t_on(geo, cache: dict, part: str, xyz: np.ndarray) -> float:
    key = round(float(xyz[2]), 9)
    graph = cache.get(key)
    if graph is None:
        graph = shell_graph_at(geo, float(xyz[2]))
        cache[key] = graph
    for r in (*graph.loop, *graph.webs, *graph.branches):
        if r.name == part:
            return _project_t(np.asarray(r.points, float), xyz[:2])
    return float("nan")


def _node_t_in_bay(geo, cache: dict, part: str, xyz: np.ndarray, z_inside: float) -> float:
    """A node's ``t`` on a partition, read just inside the element's bay where the node's own row has no such partition.

    An element is named from its bay's lower station (decision 0018). At a row where the section's
    partitions change, the partition ends in the limit from inside the bay, and the section on the row
    itself no longer has it (BG-214).
    """
    t = _node_t_on(geo, cache, part, xyz)
    if np.isfinite(t) or z_inside == float(xyz[2]):
        return t
    inside = float(xyz[2]) + _INSIDE_BAY * (z_inside - float(xyz[2]))
    return _node_t_on(geo, cache, part, np.array([xyz[0], xyz[1], inside]))


def _level_with(bays, bay: int, name: str, z: float) -> dict | None:
    """The skin loop's runs by name on the level of a bay nearest ``z`` that has partition ``name``, or ``None``.

    A partition that one of a bay's rows does not have (a cap's pieces join, or the cap splits, inside the
    bay) is read there: a region laid anew need not begin where the partition before it did (BG-240).
    """
    if not 0 <= bay < bays.stations.size - 1:
        return None
    for level in sorted(bays.levels(bay), key=lambda q: abs(q - z)):
        runs = bays.cut(level)[2]
        if name in runs:
            return runs
    return None


def _layer_window(extent, name: str):
    """``extent``'s part of partition ``name``, in the partition's own ``t``, as ``window(z, runs)`` on a level (R9.38, R9.43)."""
    zr = extent.z_range

    def window(z: float, runs: Mapping[str, Any]) -> tuple[float, float]:
        t0, t1 = (float(v) for v in extent.t_window(float(np.clip(z, *zr)) if zr is not None else z))
        if extent.host != name:  # hosted on the region the partition is a piece of
            found = piece_map(tuple(runs.values()), name)
            if found is None or found[1] <= 0.0:
                return 0.0, 0.0
            t0, t1 = (t0 - found[0]) / found[1], (t1 - found[0]) / found[1]
        t0, t1 = min(max(t0, 0.0), 1.0), min(max(t1, 0.0), 1.0)
        return t0, max(t0, t1)

    return window


def _mesh_stations(mesh) -> tuple[float, ...]:
    """The mesh's span stations, or its distinct node ``z`` if it records none."""
    if getattr(mesh, "stations", ()):
        return tuple(float(z) for z in mesh.stations)
    z = np.asarray(mesh.nodes, float)[:, 2]
    return tuple(sorted({round(float(v), 9): float(v) for v in z}.values()))


def _clip(p: np.ndarray, d: np.ndarray) -> np.ndarray:
    """The part of polygon ``p`` where ``d``, given at its corners and linear between them, is not negative."""
    out = []
    for a, b, da, db in zip(p, np.roll(p, -1, axis=0), d, np.roll(d, -1)):
        if da >= 0.0:
            out.append(a)
        if (da >= 0.0) != (db >= 0.0):
            out.append(a + (b - a) * (da / (da - db)))
    return np.asarray(out, float).reshape(-1, 2)


def _covered_share(extent, nt: np.ndarray, nz: np.ndarray, zc: float) -> float:
    """Share of an element's ``(t, z)`` area that an extent covers (R9.38).

    The element, in the order of its nodes, is clipped by the extent's two edges,
    each linear in ``z`` across the element. An element with no area in ``(t, z)``
    takes its ``t`` interval against the window at the centroid. An element outside
    the extent's span window (judged at the centroid, since span ends are stations)
    has none.
    """
    zr = extent.z_range
    if zr is not None and not zr[0] <= zc <= zr[1]:
        return 0.0

    def window(z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        t0, t1 = extent.t_window(np.clip(z, *zr) if zr is not None else z)
        return np.broadcast_to(np.asarray(t0, float), z.shape), np.broadcast_to(np.asarray(t1, float), z.shape)

    p = np.column_stack([nt, nz]).astype(float)
    whole = abs(signed_area(p)) if len(p) >= 3 else 0.0
    a, b = float(np.min(nt)), float(np.max(nt))
    flat = DEFAULT_TOLERANCES.solve
    if whole <= flat * max(b - a, flat):
        t0, t1 = (float(v[0]) for v in window(np.array([zc])))
        if b - a <= flat:
            return 1.0 if t0 <= a <= t1 else 0.0
        return max(0.0, min(b, t1) - max(a, t0)) / (b - a)
    inside = _clip(p, p[:, 0] - window(p[:, 1])[0])
    if len(inside) >= 3:
        inside = _clip(inside, window(inside[:, 1])[1] - inside[:, 0])
    return abs(signed_area(inside)) / whole if len(inside) >= 3 else 0.0


#: A share this close to none or all of an element's width is none or all of it,
#: where a layer's edge stands on a mesh line near it: an edge drawn on a line and
#: a hair off it makes no partial ply (R9.36).
_WHOLE_SHARE = 1e-2


def _edge_offsets(mesh) -> dict:
    """``{(band, edge, z): metres}``: how far each layer edge's mesh line stands from the edge (R9.36).

    Holds the edges that moved or that change line along the span (R9.37), only.
    """
    out: dict = {}
    for line in getattr(mesh, "skeleton", ()):
        key = line.key[2] if line.kind == "web_line" else line.key
        if key[0] == "band":
            out.update({(key[1], key[2], round(float(z), 9)): abs(d)
                        for z, d, held in zip(mesh.stations, line.offset, line.held) if d or (len(key) > 3 and not held)})
    return out


def _edge_slack(offsets: dict, cache: dict, part: str, name: str, z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The offsets of band ``name``'s two edges at stations ``z``, in the host's own ``t``."""
    slack = np.zeros((2, len(z)))
    for m, zm in enumerate(np.round(z, 9)):
        for k in (0, 1):
            d = offsets.get((name, k, float(zm)))
            if d is not None:
                run = next(r for r in cache[float(zm)].loop + cache[float(zm)].webs if r.name == part)
                slack[k, m] = d / float(np.sum(np.linalg.norm(np.diff(np.asarray(run.points, float)[:, :2], axis=0), axis=1)))
    return slack[0], slack[1]


def _strictly_both_sides(band, t: np.ndarray, z: np.ndarray, slack: tuple[Any, Any] = (0.0, 0.0), tol: float = 1e-6,
                         along: float = 0.0) -> bool:
    """True when some nodes are inside the band and others outside, beyond ``tol`` of its edges.

    ``slack`` is how far each edge's mesh line stands from the edge, in ``t``: an
    edge on such a line is on an element edge, not inside the element. ``along``
    is the same along the span, in metres: a window end that shares a mesh row
    is on that row (R9.45).
    """
    za, zb = band.z_range if band.z_range is not None else (-np.inf, np.inf)
    t0, t1 = band.t_window(np.clip(z, za, zb) if band.z_range is not None else z)
    ztol = max(tol * max(1.0, float(np.max(np.abs(z)))), along * (1.0 + DEFAULT_TOLERANCES.coincident))
    s0, s1 = slack
    inside = (t > t0 + s0 + tol) & (t < t1 - s1 - tol) & (z > za + ztol) & (z < zb - ztol)
    outside = (t < t0 - s0 - tol) | (t > t1 + s1 + tol) | (z < za - ztol) | (z > zb + ztol)
    return bool(inside.any() and outside.any())


def assign_sub_partitions(mesh, geo, subs: Sequence[Any], thickness: np.ndarray | None = None) -> SubPartitionAssignment:
    """Apply :class:`~implicit_geometry_kernel.structure.SubPartition` bands to a shell mesh.

    An element belongs to a band when its centroid's (t, z) on the host
    partition lies in the band. ``thickness`` defaults to
    :attr:`ShellMesh.thickness` (for example the output of
    :func:`sample_thickness`). Node positions never change.

    Parameters
    ----------
    mesh : ShellMesh
        The blade's shell mesh.
    geo : BladeGeometry
        The blade the mesh was built from.
    subs : collections.abc.Sequence of SubPartition
        Bands to apply.
    thickness : ndarray, optional
        Per-element thickness before the bands (default ``mesh.thickness``).

    Returns
    -------
    SubPartitionAssignment
        Per-element properties with the bands applied.

    Raises
    ------
    ValueError
        If the bands are inconsistent (see
        :func:`~implicit_geometry_kernel.structure.check_sub_partitions`) or a
        band thickness is negative.
    """
    subs = list(resolve_insets(subs, geo, _mesh_stations(mesh)))
    problems = []
    seen: set = set()
    for i, a in enumerate(subs):
        if a.name in seen:
            problems.append(f"duplicate sub-partition name {a.name!r}")
        seen.add(a.name)
        problems += [f"sub-partitions {a.name!r} and {b.name!r} overlap on {a.host!r}" for b in subs[i + 1:] if a.overlaps(b)]
    if problems:
        raise ValueError("; ".join(problems))
    n = len(mesh.elements)
    th = np.array(mesh.thickness if thickness is None else thickness, float, copy=True)
    ecc = np.zeros((n, 2))
    ecc[:, 0] = np.asarray(mesh.eccentricity, float)
    band = np.array([""] * n, dtype=object)
    straddles = np.zeros(n, bool)
    if not subs:
        return SubPartitionAssignment(band, th, ecc, straddles)
    by_host: dict = {}
    for s in subs:
        by_host.setdefault(s.host, []).append(s)
    t, z = element_tz(mesh, geo)
    nodes = np.asarray(mesh.nodes, float)
    cache: dict = {}
    offsets = _edge_offsets(mesh)
    for i, part in enumerate(mesh.partition):
        bands = by_host.get(part)
        if not bands or not np.isfinite(t[i]):
            continue
        for s in bands:
            if bool(s.contains(t[i], z[i])):
                band[i] = s.name
                th[i] = float(s.thickness_at(t[i], z[i]))
                ecc[i] = s.eccentricity
                break
        conn = list(mesh.elements[i])
        nt = np.array([_node_t_on(geo, cache, part, nodes[j]) for j in conn])
        nz = nodes[conn, 2]
        ok = np.isfinite(nt)
        if ok.sum() >= 2:
            for s in bands:
                if _strictly_both_sides(s, nt[ok], nz[ok], _edge_slack(offsets, cache, part, s.name, nz[ok])):
                    straddles[i] = True
                    break
    if np.any(th < 0.0):
        raise ValueError("a sub-partition returned a negative thickness")
    return SubPartitionAssignment(band, th, ecc, straddles)


@dataclass(frozen=True)
class LayerAssignment:
    """Per-element laminate keys after placing layer extents (decisions 0028 and 0031).

    Attributes
    ----------
    layers, layer_thicknesses:
        Per element, the keys and thicknesses (m) of the extents that cover it,
        innermost first; empty where none does. A layer an element carries in
        part (``layer_shares``) has its thickness times its share.
    covered:
        True where at least one extent covers the element.
    straddles:
        True where the edge of an extent with ``mesh_lines="all"`` falls inside
        the element rather than on a mesh line (a mesh built without the
        extents' lines).
    layer_shares:
        Per element, aligned with ``layers``: the share of the element's width
        each layer covers, 1 for a whole layer and below 1 where the edge of a
        ``mesh_lines="span"`` extent crosses the element, or an edge that stands
        on a mesh line close to it does.
    layer_angles:
        Per element, aligned with ``layers``: the fibre angle (rad) each layer's
        rule gives, about the element normal from ``e1`` of its laminate frame E,
        NaN for a layer whose extent has no rule (decision 0051). Empty when no
        extent has a rule.
    """

    layers: tuple[tuple[str, ...], ...]
    layer_thicknesses: tuple[tuple[float, ...], ...]
    covered: np.ndarray
    straddles: np.ndarray
    layer_shares: tuple[tuple[float, ...], ...] = ()
    layer_angles: tuple[tuple[float, ...], ...] = ()


def _host_lengths(geo, z: float) -> tuple[dict[str, float], dict[str, float]]:
    """The arc length in metres of each run of the section at ``z``, and of each region, its pieces' sum (R9.43)."""
    graph = geo.section_at(z).shell_graph()
    runs: dict[str, float] = {}
    regions: dict[str, float] = {}
    for r in (*graph.loop, *graph.webs, *graph.branches):
        points = np.asarray(r.points, float)[:, :2]
        runs[r.name] = float(np.linalg.norm(np.diff(points, axis=0), axis=1).sum())
        regions[region_of(r.name)] = regions.get(region_of(r.name), 0.0) + runs[r.name]
    return runs, regions


def _resolved_extents(mesh, geo, extents: Sequence[Any]) -> list[Any]:
    """``extents`` with their metric ends resolved at the mesh's stations, checked against each other."""
    extents = list(resolve_insets(extents, geo, _mesh_stations(mesh)))
    problems = extent_problems(extents)
    if problems:
        raise ValueError("; ".join(problems))
    return extents


#: Share at or below which an extent is taken not to reach an element.
_NO_SHARE = DEFAULT_TOLERANCES.parameter


@dataclass(frozen=True)
class _Reach:
    """One extent on one partition an element covers, reached by it or not.

    ``rank`` is the extent's place in the stack; ``part`` the partition; ``weight`` the
    element's share on it (R9.42), times the share of its span in the extent's window where
    an end of the window that shares a mesh row lies inside the element (R9.45); ``t``, ``z``
    the element's place, inside the window where such an end cuts the element, and ``nt``,
    ``nz`` its nodes' there, in the extent's own host's ``t``; ``share`` the share of the whole element, as
    :class:`LayerAssignment` reports it; ``on_region`` whether ``part`` is a piece of the
    region the extent is hosted on (R9.43).
    """

    extent: Any
    rank: int
    part: str
    weight: float
    t: float
    z: float
    nt: np.ndarray
    nz: np.ndarray
    share: float
    on_region: bool


def _stack_keys(reaches: Sequence[_Reach]) -> tuple[str, ...]:
    """The keys of the layers that reach an element, innermost first; a key stands where it is first found."""
    rank: dict[str, int] = {}
    for r in reaches:
        if r.share > _NO_SHARE:
            rank.setdefault(r.extent.layer, r.rank)
    return tuple(sorted(rank, key=lambda key: rank[key]))


def _element_shares(mesh, geo, extents: Sequence[Any], t: np.ndarray, z: np.ndarray):
    """Each element on a host of ``extents``, with the share of it that every extent there covers.

    Yields ``(element, reaches, straddles)``: a :class:`_Reach` for each extent on each
    partition the element covers, and the element's :attr:`LayerAssignment.straddles`. ``t``
    and ``z`` are :func:`element_tz`'s; a centroid off the mid-surface takes its nodes' mean
    ``t`` in place.
    """
    from implicit_geometry_kernel.mesh.shell.partition_shares import _Bays

    order = sorted(range(len(extents)), key=lambda k: (extents[k].position, k))
    by_host: dict = {}
    for k in order:
        by_host.setdefault(extents[k].host, []).append(extents[k])
    nodes = np.asarray(mesh.nodes, float)
    cache: dict = {}
    offsets = _edge_offsets(mesh)
    moved = {name for name, _edge, _z in offsets}
    rank = {id(e): k for k, e in enumerate(extents[k] for k in order)}
    reach = _row_reach(mesh)
    shared = tuple(getattr(mesh, "partition_shares", ()) or ())
    bays = _Bays(mesh, geo)
    in_bay = tuple(getattr(mesh, "bay", ()))
    on_loop = tuple(getattr(mesh, "node_host", ()))
    arcs = np.asarray(getattr(mesh, "node_arc", ()), float)
    for i, part in enumerate(mesh.partition):
        # An element beside a strip too narrow for elements of its own covers the strip,
        # and takes the layers of the strip's partition at the strip's share of it (R9.42).
        parts = shared[i] if shared and len(shared[i]) > 1 else ((part, 1.0),)
        if not any(name in by_host or region_of(name) in by_host for name, _s in parts):
            continue
        conn = list(mesh.elements[i])
        nz = nodes[conn, 2]
        bay = int(in_bay[i]) if len(in_bay) == len(mesh.elements) else -1
        # the element cut at the levels of its bay, where the bay's layout changes and it is on the skin loop
        slabs = bays.slabs(bay, nodes[conn], arcs[conn]) if (
            0 <= bay < bays.stations.size - 1 and mesh.surface[i] == "skin" and all(k < len(on_loop) and on_loop[k] == "loop" for k in conn)
            and bays.changes(bay)) else []
        reaches: list[_Reach] = []
        straddles = False
        for name, weight in parts:
            on_host = by_host.get(name, [])
            # A layer hosted on the region covers its pieces, t running over them in turn (R9.43);
            # a layer given on the piece itself stands for that layer there.
            on_region: list = []
            to_region = (0.0, 1.0)
            if region_of(name) != name and region_of(name) in by_host:
                own = {e.layer for e in on_host}
                graph_key = round(float(z[i]), 9)
                if graph_key not in cache:
                    cache[graph_key] = shell_graph_at(geo, float(z[i]))
                graph = cache[graph_key]
                found_map = piece_map((*graph.loop, *graph.webs, *graph.branches), name)
                if found_map is None:  # in pieces in another part of the element's bay (BG-240)
                    found_map = piece_map(tuple((_level_with(bays, bay, name, float(z[i])) or {}).values()), name)
                if found_map is not None:
                    to_region = found_map
                    on_region = [e for e in by_host[region_of(name)] if e.layer not in own]
            if not on_host and not on_region:
                continue
            nt = np.array([_node_t_in_bay(geo, cache, name, nodes[j], float(nz.mean())) for j in conn])
            ok = np.isfinite(nt)
            own_nt, own_nz = nt[ok], nz[ok]
            for off in np.flatnonzero(~ok) if name != part or region_of(name) == name else ():
                runs = _level_with(bays, bay, name, float(nz[off]))  # a row that does not have the partition
                if runs is not None:
                    nt[off] = _project_t(np.asarray(runs[name].points, float), nodes[conn[off], :2])
            ok = np.isfinite(nt)
            if name == part:
                if not np.isfinite(t[i]):
                    if not ok.any():
                        continue
                    # An element that lies in one station's plane (where partitions merge on a
                    # row) has its centroid off the mid-surface; its nodes are on it (BG-136).
                    t[i] = float(np.mean(nt[ok]))
                piece_t = float(t[i])
            elif ok.any():
                piece_t = float(np.mean(nt[ok]))
            else:
                continue
            piece_nt, nz_ok = nt[ok], nz[ok]
            for e, region in (*((e, False) for e in on_host), *((e, True) for e in on_region)):
                a, b = to_region if region else (0.0, 1.0)
                t_on, e_nt = (a + b * piece_t, a + b * piece_nt) if region else (piece_t, piece_nt)
                span = getattr(e, "mesh_lines", "all") == "span"
                # A window end that shares a mesh row lies inside this element: the layer is
                # taken at the share of the element's span its window covers (R9.45).
                along = _span_share(e, nz, reach)
                ze, on_span = float(z[i]), 1.0
                if along is not None:
                    ze = float(min(max(ze, e.z_range[0]), e.z_range[1]))
                    on_span = 0.0 if along <= _WHOLE_SHARE else 1.0 if along >= 1.0 - _WHOLE_SHARE else along
                elif e.z_range is not None and ze >= float(e.z_range[1]) - DEFAULT_TOLERANCES.coincident:
                    continue  # a window holds its start and not its end: the element goes on past it (BG-336)
                # A region's layer has no mesh line on a piece, so it is taken at its covered share; and in
                # a bay whose layout changes a partition's edges and t jump inside the bay, so there every
                # layer is measured level by level, as the partitions are (BG-240).
                on_name = bays.area_on(slabs, name) if slabs else 0.0
                measured = region or span or on_name > 0.0 or (e.name in moved and len(e_nt) >= 2)
                if on_name > 0.0:
                    inside = e.z_range is None or e.z_range[0] <= ze <= e.z_range[1]
                    share = min(bays.area_on(slabs, name, _layer_window(e, name)) / on_name, 1.0) if inside else 0.0
                elif measured:
                    share = _covered_share(e, e_nt, nz_ok, ze) if len(e_nt) >= 2 else float(e.contains(t_on, ze))
                else:
                    share = 1.0 if bool(e.contains(t_on, ze)) else 0.0
                if measured and (region or not span):
                    share = 0.0 if share <= _WHOLE_SHARE else 1.0 if share >= 1.0 - _WHOLE_SHARE else share
                on_part = on_span * float(weight)
                reaches.append(_Reach(e, rank[id(e)], name, on_part, t_on, ze, e_nt, nz_ok, share * on_span * weight, region))
            if name == part and len(own_nt) >= 2:
                straddles = any(_strictly_both_sides(e, own_nt, own_nz, _edge_slack(offsets, cache, part, e.name, own_nz),
                                                     along=reach if _span_share(e, nz, reach) is not None else 0.0)
                                for e in on_host if getattr(e, "mesh_lines", "all") == "all")
        yield i, reaches, straddles


def assign_layer_extents(mesh, geo, extents: Sequence[Any]) -> LayerAssignment:
    """Stack :class:`~implicit_geometry_kernel.structure.LayerExtent` layers on each element.

    An extent with ``mesh_lines="all"`` covers an element when the centroid's
    ``(t, z)`` on the element's partition lies in it. An extent with
    ``mesh_lines="span"`` covers the share of the element's ``(t, z)`` area
    that lies in its window (span ends are stations, so in ``z`` an element
    is in or out), and the
    element carries the layer's thickness times that share: the element's
    areal mass and membrane stiffness then match a mesh with a line at the
    edge, without the line (decision 0031). An extent with ``mesh_lines="all"``
    whose edge stands on another mesh line close to it
    (``SkeletonLine.offset``) is shared out the same way, so its area is
    kept to 1 % of an element's width at each edge. A span window's end that shares
    a mesh row near it lies inside the elements of one bay, which take the layer at
    the share of their span the window covers (R9.45). The covering extents are ordered
    by ``position`` (innermost first, ties in the order given). Rib and
    tip-closure elements, which have no ``(t, z)``, are never covered. Where an
    extent carries a fibre rule, each covered element's angle for that layer is
    evaluated (``layer_angles``, decision 0051). Metric
    :class:`~implicit_geometry_kernel.structure.Inset` ends are resolved at the
    mesh's stations. Node positions never change.

    Parameters
    ----------
    mesh : ShellMesh
        The blade's shell mesh.
    geo : BladeGeometry
        The blade the mesh was built from.
    extents : collections.abc.Sequence of LayerExtent
        Layer extents to place (decision 0028).

    Returns
    -------
    LayerAssignment
        Per-element layer keys, thicknesses and straddle flags.

    Raises
    ------
    ValueError
        If :func:`~implicit_geometry_kernel.structure.check_layer_extents`
        finds a problem, a layer thickness is negative, or a fibre rule has no
        answer on an element its extent covers.
    """
    extents = _resolved_extents(mesh, geo, extents)
    n = len(mesh.elements)
    layers: list[tuple[str, ...]] = [()] * n
    thick: list[tuple[float, ...]] = [()] * n
    shares: list[tuple[float, ...]] = [()] * n
    sources: list[tuple[Any, ...]] = [()] * n
    covered = np.zeros(n, bool)
    straddles = np.zeros(n, bool)
    if not extents:
        return LayerAssignment(tuple(layers), tuple(thick), covered, straddles, tuple(shares))
    t, z = element_tz(mesh, geo)
    for i, reaches, straddles[i] in _element_shares(mesh, geo, extents, t, z):
        found: dict = {}
        for r in reaches:
            e, share = r.extent, r.share
            if share <= _NO_SHARE:
                continue
            if r.on_region:
                check_rule_on_piece(e, r.part)
            th = float(e.thickness_at(r.t, r.z)) if bool(e.contains(r.t, r.z)) else _thickness_inside(e, r.t, r.z)
            if th < 0.0:
                raise ValueError(f"layer extent {e.name!r} has a negative thickness")
            if th <= DEFAULT_TOLERANCES.coincident:
                continue  # it fades to nothing here: the element does not have it (BG-273)
            was = found.get(e.layer)
            found[e.layer] = (th * share, share, e) if was is None else (was[0] + th * share, was[1] + share, was[2])
        if found:
            layers[i] = tuple(key for key in _stack_keys(reaches) if key in found)
            thick[i], shares[i], sources[i] = (tuple(found[key][k] for key in layers[i]) for k in range(3))
            covered[i] = True
    angles: tuple[tuple[float, ...], ...] = ()
    if any(getattr(e, "fibre", None) is not None for e in extents):
        from implicit_geometry_kernel.mesh.shell.fibre import layer_angles

        angles = layer_angles(mesh, geo, sources, t, z, element_normals(mesh))
    return LayerAssignment(tuple(layers), tuple(thick), covered, straddles, tuple(shares), angles)


def _row_reach(mesh) -> float:
    """How far, in metres, a span window's end may stand from the mesh row it shares (decision 0052, rule 1)."""
    recipe = getattr(mesh, "recipe", None)
    edges = [float(v) for v in (getattr(recipe, "edge", None) or ()) if v]
    h = max(edges) if edges else float(getattr(recipe, "h", None) or 0.0)
    return DEFAULT_TOLERANCES.mesh_line * h


def _span_share(extent, nz: np.ndarray, reach: float) -> float | None:
    """Share of an element's span that an extent's window covers, where a window end shares a row (R9.45).

    A window end within ``reach`` of a mesh row has no row of its own: it stands
    on that row, and lies inside the elements of one bay beside it. Such an
    element takes the layer at the share of its span the window covers.
    ``None`` where no end of the window lies inside the element within
    ``reach`` of one of its rows.
    """
    zr = extent.z_range
    if zr is None or reach <= 0.0 or len(nz) < 2:
        return None
    z0, z1 = float(np.min(nz)), float(np.max(nz))
    tol = DEFAULT_TOLERANCES.coincident * max(1.0, abs(z1))
    if z1 - z0 <= tol:
        return None
    ends = [float(c) for c in zr if z0 + tol < float(c) < z1 - tol]
    if not ends or any(min(c - z0, z1 - c) > reach * (1.0 + DEFAULT_TOLERANCES.coincident) for c in ends):
        return None
    return max(0.0, min(z1, float(zr[1])) - max(z0, float(zr[0]))) / (z1 - z0)


def _thickness_inside(extent, t: float, z: float) -> float:
    """An extent's thickness at the nearest point of its window to ``(t, z)``."""
    zr = extent.z_range
    zc = min(max(z, zr[0]), zr[1]) if zr is not None else z
    t0, t1 = extent.t_window(zc)
    return float(extent.thickness_at(min(max(t, float(t0)), float(t1)), zc))


def apply_layer_extents(mesh, geo, extents: Sequence[Any]):
    """``mesh`` with each covered element's ``layers``, ``layer_thicknesses``, ``thickness`` and ``eccentricity`` from the extents.

    The extents that cover an element are its whole laminate, so a layer that
    runs on through a cap (a skin ply) is given as an extent on the cap host too.
    An element no extent covers keeps its values. On a skin element the nodes
    are the skin mid-surface, half the skin's own gauge (``thickness``, which
    leaves a cap out) inside the outer mould line, and that gauge is kept: the
    stack's outer face stays on the mould line, so its new eccentricity is
    ``(t - thickness) / 2``, ``t`` the extents' total (``sum(layer_thicknesses)``),
    and a stack thicker than the gauge lies inward of the nodes as a cap does.
    Applying the same extents again changes nothing. Where an extent carries a
    fibre rule the mesh gets ``layer_angles`` (decision 0051): one angle per layer
    of every element, NaN where a layer has no rule and on every layer of an
    element no extent covers. A covered web element
    stays centred on its nodes and takes ``t`` as its thickness. Mesh lines at the extents' edges come from passing the
    same extents as ``sub_partitions`` to the partition mesher; a mesh built
    without them may have elements that straddle an edge
    (:attr:`LayerAssignment.straddles`). An extent with ``mesh_lines="span"``
    adds each layer it crosses at its covered share (decision 0031).

    Parameters
    ----------
    mesh : ShellMesh
        The blade's shell mesh.
    geo : BladeGeometry
        The blade the mesh was built from.
    extents : collections.abc.Sequence of LayerExtent
        Layer extents to place (decision 0028).

    Returns
    -------
    ShellMesh
        A new mesh; ``mesh`` is unchanged.
    """
    from dataclasses import replace

    a = assign_layer_extents(mesh, geo, extents)
    if not a.covered.any():
        return mesh
    layers = tuple(a.layers[i] if a.covered[i] else tuple(mesh.layers[i]) for i in range(len(mesh.elements)))
    lt = tuple(a.layer_thicknesses[i] if a.covered[i] else tuple(mesh.layer_thicknesses[i])
               for i in range(len(mesh.elements)))
    th = np.array(mesh.thickness, float, copy=True)
    ecc = np.array(mesh.eccentricity, float, copy=True)
    for i in np.flatnonzero(a.covered):
        total = float(sum(a.layer_thicknesses[i]))
        if mesh.surface[i] == "skin":
            # the nodes sit half the skin gauge inside the mould line (``cut``: mesh
            # thickness is the skin's, a cap is an offset); the gauge stays
            ecc[i] = 0.5 * (total - float(mesh.thickness[i]))
        else:
            th[i] = total
    angles = tuple(getattr(mesh, "layer_angles", ()) or ())
    if a.layer_angles:
        nan = float("nan")
        angles = tuple(a.layer_angles[i] if a.covered[i]
                       else (tuple(angles[i]) if angles else (nan,) * len(layers[i]))
                       for i in range(len(mesh.elements)))
    elif angles:  # the mesh has angles but these extents bring none: the covered elements' layers have no rule
        angles = tuple((float("nan"),) * len(layers[i]) if a.covered[i] else tuple(angles[i])
                       for i in range(len(mesh.elements)))
    return replace(mesh, layers=layers, layer_thicknesses=lt, thickness=th, eccentricity=ecc, layer_angles=angles)


def _foot_arc(points: np.ndarray, xy: np.ndarray) -> tuple[float, float]:
    """Distance from ``xy`` to a polyline and the arc length of its foot along it."""
    p = np.asarray(points, float)[:, :2]
    a, b = p[:-1], p[1:]
    d = b - a
    lengths = np.linalg.norm(d, axis=1)
    w = np.clip(np.einsum("ij,ij->i", xy - a, d) / np.maximum(lengths**2, np.finfo(float).tiny), 0.0, 1.0)
    dist = np.linalg.norm(a + w[:, None] * d - xy, axis=1)
    k = int(np.argmin(dist))
    return float(dist[k]), float(np.sum(lengths[:k]) + w[k] * lengths[k])


def _inside_a_bay(mesh, k: int) -> bool:
    """Whether node ``k`` is a count transition's inside node, between two stations."""
    origin = getattr(mesh, "node_origin", ())
    return len(origin) > k and origin[k] == "transition"


def node_parameters(mesh, geo) -> tuple[tuple[str, ...], np.ndarray]:
    """Each node's host and arc position at its station (decision 0038).

    Returns ``(host, arc)`` as stored on :attr:`ShellMesh.node_host` and
    :attr:`ShellMesh.node_arc`: a skin-loop node takes ``"loop"`` and its loop
    coordinate ``a`` (``ShellGraph.arc_intervals``), a node on a web or on the
    trailing-edge bond only takes the member's name and its distance along the
    member, and a node inside a rib or the tip closure ``"face"`` and NaN (its
    record is :func:`face_coordinates`). Every skin and web node lies on a station of the mesh, but for the
    inside nodes of a count transition (origin ``"transition"``), which lie on the
    section at their own ``z``.

    Parameters
    ----------
    mesh : ShellMesh
        The blade's shell mesh.
    geo : BladeGeometry
        The blade the mesh was built from.

    Returns
    -------
    tuple
        ``(host, arc)``: a tuple of host names and an ``(n_nodes,)`` array of arc
        positions in metres.
    """
    nodes = np.asarray(mesh.nodes, float)
    n = len(nodes)
    host = [""] * n
    arc = np.full(n, np.nan)
    on: dict[int, set] = {}
    skin_node = np.zeros(n, bool)
    for i, el in enumerate(mesh.elements):
        if mesh.surface[i] in RUN_SURFACES:
            for k in el:
                on.setdefault(int(k), set()).add(mesh.partition[i])
                skin_node[int(k)] |= mesh.surface[i] == "skin"
    stations = np.asarray(sorted(set(float(z) for z in mesh.stations)), float)
    graphs: dict[float, Any] = {}
    off_run = DEFAULT_TOLERANCES.gap  # metres: a node this far from a run is not on it
    for k, parts in on.items():
        z = float(nodes[k, 2])
        if stations.size:
            # A node inside a bay (a count transition's, decision 0052) is on the section at its own z.
            near = float(stations[int(np.argmin(np.abs(stations - z)))])
            z = near if abs(near - z) <= DEFAULT_TOLERANCES.coincident or not _inside_a_bay(mesh, k) else z
        graph = graphs.get(z)
        if graph is None:
            graph = graphs[z] = shell_graph_at(geo, z)
        intervals = graph.arc_intervals()
        loop = {r.name: r for r in graph.loop}
        webs = {r.name: r for r in (*graph.webs, *graph.branches)}
        best = None
        for name in sorted(parts):
            run = loop.get(name) or webs.get(name)
            if run is None or len(run.points) < 2:
                continue
            dist, along = _foot_arc(run.points, nodes[k, :2])
            on_loop = name in loop
            key = (not on_loop, dist)  # a loop host wins: it is the shared coordinate
            if best is None or key < best[0]:
                best = (key, "loop" if on_loop else name, intervals[name][0] + along)
        if skin_node[k] and (best is None or best[0][0] or best[0][1] > off_run):
            # the node is on none of its partitions' runs in this station's graph: the
            # mesh's last station after a topology event, where its elements are named
            # from the bay's lower station (decision 0018) and a name is gone or now
            # names another run. The loop is still its host (BG-110): the run it lies on
            for name, run in loop.items():
                if len(run.points) < 2:
                    continue
                dist, along = _foot_arc(run.points, nodes[k, :2])
                if best is None or best[0][0] or dist < best[0][1]:
                    best = ((False, dist), "loop", intervals[name][0] + along)
        if best is not None:
            host[k], arc[k] = best[1], best[2]
    for k in face_coordinates(mesh, tuple(host)):
        host[k] = FACE_HOST
    return tuple(host), arc


def layer_intervals(mesh) -> tuple[np.ndarray, ...]:
    """Each element's layers as intervals of ``n`` through the wall (decision 0036).

    A point of an element is ``X + n N``: ``X`` on the element's nodes (the skin
    or web mid-surface) and ``N`` its unit normal (``element_normals``, out of
    the section on the skin). Returns, per element, a ``(k, 2)`` array of
    ``(n0, n1)`` in metres for its ``k`` layers, innermost first; consecutive
    intervals share an end, so they tile the wall. The stack's mid-plane lies at
    ``n = -eccentricity`` and its total is ``sum(layer_thicknesses)``, so a skin
    element's stack ends on the outer mould line, ``n = +thickness / 2``, and a web
    stack is centred. The stored ``eccentricity`` is this stack's offset, not an
    independent number.

    Parameters
    ----------
    mesh : ShellMesh
        Mesh with ``layer_thicknesses`` and ``eccentricity`` set (for example by
        :func:`apply_layer_extents`).

    Returns
    -------
    tuple of ndarray
        One ``(k, 2)`` array per element.
    """
    out = []
    for i in range(len(mesh.elements)):
        lt = np.asarray(mesh.layer_thicknesses[i], float).reshape(-1)
        inner = -float(mesh.eccentricity[i]) - 0.5 * float(lt.sum())
        edges = inner + np.concatenate([[0.0], np.cumsum(lt)])
        out.append(np.column_stack([edges[:-1], edges[1:]]))
    return tuple(out)


__all__ = [
    "CURVATURE_FIELD_FRAMES",
    "NODE_FRAME_FIELD_FRAMES",
    "SubPartitionAssignment",
    "area_report",
    "LayerAssignment",
    "apply_layer_extents",
    "assign_layer_extents",
    "assign_sub_partitions",
    "element_curvature",
    "element_normals",
    "element_tz",
    "geometric_error",
    "layer_intervals",
    "node_parameters",
    "node_curvature",
    "node_frame",
    "node_thickness",
    "sample_thickness",
    "surface_tensors",
    "TensorSamples",
]
