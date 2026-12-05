"""Move a partition mesh onto a changed blade with the same connectivity (frozen topology).

A partition mesh puts every skin, web and stringer node on a station cut, at
a fraction ``t`` of its partition's run (decision 0015). :func:`morph_mesh`
keeps each node's station and ``t`` and evaluates them on another blade of
the same layout, so the node ids, elements, partitions and skeleton stay
those of the original mesh while the coordinates follow the new geometry.
Interior rib and tip-closure nodes follow their station ring by
inverse-distance weighting of the ring nodes' displacements.

With it, :func:`node_jacobian` gives ``dX/dp`` by central differences of the
morphed coordinates, which exists while the topology does not change between
``p - dp`` and ``p + dp`` (decision 0018 terminations, partitions that come
and go). That is the gradient a shape optimisation needs.
"""

from __future__ import annotations

from typing import Any, Callable

import numpy as np

from implicit_geometry_kernel.blade.skeleton import run_t

_SHEETS = ("skin", "web", "stringer", "trailing_edge_bond")


def _runs(graph) -> dict[str, np.ndarray]:
    out = {}
    for r in (*graph.loop, *graph.webs, *getattr(graph, "branches", ())):
        out[r.name] = np.asarray(r.points, float)[:, :2]
    return out


def _foot(pts: np.ndarray, xy: np.ndarray) -> tuple[float, float]:
    """``(t, distance)`` of the closest point of a polyline to ``xy``."""
    tt = run_t(pts)
    a, b = pts[:-1], pts[1:]
    ab = b - a
    w = np.clip(np.einsum("ij,ij->i", xy[None, :] - a, ab) / np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-300), 0.0, 1.0)
    foot = a + w[:, None] * ab
    d = np.linalg.norm(foot - xy[None, :], axis=1)
    k = int(np.argmin(d))
    return float(tt[k] + w[k] * (tt[k + 1] - tt[k])), float(d[k])


def _at_t(pts: np.ndarray, t: float) -> np.ndarray:
    tt = run_t(pts)
    return np.array([np.interp(t, tt, pts[:, 0]), np.interp(t, tt, pts[:, 1])])


def morph_mesh(mesh, geo, new_geo, *, tol: float = 1e-6) -> np.ndarray:
    """Node coordinates of ``mesh`` (made on ``geo``) placed on ``new_geo``, same node ids.

    Parameters
    ----------
    mesh:
        A partition mesh (``ShellMesh`` with a skeleton).
    geo, new_geo:
        The blade the mesh was made on, and a blade of the same layout whose
        partitions exist at the same stations.
    tol:
        Largest distance (metres) of a sheet node from its run on ``geo``.

    Returns
    -------
    numpy.ndarray
        ``(n_nodes, 3)`` coordinates; z is unchanged.

    Raises
    ------
    ValueError
        If the mesh is not a partition mesh, a node is not on its run, or a
        partition is missing on ``new_geo`` at a station.
    """
    if not getattr(mesh, "skeleton", ()):
        raise ValueError("morph_mesh needs a partition mesh (every node row a station cut)")
    nodes = np.asarray(mesh.nodes, float)
    out = nodes.copy()
    owner: dict[int, str] = {}
    owner_is_skin: dict[int, bool] = {}
    for i, (p, s) in enumerate(zip(mesh.partition, mesh.surface)):
        if s in _SHEETS:
            for k in mesh.elements[i]:
                if k not in owner or (s == "skin" and not owner_is_skin[k]):
                    owner[k] = p  # a node on the skin follows the skin (web feet included)
                    owner_is_skin[k] = s == "skin"
    by_z: dict[float, list[int]] = {}
    for k in range(len(nodes)):
        by_z.setdefault(round(float(nodes[k, 2]), 9), []).append(k)
    moved = np.zeros(len(nodes), bool)
    for zk, ids in by_z.items():
        old = _runs(geo.section_at(zk).shell_graph())
        new = _runs(new_geo.section_at(zk).shell_graph())
        for k in ids:
            part = owner.get(k)
            if part is None:
                continue
            if part not in old or part not in new:
                raise ValueError(f"partition {part!r} is missing at z = {zk:g} on one of the blades")
            t, dist = _foot(old[part], nodes[k, :2])
            if dist > tol:
                raise ValueError(f"node {k} is {dist:.3g} m off its run {part!r}; is this the blade the mesh was made on?")
            out[k, :2] = _at_t(new[part], t)
            moved[k] = True
        # Interior rib and tip nodes: inverse-distance weighted displacement of the moved nodes here.
        ring = [k for k in ids if moved[k]]
        if not ring:
            continue
        rp, rd = nodes[ring, :2], out[ring, :2] - nodes[ring, :2]
        for k in ids:
            if moved[k]:
                continue
            r2 = np.sum((rp - nodes[k, :2]) ** 2, axis=1)
            if np.any(r2 < 1e-24):
                out[k, :2] = nodes[k, :2] + rd[int(np.argmin(r2))]
            else:
                w = 1.0 / r2
                out[k, :2] = nodes[k, :2] + (w[:, None] * rd).sum(axis=0) / w.sum()
            moved[k] = True
    return out


def node_jacobian(mesh, geo_at: Callable[[float], Any], p: float, *, dp: float = 1e-6) -> np.ndarray:
    """``dX/dp`` of every node of ``mesh`` (made on ``geo_at(p)``), ``(n_nodes, 3)``.

    Central differences of :func:`morph_mesh` onto ``geo_at(p +- dp)``, with
    the topology frozen to ``mesh``.
    """
    base = geo_at(p)
    plus = morph_mesh(mesh, base, geo_at(p + dp))
    minus = morph_mesh(mesh, base, geo_at(p - dp))
    return (plus - minus) / (2.0 * dp)


__all__ = ["morph_mesh", "node_jacobian"]
