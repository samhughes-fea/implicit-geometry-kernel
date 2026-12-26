"""A node inside a rib or the tip closure as a weighted sum of its face's ring (decision 0055).

A node of the shell mesh is the geometry at a parameter point (decision 0038). A node
on the skin loop, a web or the trailing-edge bond has a host and an arc position
(``mesh.node_parameters``). A node inside a planar face lies on no run of the
section: its host is ``"face"`` and its record, in ``ShellMesh.node_face``, is the
nodes of the face's boundary with one weight each. The node is the weighted sum of
those nodes (mean value coordinates), so it follows the face's ring.

Comes in: a shell mesh. Goes out: a dict of arrays. Imports nothing from ``blade``.
"""

from __future__ import annotations

from typing import Any

import numpy as np

#: Surfaces whose nodes lie on a run of the station's shell graph.
RUN_SURFACES = ("skin", "web", "trailing_edge_bond")
#: Host name of a node inside a planar face (a rib or the tip closure).
FACE_HOST = "face"


def _mean_value_weights(x: np.ndarray, a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Mean value coordinates of ``x`` over oriented boundary edges ``a -> b`` (2-D).

    Returns the per-edge shares for the start and the end node of each edge, not yet
    summed per node or normalised. Edges of a hole run the other way round, so the
    same sum holds for a face with holes.
    """
    u, v = a - x, b - x
    ru, rv = np.linalg.norm(u, axis=1), np.linalg.norm(v, axis=1)
    cross = u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]
    dot = np.einsum("ij,ij->i", u, v)
    t = np.tan(0.5 * np.arctan2(cross, dot))  # tan(alpha / 2), signed
    return t / ru, t / rv


def face_coordinates(mesh: Any, host: tuple[str, ...] | None = None) -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """Each face-interior node as a weighted sum of its face's boundary nodes (decision 0055).

    A rib and the tip closure are planar faces meshed inside a ring of the shell. A
    node inside one lies on no run of the section, so its parameter record is its
    mean value coordinates on the face's boundary: weights that sum to one and give
    the node back from the boundary nodes, exactly for any planar boundary. When
    the ring moves with a design parameter, the same weights move the node with it.

    Parameters
    ----------
    mesh : ShellMesh
        The blade's shell mesh.
    host : tuple of str, optional
        Per-node hosts (default ``mesh.node_host``); a node with a host other than
        ``""`` or ``"face"`` is not a face-interior node.

    Returns
    -------
    dict
        ``{node: (ring, weights)}``: the face's boundary node ids, ``(m,)`` int, and
        one weight each, ``(m,)``, summing to 1, with ``nodes[node] = weights @
        nodes[ring]``.
    """
    nodes = np.asarray(mesh.nodes, float)
    hosts = tuple(mesh.node_host) if host is None else tuple(host)
    faces: dict[tuple[str, str], list[int]] = {}
    for i, srf in enumerate(mesh.surface):
        if srf not in RUN_SURFACES:
            faces.setdefault((srf, mesh.partition[i]), []).append(i)
    out: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for elements in faces.values():
        # one planar face per connected piece (a rib name can hold several cells)
        count: dict[tuple[int, int], int] = {}
        for i in elements:
            el = [int(k) for k in mesh.elements[i]]
            for p, q in zip(el, el[1:] + el[:1]):
                count[(p, q)] = count.get((p, q), 0) + 1
        boundary = [(p, q) for (p, q) in count if (q, p) not in count]
        if not boundary:
            continue
        inside = sorted({int(k) for i in elements for k in mesh.elements[i]} - {p for p, _ in boundary})
        inside = [k for k in inside if len(hosts) <= k or hosts[k] in ("", FACE_HOST)]
        if not inside:
            continue
        start = np.array([p for p, _ in boundary], int)
        end = np.array([q for _, q in boundary], int)
        ring, where = np.unique(np.concatenate([start, end]), return_inverse=True)
        for k in inside:
            ws, we = _mean_value_weights(nodes[k, :2], nodes[start, :2], nodes[end, :2])
            w = np.bincount(where, weights=np.concatenate([ws, we]), minlength=len(ring))
            out[k] = (ring.copy(), w / w.sum())
    return out


__all__ = ["FACE_HOST", "RUN_SURFACES", "face_coordinates"]
