"""Ears of a face mesh: triangles at a corner of the boundary, judged against what the corner allows.

A tip closure or a rib is meshed inside a boundary it is given: the skin's
nodes on that row. At a corner of the boundary sharper than a triangle's own
corner (a sharp trailing edge), the two boundary edges that meet there are two
sides of one triangle whatever the mesher does, an *ear*. Its shape is set by
the corner's angle and by the two edges' lengths, not by the mesher, so its
scaled Jacobian is set beside the best a triangle with that corner can have,
the one with the two edges equal (R9.44).
"""
from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from implicit_geometry_kernel.mesh.quality.jacobian import linear_jacobian_quality

__all__ = ["EAR_DTYPE", "ear_quality"]

EAR_DTYPE = np.dtype([
    ("element", np.int64),
    ("node", np.int64),
    ("angle", float),
    ("edge_ratio", float),
    ("scaled_jacobian", float),
    ("allowed", float),
    ("ratio", float),
])
"""One row per ear. ``element`` is its place in the elements given and ``node`` the
corner's node; ``angle`` the corner's angle in degrees; ``edge_ratio`` the longer of
the two boundary edges over the shorter; ``scaled_jacobian`` the ear's own (R9.21);
``allowed`` that of the triangle with the same corner and equal edges; ``ratio`` the
first over the second, 1 for an ear as good as its corner allows.
"""


def _allowed(angle: float) -> float:
    """The scaled Jacobian of the isosceles triangle whose apex angle is ``angle`` (rad)."""
    tri = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [np.cos(angle), np.sin(angle), 0.0]])
    return float(linear_jacobian_quality(tri, [(0, 1, 2)])["scaled_jacobian"][0])


def ear_quality(nodes: np.ndarray, elements: Sequence[Sequence[int]]) -> np.ndarray:
    """The ears among the ``elements`` of one face mesh, each beside what its corner allows.

    Parameters
    ----------
    nodes:
        ``(n, 3)`` node coordinates.
    elements:
        Node ids of the face's elements (one tip closure, or one rib), in ring
        order. An edge that one element alone has is on the face's boundary.

    Returns
    -------
    numpy.ndarray
        One :data:`EAR_DTYPE` row per triangle with two boundary edges, at the
        node the two edges share.
    """
    nodes = np.asarray(nodes, float).reshape(-1, 3)
    uses: dict[tuple[int, int], int] = {}
    for element in elements:
        ring = [int(k) for k in element]
        for a, b in zip(ring, ring[1:] + ring[:1]):
            key = (min(a, b), max(a, b))
            uses[key] = uses.get(key, 0) + 1
    rows = []
    for i, element in enumerate(elements):
        ring = [int(k) for k in element]
        if len(ring) != 3:
            continue
        best_row = None
        for k in range(3):
            apex, left, right = ring[k], ring[k - 1], ring[(k + 1) % 3]
            if uses[(min(apex, left), max(apex, left))] != 1 or uses[(min(apex, right), max(apex, right))] != 1:
                continue
            u, v = nodes[left] - nodes[apex], nodes[right] - nodes[apex]
            lu, lv = float(np.linalg.norm(u)), float(np.linalg.norm(v))
            if not min(lu, lv) > 0.0:
                continue
            angle = float(np.arccos(np.clip(float(u @ v) / (lu * lv), -1.0, 1.0)))
            # A face of one triangle has three such corners: the sharpest is the one that binds.
            if best_row is None or angle < best_row[0]:
                best_row = (angle, apex, max(lu, lv) / min(lu, lv))
        if best_row is None:
            continue
        angle, apex, edge_ratio = best_row
        own = float(linear_jacobian_quality(nodes, [ring])["scaled_jacobian"][0])
        allowed = _allowed(angle)
        rows.append((i, apex, np.degrees(angle), edge_ratio, own, allowed, own / allowed if allowed > 0.0 else 0.0))
    return np.array(rows, dtype=EAR_DTYPE)
