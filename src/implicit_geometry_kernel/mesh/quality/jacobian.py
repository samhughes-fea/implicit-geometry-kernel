"""Element Jacobian quality: scaled Jacobian and condition number (R9.21).

Both measures are read from the target-normalised Jacobian ``T = J W^{-1}``
at sample points of each element (Knupp's target-matrix form). ``J`` is the
``3 x 2`` matrix of tangent vectors ``[x_xi, x_eta]`` and ``W`` is the same
matrix for the ideal element of that kind, so ``T`` is a rotation times a size
exactly where the element is ideal:

* **scaled Jacobian** ``(t_0 x t_1) . n / (|t_0| |t_1|)``, with ``n`` the
  element's unit Newell normal: 1 where the element is ideal, 0 where it
  folds, negative where it turns inside out; the minimum over the samples is
  reported;
* **condition number** ``|T|_F |T^{-1}|_F / 2 = (|t_0|^2 + |t_1|^2) / (2 det T)``:
  1 where the element is ideal, growing without bound as it degenerates,
  ``inf`` where ``det T <= 0``; the maximum over the samples is reported.

The ideal element and the samples per kind:

========================  ===================  =================================================
Element                   Ideal (``W``)        Samples
========================  ===================  =================================================
3-node triangle           equilateral          the three corners
4-node quad               square               the four corners
polygon, 5 or more nodes  regular polygon      the fan of triangles from the vertex mean
6-node curved triangle    equilateral          nodes, centroid, 3 Gauss points; three corner frames
8-node curved quad        square               nodes, centre, 2 x 2 Gauss points
========================  ===================  =================================================

A polygon is measured on its fan from the mean of its vertices, so a concave
polygon that is star-shaped about that point is valid; a corner of a fan
triangle is ``(c, p_k, p_{k+1})`` with ideal apex angle ``2 pi / n``.

For linear elements the corner values are the 2D measures of the Verdict
library (``quad_scaled_jacobian``, ``quad_condition``, ``tri_condition``).
A 6-node triangle is measured in all three of its corner frames, so its
scaled Jacobian does not depend on which corner is listed first.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

JACOBIAN_DTYPE = np.dtype([("scaled_jacobian", float), ("condition", float)])
"""One row per element: smallest scaled Jacobian and largest condition number."""

#: Verdict's acceptable ranges, used as the documented thresholds (V3).
ACCEPTABLE = {
    "tri": {"scaled_jacobian": 0.5, "condition": 1.3},
    "quad": {"scaled_jacobian": 0.3, "condition": 4.0},
}

_S3 = np.sqrt(3.0)
#: ``W^{-1}`` of the equilateral triangle's corner (legs (1, 0) and (1/2, sqrt(3)/2)).
_TRI_W_INV = np.array([[1.0, -1.0 / _S3], [0.0, 2.0 / _S3]])
#: Reference-frame changes that put corner 1 or 2 of a triangle at the origin.
_TRI_FRAMES = (
    np.eye(2),
    np.array([[-1.0, -1.0], [1.0, 0.0]]),
    np.array([[0.0, 1.0], [-1.0, -1.0]]),
)


def _unit_normals(p: np.ndarray) -> np.ndarray:
    """Unit Newell normal of each element's corner ring; ``(E, k, 3) -> (E, 3)``."""
    normal = np.sum(np.cross(p, np.roll(p, -1, axis=1)), axis=1)
    length = np.linalg.norm(normal, axis=1)
    return np.divide(normal, length[:, None], out=np.zeros_like(normal), where=(length > 0.0)[:, None])


def _measures(g0: np.ndarray, g1: np.ndarray, normal: np.ndarray, w_inv: np.ndarray
              ) -> tuple[np.ndarray, np.ndarray]:
    """Scaled Jacobian and condition of ``T = [g0 g1] w_inv``, per sample.

    ``g0``, ``g1`` are ``(E, S, 3)``; ``normal`` is ``(E, 3)``.
    """
    t0 = g0 * w_inv[0, 0] + g1 * w_inv[1, 0]
    t1 = g0 * w_inv[0, 1] + g1 * w_inv[1, 1]
    det = np.einsum("esd,ed->es", np.cross(t0, t1), normal)
    l0, l1 = np.linalg.norm(t0, axis=-1), np.linalg.norm(t1, axis=-1)
    lens = l0 * l1
    scaled = np.divide(det, lens, out=np.zeros_like(det), where=lens > 0.0)
    good = det > 0.0
    cond = np.divide(l0 * l0 + l1 * l1, 2.0 * det, out=np.full_like(det, np.inf), where=good)
    return scaled, cond


def _empty(n: int) -> np.ndarray:
    out = np.zeros(n, dtype=JACOBIAN_DTYPE)
    out["condition"] = np.inf
    return out


def _tri_from_jacobian(g0: np.ndarray, g1: np.ndarray, normal: np.ndarray
                       ) -> tuple[np.ndarray, np.ndarray]:
    """Worst scaled Jacobian and condition of a triangle sampled in its reference frame."""
    scaled = np.full(g0.shape[:2], np.inf)
    cond = np.zeros(g0.shape[:2])
    for frame in _TRI_FRAMES:
        s, c = _measures(g0, g1, normal, frame @ _TRI_W_INV)
        scaled = np.minimum(scaled, s)
        cond = np.maximum(cond, c)
    return scaled.min(axis=1), cond.max(axis=1)


def _linear_block(p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``(E, n, 3)`` corners of equal-sized linear elements."""
    n = p.shape[1]
    normal = _unit_normals(p)
    if n == 3:
        g0 = (p[:, 1] - p[:, 0])[:, None, :]
        g1 = (p[:, 2] - p[:, 0])[:, None, :]
        return _tri_from_jacobian(g0, g1, normal)
    if n == 4:
        g0 = np.roll(p, -1, axis=1) - p
        g1 = np.roll(p, 1, axis=1) - p
        s, c = _measures(g0, g1, normal, np.eye(2))
        return s.min(axis=1), c.max(axis=1)
    centre = p.mean(axis=1, keepdims=True)
    g0 = p - centre
    g1 = np.roll(p, -1, axis=1) - centre
    theta = 2.0 * np.pi / n
    w_inv = np.array([[1.0, -np.cos(theta) / np.sin(theta)], [0.0, 1.0 / np.sin(theta)]])
    s, c = _measures(g0, g1, normal, w_inv)
    return s.min(axis=1), c.max(axis=1)


def linear_jacobian_quality(nodes: np.ndarray, elements: Sequence[Sequence[int]]) -> np.ndarray:
    """Scaled Jacobian and condition number of each linear element.

    Parameters
    ----------
    nodes:
        ``(n, 3)`` node coordinates.
    elements:
        Node ids of each element, in ring order: triangles, quads or polygons
        of five or more nodes.

    Returns
    -------
    numpy.ndarray
        One :data:`JACOBIAN_DTYPE` row per element.
    """
    nodes = np.asarray(nodes, float).reshape(-1, 3)
    out = _empty(len(elements))
    grouped: dict[int, list[int]] = {}
    for i, element in enumerate(elements):
        grouped.setdefault(len(element), []).append(i)
    for n, idx in grouped.items():
        if n < 3:
            continue
        conn = np.asarray([list(elements[i]) for i in idx], np.int64)
        scaled, cond = _linear_block(nodes[conn])
        out["scaled_jacobian"][idx] = scaled
        out["condition"][idx] = cond
    return out


def curved_jacobian_quality(nodes: np.ndarray, elements: Sequence[Sequence[int]]) -> np.ndarray:
    """Scaled Jacobian and condition number of each 8-node quad and 6-node triangle.

    Node order is the corners, then the mid-sides of edges 0-1, 1-2, 2-3 (and
    3-0), as in :class:`~implicit_geometry_kernel.mesh.shell.QuadraticShellMesh`.
    The reference normal is the unit Newell normal of the corners, so a curved
    element that folds against the facet its corners span reads at or below 0.

    Returns
    -------
    numpy.ndarray
        One :data:`JACOBIAN_DTYPE` row per element.
    """
    from implicit_geometry_kernel.mesh.shell.quadratic import _QUAD8_D, _TRI6_D

    nodes = np.asarray(nodes, float).reshape(-1, 3)
    out = _empty(len(elements))
    for size, n_corner, derivs in ((8, 4, _QUAD8_D), (6, 3, _TRI6_D)):
        idx = [i for i, e in enumerate(elements) if len(e) == size]
        if not idx:
            continue
        p = nodes[np.asarray([list(elements[i]) for i in idx], np.int64)]
        d = np.stack(derivs)  # (S, 2, size)
        g = np.einsum("skn,end->eskd", d, p)
        normal = _unit_normals(p[:, :n_corner])
        if size == 8:
            s, c = _measures(g[:, :, 0], g[:, :, 1], normal, np.eye(2))
            scaled, cond = s.min(axis=1), c.max(axis=1)
        else:
            scaled, cond = _tri_from_jacobian(g[:, :, 0], g[:, :, 1], normal)
        out["scaled_jacobian"][idx] = scaled
        out["condition"][idx] = cond
    bad = [i for i, e in enumerate(elements) if len(e) not in (6, 8)]
    if bad:
        raise ValueError(f"curved elements have 6 or 8 nodes; element {bad[0]} has {len(elements[bad[0]])}")
    return out


__all__ = ["ACCEPTABLE", "JACOBIAN_DTYPE", "curved_jacobian_quality", "linear_jacobian_quality"]
