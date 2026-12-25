"""Element quality of a shell mesh by the curvature class of the surface under it.

A structured grid is judged differently on a flat, a singly curved and a doubly
curved surface: a flat or developable block can hold undistorted quads, a doubly
curved one cannot, and a shape measured in three dimensions mixes the distortion
of the grid in the surface with the bend of the surface under the element.
:func:`curvature_classes` sorts the skin and web elements by how far the surface
turns across one element, and :func:`quality_by_class` reports the scaled
Jacobian of each class twice: of the element as it is, and of the element laid
on the tangent plane at its centroid, which is its shape in the surface's own
metric to first order (R9 Section 3.21).
"""

from __future__ import annotations

from typing import Any

import numpy as np

from implicit_geometry_kernel.mesh.quality import linear_jacobian_quality
from implicit_geometry_kernel.mesh.shell.fields import element_curvature

__all__ = ["CLASSES", "TURN", "curvature_classes", "quality_by_class"]

#: A surface turns across an element along a principal direction when the element's
#: mean edge times that curvature passes this angle in radians (about one degree).
TURN = 0.02
#: The classes in order: no principal direction turns, one does, both do; ``unset``
#: where the curvature of the element's patch could not be found.
CLASSES = ("flat", "singly", "doubly", "unset")
#: An element whose own normal is further than this from the surface normal at its
#: centroid (cosine; 30 degrees) spans a crease, where the surface has no tangent plane.
_CREASE = 0.866


def _corners(mesh) -> tuple[np.ndarray, np.ndarray]:
    """Indices and ``(n, 4, 3)`` corners of the skin and web quads of ``mesh``."""
    idx = np.array([i for i, e in enumerate(mesh.elements)
                    if len(e) == 4 and mesh.surface[i] in ("skin", "web")], dtype=int)
    nodes = np.asarray(mesh.nodes, float)
    return idx, nodes[np.array([mesh.elements[i] for i in idx], dtype=int).reshape(-1, 4)]


def curvature_classes(mesh, geo, *, turn: float = TURN, curvature: dict | None = None) -> np.ndarray:
    """The curvature class of each element of ``mesh``.

    The class counts the principal directions along which the surface turns by
    more than ``turn`` across the element, :math:`|k_i|\\,\\bar e > \\texttt{turn}`
    with :math:`\\bar e` the element's mean edge: it is a property of the
    surface at the size of the mesh, so a gently curved skin is flat to a fine
    mesh and curved to a coarse one.

    Parameters
    ----------
    mesh:
        A :class:`~implicit_geometry_kernel.mesh.ShellMesh`.
    geo:
        The blade the mesh was made from.
    turn:
        The angle in radians past which a direction counts as curved.
    curvature:
        The result of ``element_curvature(mesh, geo)``, if already at hand.

    Returns
    -------
    numpy.ndarray
        ``(n_elements,)`` of ``"flat"``, ``"singly"``, ``"doubly"`` or ``"unset"``;
        ``""`` for an element that is not a skin or web quad.
    """
    cur = element_curvature(mesh, geo) if curvature is None else curvature
    out = np.array([""] * len(mesh.elements), dtype=object)
    idx, p = _corners(mesh)
    if idx.size == 0:
        return out
    edge = np.linalg.norm(p - np.roll(p, -1, axis=1), axis=2).mean(axis=1)
    k = np.abs(np.stack([np.asarray(cur["k1"], float)[idx], np.asarray(cur["k2"], float)[idx]], axis=1)) * edge[:, None]
    n_turn = np.sum(k > turn, axis=1)
    out[idx] = np.where(np.isnan(k).any(axis=1), CLASSES[3], np.asarray(CLASSES[:3], dtype=object)[n_turn])
    return out


def quality_by_class(mesh, geo, *, turn: float = TURN) -> dict[str, dict[str, Any]]:
    """Scaled Jacobian of the skin and web quads of ``mesh``, by curvature class.

    Parameters
    ----------
    mesh:
        A :class:`~implicit_geometry_kernel.mesh.ShellMesh`.
    geo:
        The blade the mesh was made from.
    turn:
        As for :func:`curvature_classes`.

    Returns
    -------
    dict
        For each class of :data:`CLASSES` that has elements: ``count``;
        ``webs``, how many of them are web elements; ``worst`` and ``low``, the
        smallest scaled Jacobian and its first percentile; ``worst_in_surface``,
        the smallest scaled Jacobian of the elements laid on the tangent plane
        at their centroids, over those that span no crease (``nan`` where there is none); and ``elements``, their
        indices in the mesh.
    """
    cur = element_curvature(mesh, geo)
    classes = curvature_classes(mesh, geo, turn=turn, curvature=cur)
    idx, p = _corners(mesh)
    out: dict[str, dict[str, Any]] = {}
    if idx.size == 0:
        return out
    scaled = linear_jacobian_quality(p.reshape(-1, 3), np.arange(4 * len(idx)).reshape(-1, 4).tolist())["scaled_jacobian"]
    normal = np.asarray(cur["normal"], float)[idx]
    off = p - p.mean(axis=1, keepdims=True)
    laid = p - np.einsum("eij,ej->ei", off, normal)[:, :, None] * normal[:, None, :]
    own = np.sum(np.cross(p, np.roll(p, -1, axis=1)), axis=1)
    own /= np.linalg.norm(own, axis=1, keepdims=True)
    with np.errstate(invalid="ignore"):
        known = np.abs(np.einsum("ej,ej->e", own, normal)) > _CREASE  # False where the normal is unset
    in_surface = np.full(len(idx), np.nan)
    if known.any():
        in_surface[known] = linear_jacobian_quality(
            laid[known].reshape(-1, 3), np.arange(4 * int(known.sum())).reshape(-1, 4).tolist())["scaled_jacobian"]
    for name in CLASSES:
        at = classes[idx] == name
        if not at.any():
            continue
        out[name] = {
            "count": int(at.sum()),
            "webs": int(sum(1 for i in idx[at] if mesh.surface[i] == "web")),
            "worst": float(scaled[at].min()),
            "low": float(np.percentile(scaled[at], 1)),
            "worst_in_surface": float(np.nanmin(in_surface[at])) if known[at].any() else float("nan"),
            "elements": idx[at],
        }
    return out
