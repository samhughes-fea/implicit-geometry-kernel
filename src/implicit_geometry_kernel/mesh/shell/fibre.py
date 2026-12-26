"""Fibre angles of layers on a shell mesh: the fibre rules of decision 0051, evaluated.

A layer extent may carry a fibre rule (``LayerExtent.fibre``). Here each rule is
evaluated (:func:`~implicit_geometry_kernel.blade.fibre_rule_angles`) on the elements its
extent covers, and the angle is reported in radians,
counter-clockwise about the element normal ``e3`` from ``e1`` of the element's
laminate frame E (:func:`~implicit_geometry_kernel.mesh.shell.frames.element_axes`,
decision 0046), in ``(-pi/2, pi/2]``. Geometry only: the rule says how a fibre runs
on the surface, never which ply it is.

This module
imports neither ``fields`` nor ``frames`` (``fields`` calls it): the caller hands in the
element normals, and ``e1`` is :func:`~implicit_geometry_kernel.mesh.shell.frames.element_axes`'
default axis, the blade's reference axis tangent at the element's ``z`` (decision 0044; ``+z`` on
a straight axis), projected onto each element, which is E's ``e1`` on the skin and webs that
layer extents cover (``tests/test_fibre_rules.py`` checks the two agree).
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL

#: Fraction of a projected vector's length below which it is normal to an element (the
#: ``solve`` class, as ``BladeField.reference_frame`` uses for the axis tangent).
_NORMAL_TOL = _TOL.solve
#: Round-off slack on span positions (m).
_Z = _TOL.coincident


class _Axes:
    """``e1`` and ``e3`` of E on the elements extents cover (skin and webs).

    ``e1`` is the blade's reference axis tangent at the element's ``z`` projected onto
    the element (decision 0044), as ``element_axes`` gives it.
    """

    def __init__(self, normals: np.ndarray, tangents: np.ndarray) -> None:
        e3 = np.asarray(normals, float)
        d3 = np.asarray(tangents, float)
        p = d3 - np.einsum("ij,ij->i", d3, e3)[:, None] * e3
        size = np.linalg.norm(p, axis=1)
        self.e3 = e3
        self.e1 = np.divide(p, size[:, None], out=np.full_like(p, np.nan), where=size[:, None] > _NORMAL_TOL)


def _host_stations(mesh, host: str) -> np.ndarray:
    nodes = np.asarray(mesh.nodes, float)
    zs = [nodes[list(conn), 2] for conn, part in zip(mesh.elements, mesh.partition) if part == host]
    lo, hi = float(min(z.min() for z in zs)), float(max(z.max() for z in zs))
    st = np.asarray(sorted(set(float(s) for s in mesh.stations)), float)
    return st[(st >= lo - _Z) & (st <= hi + _Z)]


def _tangents(geo: Any, z: Any) -> np.ndarray:
    """The reference axis tangent at each ``z``, ``(n, 3)``: the reference axis of E (decision 0044)."""
    from implicit_geometry_kernel.blade import reference_axis

    zq = np.atleast_1d(np.asarray(z, float)).ravel()
    return np.asarray(reference_axis(geo).tangent(list(zq)), float).reshape(zq.size, 3)


def layer_angles(mesh, geo, sources: Sequence[Sequence[Any]], t: np.ndarray, z: np.ndarray,
                 normals: np.ndarray) -> tuple[tuple[float, ...], ...]:
    """Each element's layer angles from the fibre rules of the extents that cover it.

    Parameters
    ----------
    mesh : ShellMesh
        The blade's shell mesh.
    geo : BladeGeometry
        The blade the mesh was built from.
    sources : collections.abc.Sequence
        Per element, the layer extents that cover it, innermost first (aligned with
        its layer keys).
    t, z : numpy.ndarray
        Each element centroid's ``(t, z)`` on its partition (``element_tz``).
    normals : numpy.ndarray
        ``(n_elements, 3)`` unit element normals (``element_normals``).

    Returns
    -------
    tuple of tuple of float
        Per element, one angle (rad) per covering extent, about ``e3`` from E's
        ``e1``; NaN for an extent with no rule.
    """
    from implicit_geometry_kernel.blade import fibre_rule_angles

    jobs: dict[str, tuple[Any, list[int]]] = {}
    for i, src in enumerate(sources):
        for e in src:
            if getattr(e, "fibre", None) is not None:
                jobs.setdefault(e.name, (e, []))[1].append(i)
    values: dict[tuple[int, str], float] = {}
    if jobs:
        axes = _Axes(normals, _tangents(geo, z))
        for name, (e, els) in jobs.items():
            stations = _host_stations(mesh, e.host) if getattr(e.fibre, "kind", None) == "geodesic_from" else ()
            got = fibre_rule_angles(geo, e, t[els], z[els], axes.e1[els], axes.e3[els], stations, "element", els)
            values.update(((i, name), float(a)) for i, a in zip(els, got))
    return tuple(tuple(values.get((i, e.name), float("nan")) for e in src) for i, src in enumerate(sources))


__all__ = ["layer_angles"]
