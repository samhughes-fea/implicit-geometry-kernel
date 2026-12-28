"""The wall of an element that a span window's end lies inside (R9.46).

A window end closer than ``e h`` to a mesh row has no row of its own: it stands
on that row and lies inside the elements of the bay beside it (decision 0052,
rule 3). ``assign_layer_extents`` gives such an element the layer at the share
of its span the window covers (R9.45). Where the blade's own wall steps at the
end, the element's wall follows the same share, so the wall and the layers of
an element agree.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace

import numpy as np

from implicit_geometry_kernel.mesh.shell.partition_mesh import shell_graph_at
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

#: One step of the span positions a section is cut at (``LoftGeometry._cut_key``).
_CUT = DEFAULT_TOLERANCES.coincident


def _cuts_beside(z: float) -> tuple[float, float]:
    """The section cuts just inboard of ``z`` and at or just outboard of it."""
    from implicit_geometry_kernel.mesh.shell.stations import _cut_row

    after = _cut_row(z)
    before = round(after - _CUT, 9)
    return (before if before < z else round(before - _CUT, 9)), after


def with_span_shared_walls(mesh, geo, sub_partitions: Sequence):
    """``mesh`` with the wall of every element a window's end lies inside taken at the covered share (R9.46).

    For each end of a band's span window that shares a mesh row and lies inside
    an element, the element's thickness, eccentricity and layer thicknesses move
    by the step of its partition's wall across the end, times the share of the
    element's span outboard of the end. A share within 1 % of none or all is none
    or all, as for the layers. A wall with no step at the end is left as it is, and
    so is an element whose partition is not on both sides of the end or whose
    wall has other layers there.

    Parameters
    ----------
    mesh : ShellMesh
        A shell mesh built with ``sub_partitions``.
    geo : BladeGeometry
        The blade the mesh was built from.
    sub_partitions : collections.abc.Sequence
        The bands the mesh was built with.

    Returns
    -------
    ShellMesh
        ``mesh`` itself, or a new mesh with the shared walls.
    """
    from implicit_geometry_kernel.mesh.shell.fields import _WHOLE_SHARE, _row_reach

    root, tip = float(geo.stations[0].z), float(geo.stations[-1].z)
    # an end at the root or the tip has no section on its far side: nothing steps inside the mesh there
    ends = sorted({float(z) for band in sub_partitions if band.z_range is not None for z in band.z_range
                   if root + _CUT < float(z) < tip - _CUT})
    reach = _row_reach(mesh)
    if not ends or reach <= 0.0:
        return mesh
    nodes = np.asarray(mesh.nodes, float)
    tol = DEFAULT_TOLERANCES.coincident
    steps: dict[float, tuple[dict, dict]] = {}
    thickness = np.array(mesh.thickness, float, copy=True)
    eccentricity = np.array(mesh.eccentricity, float, copy=True)
    layer_t = list(mesh.layer_thicknesses)
    changed = False
    for i, element in enumerate(mesh.elements):
        if mesh.surface[i] != "skin":
            continue
        nz = nodes[list(element), 2]
        za, zb = float(nz.min()), float(nz.max())
        for end in ends:
            # inside the element, or within the rounding of its root row's section cut (BG-245)
            if not min(za, round(za, 9)) < end < zb - tol or min(end - za, zb - end) > reach:
                continue
            if end not in steps:
                before, after = (shell_graph_at(geo, z) for z in _cuts_beside(end))
                steps[end] = ({r.name: r for r in before.loop}, {r.name: r for r in after.loop})
            a, b = (side.get(mesh.partition[i]) for side in steps[end])
            if a is None or b is None or tuple(a.layers) != tuple(b.layers):
                continue
            if abs(float(b.thickness) - float(a.thickness)) <= tol:
                continue
            inboard = max(end - za, 0.0) / (zb - za)
            inboard = 0.0 if inboard <= _WHOLE_SHARE else 1.0 if inboard >= 1.0 - _WHOLE_SHARE else inboard
            # the element's wall is the one at its owning row: inboard of the end if that row is
            # the element's root, outboard of it otherwise
            owner = float(mesh.owner_z[i]) if len(mesh.owner_z) == len(mesh.elements) else za
            weight = (1.0 - inboard) if owner < end else -inboard
            if weight == 0.0:
                continue
            thickness[i] += weight * (float(b.thickness) - float(a.thickness))
            eccentricity[i] += weight * (float(b.eccentricity_m) - float(a.eccentricity_m))
            if len(layer_t[i]) == len(a.layer_thicknesses_m) == len(b.layer_thicknesses_m):
                layer_t[i] = tuple(float(t) + weight * (float(tb) - float(ta)) for t, ta, tb
                                   in zip(layer_t[i], a.layer_thicknesses_m, b.layer_thicknesses_m))
            changed = True
    if not changed:
        return mesh
    return replace(mesh, thickness=thickness, eccentricity=eccentricity, layer_thicknesses=tuple(layer_t))


__all__ = ["with_span_shared_walls"]
