"""The wall of an element that a span window's end lies inside (R9.46).

A window end closer than ``e h`` to a mesh row has no row of its own: it stands
on that row and lies inside the elements of the bay beside it (decision 0052,
rule 3). ``assign_layer_extents`` gives such an element the layer at the share
of its span the window covers (R9.45). Where the blade's own wall steps at the
end, the element's wall follows the same share, so the wall and the layers of
an element agree. An element that covers several partitions takes each one's wall this
way before they are shared (``partition_shares.with_shared_walls``).
"""

from __future__ import annotations

from collections.abc import Sequence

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


def _key(run) -> tuple:
    """The layers of a run by region: two pieces of one cap have the cap's layers."""
    from implicit_geometry_kernel.mesh.shell.fields import region_of

    return tuple(region_of(str(layer)) for layer in run.layers)


def _run_of(runs: dict, name: str):
    """The run of partition ``name`` beside a window's end, or one of the same region where the layout differs there.

    A web foot can split a cap at the end and not on the element's row: the pieces have the cap's wall.
    ``None`` where the region is not there, or its pieces do not have one wall.
    """
    from implicit_geometry_kernel.mesh.shell.fields import region_of

    if name in runs:
        return runs[name]
    pieces = [run for other, run in runs.items() if region_of(other) == region_of(name)]
    one = {(_key(run), tuple(run.layer_thicknesses_m), float(run.thickness)) for run in pieces}
    return pieces[0] if len(one) == 1 else None


class SpanEnds:
    """The ends of the bands' span windows that share a mesh row, and the wall of an element beside one (R9.46).

    Parameters
    ----------
    mesh : ShellMesh
        A shell mesh built with ``sub_partitions``.
    geo : BladeGeometry
        The blade the mesh was built from.
    sub_partitions : collections.abc.Sequence
        The bands the mesh was built with.
    """

    def __init__(self, mesh, geo, sub_partitions: Sequence):
        from implicit_geometry_kernel.mesh.shell.fields import _row_reach

        root, tip = float(geo.stations[0].z), float(geo.stations[-1].z)
        # an end at the root or the tip has no section on its far side: nothing steps inside the mesh there
        ends = sorted({float(z) for band in sub_partitions if band.z_range is not None for z in band.z_range
                       if root + _CUT < float(z) < tip - _CUT})
        reach = _row_reach(mesh)
        self.geo, self.nodes, self.elements = geo, np.asarray(mesh.nodes, float), mesh.elements
        self._sides: dict[float, tuple[dict, dict]] = {}
        rows = [float(z) for z in mesh.stations]
        self._in_bay: dict[int, list[float]] = {}
        for bay, (lo, hi) in enumerate(zip(rows[:-1], rows[1:])):
            # inside the bay, or within the rounding of its root row's section cut (BG-245)
            inside = [end for end in ends if min(lo, round(lo, 9)) < end < hi - _CUT and min(end - lo, hi - end) <= reach]
            if inside:
                self._in_bay[bay] = inside
        #: Elements of the skin in a bay with such an end.
        self.beside = [i for i, bay in enumerate(mesh.bay) if int(bay) in self._in_bay and mesh.surface[i] == "skin"]
        self._bay = mesh.bay

    def wall(self, element: int, name: str, z: float, wall: tuple) -> tuple:
        """``wall``, read on partition ``name`` at ``z``, as ``element`` has it.

        ``wall`` is ``(thickness, eccentricity, layers, layer thicknesses)``. Its numbers
        move by the step of the partition's wall across each end inside the element's bay,
        times the share of the element's span on the other side of the end from ``z``. That is all
        or none of it for an element of a count change that lies on one side. A share within
        1 % of none or all is none or all, as for the layers. A wall with no step at the
        end stays as it is, and so does one whose region is not on both sides of the end or has
        other layers there.
        """
        from implicit_geometry_kernel.mesh.shell.fields import _WHOLE_SHARE

        thickness, eccentricity, layers, layer_t = wall
        nz = self.nodes[list(self.elements[element]), 2]
        za, zb = float(nz.min()), float(nz.max())
        for end in self._in_bay.get(int(self._bay[element]), ()):
            if end not in self._sides:
                before, after = (shell_graph_at(self.geo, at) for at in _cuts_beside(end))
                self._sides[end] = ({r.name: r for r in before.loop}, {r.name: r for r in after.loop})
            a, b = (_run_of(side, name) for side in self._sides[end])
            if a is None or b is None or _key(a) != _key(b) or abs(float(b.thickness) - float(a.thickness)) <= _CUT:
                continue
            inboard = min(max(end - za, 0.0) / (zb - za), 1.0)
            inboard = 0.0 if inboard <= _WHOLE_SHARE else 1.0 if inboard >= 1.0 - _WHOLE_SHARE else inboard
            weight = (1.0 - inboard) if z < end else -inboard
            thickness += weight * (float(b.thickness) - float(a.thickness))
            eccentricity += weight * (float(b.eccentricity_m) - float(a.eccentricity_m))
            if len(layer_t) == len(a.layer_thicknesses_m) == len(b.layer_thicknesses_m):
                layer_t = tuple(float(t) + weight * (float(tb) - float(ta)) for t, ta, tb
                                in zip(layer_t, a.layer_thicknesses_m, b.layer_thicknesses_m))
        return thickness, eccentricity, layers, layer_t


__all__ = ["SpanEnds"]
