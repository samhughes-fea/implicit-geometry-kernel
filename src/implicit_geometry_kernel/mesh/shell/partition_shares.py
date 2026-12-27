"""The share of each partition an element covers, where a mesh line is not on the partitions' edge (R9.42).

The mesher puts a mesh line on its neighbour where the strip between them is
narrower than a tenth of the local element edge (decision 0052, rule 1). The
strip then has no elements of its own: the elements beside it cover it, and
carry their own partition's name. These functions measure what each element
covers, so that the strip's wall and layers are carried at its share of the
element and nothing of a partition is lost at a coarse element size.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

from implicit_geometry_kernel.mesh.shell.partition_mesh import shell_graph_at
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

#: A share of an element this small is none: the arc positions of two nodes on one
#: line differ by rounding only.
_NO_SHARE = 1e-9


def partition_shares(mesh, geo) -> tuple[tuple[tuple[str, float], ...], ...]:
    """Per element, the partitions it covers and the share of its area on each (R9.42).

    An element's edge along a station is an interval of the skin loop's arc
    there (:attr:`ShellMesh.node_arc`), and the section's partitions tile that
    arc (``ShellGraph.arc_intervals``). The share of a partition is the length
    of the element's edges on it over the length of the edges, summed over the
    element's stations: its share of the element's area where the partitions'
    edges run straight between the two stations, as the mesh's own lines do.

    Only a skin element with every node on a station and its own partition in
    the section at each of them is measured. Every other element (a web's, a
    rib's, one beside a count change's inside nodes, one of a bay where the
    partitions change) is wholly its own partition's.

    Parameters
    ----------
    mesh : ShellMesh
        A shell mesh with its node records (``node_host``, ``node_arc``).
    geo : BladeGeometry
        The blade the mesh was built from.

    Returns
    -------
    tuple
        Per element, ``((partition, share), ...)``: its own partition first, then
        the others by falling share. The shares sum to 1.
    """
    n = len(mesh.elements)
    own = tuple(((part, 1.0),) for part in mesh.partition)
    host = tuple(getattr(mesh, "node_host", ()))
    arc = np.asarray(getattr(mesh, "node_arc", ()), float)
    nodes = np.asarray(mesh.nodes, float)
    if len(host) != len(nodes) or len(arc) != len(nodes):
        return own
    stations = np.asarray(sorted({float(z) for z in mesh.stations}), float)
    if not stations.size:
        return own
    at: dict[float, tuple[dict, float]] = {}

    def loop_at(z: float) -> tuple[dict, float]:
        if z not in at:
            graph = shell_graph_at(geo, z)
            every = graph.arc_intervals()
            loop = {r.name: every[r.name] for r in graph.loop}
            at[z] = (loop, max((a1 for _a0, a1 in loop.values()), default=0.0))
        return at[z]

    out: list[tuple[tuple[str, float], ...]] = list(own)
    for i in range(n):
        if mesh.surface[i] != "skin":
            continue
        conn = [int(k) for k in mesh.elements[i]]
        if any(host[k] != "loop" for k in conn):
            continue
        row = np.argmin(np.abs(stations[None, :] - nodes[conn, 2][:, None]), axis=1)
        if np.any(np.abs(stations[row] - nodes[conn, 2]) > DEFAULT_TOLERANCES.coincident):
            continue
        part = mesh.partition[i]
        on: dict[str, float] = {}
        edges = 0.0
        for j in sorted(set(row.tolist())):
            a = arc[[k for k, r in zip(conn, row) if r == j]]
            if a.size < 2:
                continue
            loop, ring = loop_at(float(stations[j]))
            if part not in loop:
                on = {}
                break
            if float(a.max() - a.min()) > 0.5 * ring:
                a = np.where(a < 0.5 * ring, a + ring, a)  # an edge across the loop's start, or up to it
            lo, hi = float(a.min()), float(a.max())
            edges += hi - lo
            for name, (a0, a1) in loop.items():
                both = max(min(hi, a1) - max(lo, a0), 0.0) + max(min(hi, a1 + ring) - max(lo, a0 + ring), 0.0)
                if both > 0.0:
                    on[name] = on.get(name, 0.0) + both
        if edges <= 0.0 or not on:
            continue
        others = sorted(((s / edges, name) for name, s in on.items() if name != part and s / edges > _NO_SHARE),
                        reverse=True)
        if others:
            rest = sum(s for s, _name in others)
            out[i] = ((part, max(1.0 - rest, 0.0)),) + tuple((name, s) for s, name in others)
    return tuple(out)


def shared_wall(shares: Sequence[tuple[str, float]], walls: Mapping[str, Any]) -> tuple[float, float, tuple, tuple]:
    """The wall of an element that covers several partitions: each partition's wall at its share (R9.42).

    The stacks are laid from the outer mould line, which the partitions share,
    so the layers are merged from the outside in: the layers at one depth of
    their stacks stand together, each at its share of its own thickness.

    Parameters
    ----------
    shares : collections.abc.Sequence
        ``((partition, share), ...)`` of one element (:func:`partition_shares`).
    walls : collections.abc.Mapping
        Partition name to ``(thickness, eccentricity, layers, layer_thicknesses)``.

    Returns
    -------
    tuple
        ``(thickness, eccentricity, layers, layer_thicknesses)`` of the element,
        the layers innermost first.
    """
    thickness = sum(s * float(walls[name][0]) for name, s in shares)
    eccentricity = sum(s * float(walls[name][1]) for name, s in shares)
    depth = max(len(walls[name][2]) for name, _s in shares)
    keys: list[str] = []
    thick: list[float] = []
    for level in range(depth, 0, -1):  # innermost first
        at_level: dict[str, float] = {}
        for name, s in shares:
            layers, layer_t = walls[name][2], walls[name][3]
            if level <= len(layers):
                key = layers[len(layers) - level]
                at_level[key] = at_level.get(key, 0.0) + s * float(layer_t[len(layers) - level])
        for key, t in at_level.items():
            if key in keys:
                thick[keys.index(key)] += t
            else:
                keys.append(key)
                thick.append(t)
    return float(thickness), float(eccentricity), tuple(keys), tuple(thick)


def with_shared_walls(mesh, geo):
    """``mesh`` with the wall of every element that covers a second partition shared between them (R9.42).

    Each such element takes :func:`shared_wall` of its own wall and the walls the
    other partitions have in the section at the element's owning station, and the
    mesh records the shares (:attr:`ShellMesh.partition_shares`). A mesh whose
    elements are each wholly on their own partition is returned as it is. An
    element keeps its own wall, whole, where one of the walls has layers that are
    not one thickness each (the trailing-edge closure's bonded skins); a
    ``fallback`` event counts them and gives the largest share left out.

    Parameters
    ----------
    mesh : ShellMesh
        A shell mesh with its node records.
    geo : BladeGeometry
        The blade the mesh was built from.

    Returns
    -------
    ShellMesh
        ``mesh`` itself, or a new mesh with the shared walls.
    """
    from dataclasses import replace

    shares = list(partition_shares(mesh, geo))
    mixed = [i for i, s in enumerate(shares) if len(s) > 1]
    if not mixed:
        return mesh
    thickness = np.array(mesh.thickness, float, copy=True)
    eccentricity = np.array(mesh.eccentricity, float, copy=True)
    layers = list(mesh.layers)
    layer_t = list(mesh.layer_thicknesses)
    owner = tuple(getattr(mesh, "owner_z", ())) or tuple(mesh.z0)
    runs: dict[float, dict] = {}
    unshared: list[tuple[int, float]] = []  # (element, the share of it on other partitions)
    for i in mixed:
        z = float(owner[i])
        if z not in runs:
            runs[z] = {r.name: r for r in shell_graph_at(geo, z).loop}
        walls = {mesh.partition[i]: (thickness[i], eccentricity[i], tuple(layers[i]), tuple(layer_t[i]))}
        for name, _s in shares[i][1:]:
            run = runs[z].get(name)
            if run is None:  # the partition is in the sections of the element's rows but not at its owning station
                walls = {}
                break
            walls[name] = (run.thickness, run.eccentricity_m, tuple(run.layers), tuple(run.layer_thicknesses_m))
        if not walls:
            continue
        if any(len(wall[2]) != len(wall[3]) for wall in walls.values()):
            # a wall whose layers are not one thickness each (the trailing-edge closure's bonded
            # skins) cannot be stacked with another: the element keeps its own wall, whole
            unshared.append((i, 1.0 - float(shares[i][0][1])))
            shares[i] = (shares[i][0][:1] + (1.0,),)
            continue
        thickness[i], eccentricity[i], layers[i], layer_t[i] = shared_wall(shares[i], walls)
    if unshared:
        from implicit_geometry_kernel.provenance import emit_event

        worst = max(unshared, key=lambda item: item[1])
        emit_event("fallback", "mesh.shell.partition_shares",
                   "elements that cover a second partition keep their own wall, whole: a wall there has layers "
                   "that are not one thickness each (the trailing-edge closure)",
                   elements=len(unshared), largest_share=worst[1], partition=mesh.partition[worst[0]])
    return replace(mesh, thickness=thickness, eccentricity=eccentricity, layers=tuple(layers),
                   layer_thicknesses=tuple(layer_t), partition_shares=tuple(shares))


__all__ = ["partition_shares", "shared_wall", "with_shared_walls"]
