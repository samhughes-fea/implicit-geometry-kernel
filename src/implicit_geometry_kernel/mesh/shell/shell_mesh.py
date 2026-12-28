"""The blade's conforming shell mesh: quads on the skin and webs, polygons on ribs and the tip.

:func:`shell_mesh` is the kernel's mesh product. It is the (t, z) partition
mesher (:func:`~implicit_geometry_kernel.mesh.shell.partition_mesh.partition_mesh`,
decision 0015) sized by an edge length ``h``. Skin and web mid-surfaces are
all-quad patches between span stations; each interior rib and the tip closure
is a polygon mesh whose boundary nodes are indices into that sheet. Every
element carries the partition it lies on and that partition's shell data from
the cut (:class:`~implicit_geometry_kernel.blade.shell_graph.ShellRun`): mesh
thickness, layer names and thicknesses, and the cap eccentricity. Nodes stay on
the skin mid-surface; a consumer applies the eccentricity in its constitutive
law.

The ruled-strip mesher that ran for a mesh sized by ``n_span``, ``h_over_c``,
``region_h`` or ``refine``, by no size, or for ``method="ruled"`` was
deprecated in 0.9.7 and removed in 0.9.9.
"""
from __future__ import annotations

from typing import Any, Sequence

from implicit_geometry_kernel.mesh.shell.orient import orient_shell_elements
from implicit_geometry_kernel.mesh.shell.stations import TIP_H_OVER_C, mesh_stations
from implicit_geometry_kernel.mesh.shell.types import MeshRecipe, ShellMesh

__all__ = [
    "SURFACES",
    "TIP_H_OVER_C",
    "MeshRecipe",
    "column_shell_mesh",
    "ShellMesh",
    "mesh_stations",
    "orient_shell_elements",
    "shell_mesh",
]

SURFACES = ("skin", "web", "rib", "tip_closure", "stringer", "trailing_edge_bond")


def shell_mesh(geo, *, h: float, zs: Sequence[float] | None = None,
               polygon_size: float | None = None, sub_partitions: Sequence[Any] = (),
               strict: bool = False, junction_refine: float | None = None,
               section_curve: str = "polyline", section_rtol: float = 1e-3,
               section_sampling: str = "raise", method: str = "partition",
               workers: int | None = None, transitions: str = "quad") -> ShellMesh:
    """The blade's conforming shell mesh, sized by the edge length ``h`` (metres).

    This is the partition mesher
    (:func:`~implicit_geometry_kernel.mesh.shell.partition_mesh.partition_mesh`,
    decision 0015). Stations are ``zs`` or :func:`mesh_stations`. Webs and caps
    that start or end along the span sit on persistent mesh lines (decision
    0018). ``polygon_size`` is the rib and tip polygon spacing (default
    ``h``). ``sub_partitions`` add band lines for
    stepped properties (decision 0016).

    ``junction_refine`` refines the skin and web at every web foot, sized by
    the joint angle. ``section_curve="spline"`` puts the station nodes on smooth
    section curves, with web feet where the curves meet (opt in;
    ``section_rtol`` and ``section_sampling`` set its leave-one-out check).

    ``strict=True`` checks the finished mesh against the hard invariants of
    :func:`~implicit_geometry_kernel.mesh.shell.invariants.check_shell_mesh`
    and :func:`~implicit_geometry_kernel.mesh.shell.invariants.check_junctions`,
    and raises :class:`~implicit_geometry_kernel.mesh.shell.invariants.ShellMeshInvariantError`
    on any violation.

    ``method`` is ``"partition"``; ``"auto"`` is accepted as the same mesher.

    ``workers`` builds the station cuts in that many processes (``-1``: every
    core; default: here, one at a time). The mesh is identical for any count.
    Workers start with ``spawn``, so a script that sets it needs an
    ``if __name__ == "__main__":`` guard.

    .. versionchanged:: 0.9.9
        ``h`` is required, ``method="ruled"`` is refused, and ``n_span``,
        ``h_over_c``, ``n_chord``, ``region_h`` and ``refine`` are gone with the
        ruled-strip mesher (deprecated in 0.9.7).

    Where the partition mesher cannot mesh the blade it raises
    ``implicit_geometry_kernel.mesh.shell.partition_mesh.PartitionMeshError``.

    Parameters
    ----------
    geo : BladeGeometry
        The blade.
    h : float
        Target edge length in metres (required).
    zs : collections.abc.Sequence of float, optional
        Mesh stations; default :func:`mesh_stations` with ``h``.
    polygon_size : float, optional
        Triangle spacing on ribs and the tip closure (default ``h``).
    sub_partitions : collections.abc.Sequence, optional
        ``SubPartition`` bands or ``LayerExtent`` windows whose edges get mesh lines.
    strict : bool, optional
        Check the hard invariants and raise on a violation (default False).
    junction_refine : float, optional
        Edge at each web foot as a fraction of ``h`` at a right-angle joint, in ``(0,
        1]``; default no refinement.
    section_curve : str, optional
        ``"polyline"`` (default) or ``"spline"``.
    section_rtol : float, optional
        Leave-one-out tolerance of the spline sections, a fraction of the section's
        extent (default 1e-3).
    section_sampling : str, optional
        ``"raise"`` (default) or ``"flag"`` when that check fails.
    method : str, optional
        ``"partition"`` (default) or ``"auto"``, the same mesher.
    workers : int, optional
        Processes that build the station cuts: ``None`` or ``1`` (default) one at a
        time, ``-1`` every core. The mesh is identical for any count.
    transitions : str, optional
        ``"quad"`` (default): a column count changes by two between rows, in quads.
        ``"pentagon"``: it changes by one, in one five-sided skin or web element
        per change (a five-node entry of ``elements``, no node inside the bay).

    Returns
    -------
    ShellMesh
        The mesh, with node hosts and arc positions set.

    Raises
    ------
    ValueError
        If ``method`` is not ``"partition"`` or ``"auto"``.
    """
    if method not in ("partition", "auto"):
        raise ValueError(
            f'method must be "partition" (or "auto"), got {method!r}; '
            "the ruled-strip mesher was removed in 0.9.9"
        )
    if h is None:
        raise TypeError("shell_mesh() needs h, the edge length in metres")
    return column_shell_mesh(geo, h=float(h), zs=zs, polygon_size=polygon_size, sub_partitions=sub_partitions,
                             strict=strict, junction_refine=junction_refine, section_curve=section_curve,
                             section_rtol=section_rtol, section_sampling=section_sampling, workers=workers,
                             counts="width", transitions=transitions)


def column_shell_mesh(geo, *, h: float, zs: Sequence[float] | None = None,
                      polygon_size: float | None = None, sub_partitions: Sequence[Any] = (),
                      strict: bool = False, junction_refine: float | None = None,
                      section_curve: str = "polyline", section_rtol: float = 1e-3,
                      section_sampling: str = "raise", workers: int | None = None,
                      counts: str = "span", transitions: str = "quad") -> ShellMesh:
    """:func:`shell_mesh` with the choice of how column counts run along the span.

    ``counts="span"`` (the default here) gives every station the same columns:
    each segment between two mesh lines keeps one count, the largest any
    station needs. That is the mesh the layered solid mesher builds on, since
    it carries the shell's columns through the wall. ``counts="width"`` is
    :func:`shell_mesh` itself (decision 0052, rule 2). ``counts="solve"`` is
    ``"width"`` with each segment's counts along the span chosen together, as
    the run of least cost (plan row SS7). The other arguments are
    :func:`shell_mesh`'s.
    """
    from implicit_geometry_kernel.mesh.shell.partition_mesh import partition_mesh

    from dataclasses import replace

    from implicit_geometry_kernel.blade.loft.parallel_cuts import ParallelCuts
    from implicit_geometry_kernel.mesh.shell.fields import face_coordinates, node_parameters
    from implicit_geometry_kernel.mesh.shell.partition_shares import with_shared_walls
    from implicit_geometry_kernel.provenance import _with_summary, blade_events, capture_events, collect_provenance

    # One pool for the whole call: the node parameters and the strict gate read
    # the same station graphs the mesher prefetched.
    with ParallelCuts(geo, workers):
        with capture_events() as events:
            built = partition_mesh(geo, h=float(h), zs=zs, sub_partitions=sub_partitions, polygon_size=polygon_size,
                                   junction_refine=junction_refine, section_curve=section_curve,
                                   section_rtol=section_rtol, section_sampling=section_sampling, counts=counts,
                                   transitions=transitions)
            host, arc = node_parameters(built, geo)
            faces = face_coordinates(built, host)
        record = collect_provenance("shell_mesh", inputs_digest=built.geometry_digest or None,
                                    events=blade_events(geo) + _with_summary(events),
                                    details={"sub_partitions": bool(sub_partitions), "strict": bool(strict)})
        built = replace(built, node_host=host, node_arc=arc, node_face=faces, build=record)
        built = with_shared_walls(built, geo)
        if sub_partitions:
            from implicit_geometry_kernel.mesh.shell.span_walls import with_span_shared_walls

            built = with_span_shared_walls(built, geo, sub_partitions)
        if strict:
            from implicit_geometry_kernel.mesh.shell.invariants import assert_shell_mesh

            return assert_shell_mesh(built, geo=geo)
        return built
