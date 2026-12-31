"""Host widths and metric band edges (decision 0031).

:func:`host_width` is the arc length in metres of one shell-graph run (a loop
partition, a web or a stringer) at span stations: the width of the wall a band
or layer lies on. A caller that staggers plies across a wall reads it to keep
each ply a minimum width or to tighten the stagger where the wall narrows.

:func:`resolve_insets` turns the :class:`~implicit_geometry_kernel.structure.Inset`
ends of bands and layer extents, given in metres, into ``t`` laws of ``z``
through the host's width at given stations. The partition mesher and the
assignment functions call it with the mesh's own stations, so a metric edge is
exact at every station and linear between them, as the mesh is.
"""

from __future__ import annotations

from dataclasses import replace
from typing import Any, Callable, Iterable, Sequence

import numpy as np
from numpy.typing import ArrayLike

from implicit_geometry_kernel.structure import resolve_t_range
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES


def _run_length(points: np.ndarray) -> float:
    p = np.asarray(points, float)[:, :2]
    return float(np.sum(np.linalg.norm(np.diff(p, axis=0), axis=1))) if len(p) > 1 else 0.0


def _graph_lengths(graph) -> dict:
    runs = (*graph.loop, *graph.webs, *getattr(graph, "branches", ()))
    return {r.name: _run_length(r.points) for r in runs}


def host_width(geo, host: str, z: ArrayLike) -> np.ndarray:
    """Arc length in metres of the shell-graph run ``host`` at each span ``z``.

    ``host`` is a loop partition (a skin panel or a cap), a web or a stringer,
    named as on ``geo.section_at(z).shell_graph()``. NaN where the section has
    no run of that name (a web outside its span window, a cap that has ended).
    The width is measured along the run's mid-line polyline, the same line the
    normalised arc length ``t`` of a band is taken on.

    Parameters
    ----------
    geo : BladeGeometry
        The blade.
    host : str
        Run name.
    z : array_like
        Span positions in metres.

    Returns
    -------
    numpy.ndarray
        Width per ``z``, NaN where the run is absent.
    """
    zz = np.atleast_1d(np.asarray(z, float))
    out = np.full(zz.shape, np.nan)
    for i, zi in np.ndenumerate(zz):
        out[i] = _graph_lengths(geo.section_at(float(zi)).shell_graph()).get(host, np.nan)
    return out if np.ndim(z) else out.reshape(())


def resolve_insets(bands: Iterable[Any], geo, zs: Sequence[float], *, graphs: Sequence[Any] | None = None) -> tuple:
    """``bands`` with every :class:`~implicit_geometry_kernel.structure.Inset` end resolved at ``zs``.

    Each band or layer extent with a metric end is replaced by a copy whose end
    is a :class:`~implicit_geometry_kernel.structure.TableLaw` of ``z`` through
    the host's width (:func:`host_width`) at the stations of ``zs`` inside the
    band's span window, plus the window's ends; other bands are returned as
    they are. ``graphs``, the shell graphs at ``zs`` if the caller has them,
    saves cutting the sections again.

    Raises
    ------
    ValueError
        If a band's host is absent at every station it would be resolved at.
    """
    bands = tuple(bands)
    if not any(getattr(b, "has_insets", False) for b in bands):
        return bands
    z_all = [float(z) for z in zs]
    lengths: dict = {}  # z -> {host: length}
    if graphs is not None:
        for z, g in zip(z_all, graphs):
            lengths[round(z, 9)] = _graph_lengths(g)

    def at(z: float) -> dict:
        key = round(float(z), 9)
        if key not in lengths:
            lengths[key] = _graph_lengths(geo.section_at(float(z)).shell_graph())
        return lengths[key]

    out = []
    for b in bands:
        if not getattr(b, "has_insets", False):
            out.append(b)
            continue
        if b.z_range is not None:
            z0, z1 = b.z_range
            ends = [z for z in (z0, z1) if min(z_all) - 1e-9 <= z <= max(z_all) + 1e-9]
            zb = sorted({round(z, 9): z for z in [*ends, *(z for z in z_all if z0 < z < z1)]}.values())
        else:
            zb = z_all
        ln = [at(z).get(b.host, np.nan) for z in zb]
        try:
            out.append(replace(b, t_range=resolve_t_range(b.t_range, zb, ln)))
        except ValueError as exc:
            raise ValueError(f"{b.name!r}: host {b.host!r} is absent where its inset is resolved") from exc
    return tuple(out)




# A region in pieces (R9.43). A web's foot that falls inside a spar cap splits the cap's
# partition into pieces named ``<region>:<piece>`` at the stations where it does; a skin is
# in pieces between its caps and webs at every station. A layer extent hosted on the
# region's own name covers the pieces, its ``t`` running over them in turn by arc length.

def region_of(name: str) -> str:
    """The region a partition is a piece of: ``spar_cap_suction_surface`` for ``spar_cap_suction_surface:bay_0``."""
    return name.split(":", 1)[0]


def _length(points: Any) -> float:
    p = np.asarray(points, float)[:, :2]
    return float(np.sum(np.linalg.norm(np.diff(p, axis=0), axis=1)))


def piece_map(runs: Sequence[Any], piece: str) -> tuple[float, float] | None:
    """``(a, b)`` with ``t_region = a + b * t_piece`` for ``piece`` among ``runs``, or ``None`` if it is not there.

    ``runs`` are one section's partitions (name and points). The pieces of the
    region are put in the order their points run on from one another: each
    piece follows the one whose last point is nearest its first. The region's
    ``t`` is the arc length over the pieces in that order, as a share of their
    summed length; what lies between two pieces (a cap between two skin
    panels) has no ``t`` on the region.
    """
    region = region_of(piece)
    pieces = [r for r in runs if region_of(r.name) == region and r.name != region]
    if not any(r.name == piece for r in pieces):
        return None
    ends = {r.name: (np.asarray(r.points, float)[0, :2], np.asarray(r.points, float)[-1, :2]) for r in pieces}
    # The first piece is the one no other piece runs into: its first point is farthest from every last point.
    def gap_before(r: Any) -> float:
        return min((float(np.linalg.norm(ends[r.name][0] - ends[o.name][1])) for o in pieces if o is not r), default=0.0)

    order = [max(pieces, key=gap_before)]
    rest = [r for r in pieces if r is not order[0]]
    while rest:
        tail = ends[order[-1].name][1]
        nxt = min(rest, key=lambda r: float(np.linalg.norm(ends[r.name][0] - tail)))
        order.append(nxt)
        rest.remove(nxt)
    lengths = [_length(r.points) for r in order]
    total = sum(lengths)
    if not total > 0.0:
        return None
    at = [r.name for r in order].index(piece)
    return sum(lengths[:at]) / total, lengths[at] / total


def extents_on(by_host: dict, runs: Sequence[Any], name: str) -> list[tuple[Any, float, float]]:
    """The extents that reach partition ``name``, each with ``(a, b)``: its own ``t`` is ``a + b * t`` of the partition.

    The extents hosted on ``name`` itself come first (``a = 0``, ``b = 1``),
    then those hosted on the region ``name`` is a piece of, mapped by
    ``piece_map``. A layer given on the piece itself stands for that layer
    there, so the region's extent of the same layer is left out. Both groups
    keep the order ``by_host`` has them in.
    """
    own = list(by_host.get(name, ()))
    out = [(e, 0.0, 1.0) for e in own]
    region = region_of(name)
    if region != name and region in by_host:
        ab = piece_map(runs, name)
        if ab is not None:
            given = {e.layer for e in own}
            out += [(e, ab[0], ab[1]) for e in by_host[region] if e.layer not in given]
    return out


def check_rule_on_piece(extent: Any, piece: str) -> None:
    """Raise if ``extent``, hosted on a region, has a fibre rule that cannot be read on the region's ``piece``.

    A rule that follows paths on its host (``geodesic_from``) needs one run of
    the host at every station it crosses; where the region is in pieces there
    is none, and a path is not carried from one piece to the next. A rule that
    needs only the place's own frame (``along_direction``) is read on a piece
    as anywhere.
    """
    if getattr(getattr(extent, "fibre", None), "kind", None) == "geodesic_from":
        raise ValueError(
            f"layer extent {extent.name!r} has a geodesic fibre rule on {extent.host!r}, which is in pieces "
            f"({piece!r}) where the layer reaches: its tows are not carried across the pieces. "
            f"Host the extent on one piece, or end its window where the region splits.")


def extents_at(extents: Sequence[Any], z: float, beyond: Callable[[], frozenset[str]] | None = None) -> list[Any]:
    """The ``extents`` whose span window holds ``z``, before any inset is resolved (#288).

    A window holds its start and not its end, so a cut where layers meet or stop has the
    layers just outboard of it: those of the blade's own wall at a step, and of the shell
    mesh's row there (BG-273, BG-336; R9 section 3.27). A layer that ends where its wall does, at the
    tip or at the end of a web or a cap, keeps its end: nothing is outboard of it.

    An extent whose window misses ``z`` is left out first: resolving its ``Inset`` ends at ``z``
    would ask for a host length where the extent does not reach.

    Parameters
    ----------
    extents : collections.abc.Sequence of LayerExtent
        The extents.
    z : float
        Span position in metres.
    beyond : callable, optional
        Gives the partitions with a wall just outboard of ``z`` (a cut's ``_beyond``); asked
        only where an extent ends at ``z``. An extent on any other host keeps the end of its
        window. Without it every wall goes on.

    Returns
    -------
    list of LayerExtent
        The extents at ``z``, in their order.
    """
    tol = DEFAULT_TOLERANCES.coincident
    here = [e for e in extents if e.z_range is None or e.z_range[0] - tol <= z <= e.z_range[1] + tol]
    ending = [e for e in here if e.z_range is not None and z >= e.z_range[1] - tol]
    if not ending:
        return here
    names = None if beyond is None else beyond()
    begun = {e.host for e in here if e.z_range is not None and z <= e.z_range[0] + tol}

    def stays(host: str) -> bool:
        """Whether the wall of ``host`` ends at ``z``, with no layer of its region beginning over it."""
        if names is None or host in names or any(name.split(":", 1)[0] == host for name in names):
            return False
        return host.split(":", 1)[0] not in begun

    gone = {id(e) for e in ending if not stays(str(e.host))}
    return [e for e in here if id(e) not in gone]


__all__ = ["check_rule_on_piece", "extents_at", "extents_on", "host_width", "piece_map", "region_of", "resolve_insets"]
