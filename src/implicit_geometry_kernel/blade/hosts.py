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
from typing import Any, Iterable, Sequence

import numpy as np
from numpy.typing import ArrayLike

from implicit_geometry_kernel.structure.subpartition import resolve_t_range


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


__all__ = ["host_width", "resolve_insets"]
