"""Layer extents on a section cut: the layer keys and thicknesses of each wall segment (decision 0028).

:func:`~implicit_geometry_kernel.mesh.assign_layer_extents` reports, for each shell
element, the ordered layer keys and thicknesses of the extents that cover it.
:func:`cut_layer_assignment` reports the same for each segment of a cut's
mid-surface (:meth:`SectionCut.mid_surface`), so a section model can bind each
wall segment to its laminate from the same extents the mesh used.

A segment lies on one shell-graph run of its own section: a web segment on the
nearest web run, a skin segment (a cap merged into its skin included) on the
nearest loop run. Its ``t`` interval on that run is the projection of its two
ends. Each extent on that run covers the share of the interval its window
overlaps at the cut's ``z``, and the segment carries the layer's thickness at the
segment's middle times that share: a segment's areal mass then matches a cut
split at every extent edge. Section segments follow the aerofoil points, not the
extents' edges, so ``straddles`` marks a segment that an ``mesh_lines="all"``
edge falls inside.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.blade.hosts import resolve_insets
from implicit_geometry_kernel.blade.skeleton import run_t

#: Share below which an extent is taken not to reach a segment.
_MIN_SHARE = 1e-9


@dataclass(frozen=True)
class CutLayerAssignment:
    """Per-segment laminate keys of a cut after placing layer extents.

    Attributes
    ----------
    z:
        Span position of the cut, metres.
    hosts:
        Per segment of ``cut.mid_surface().segments``, the shell-graph run it lies on.
    layers, layer_thicknesses:
        Per segment, the keys and thicknesses (m) of the extents that reach it,
        innermost first; empty where none does. A layer the segment carries in
        part has its thickness times its share.
    layer_shares:
        Per segment, aligned with ``layers``: the share of the segment's ``t``
        interval each layer covers.
    covered:
        True where at least one extent reaches the segment.
    straddles:
        True where the ``t`` edge of an extent with ``mesh_lines="all"`` falls
        strictly inside the segment.
    """

    z: float
    hosts: tuple[str, ...]
    layers: tuple[tuple[str, ...], ...]
    layer_thicknesses: tuple[tuple[float, ...], ...]
    layer_shares: tuple[tuple[float, ...], ...]
    covered: np.ndarray
    straddles: np.ndarray

    def thickness(self) -> np.ndarray:
        """Per segment, the sum of its layer thicknesses (0 where uncovered)."""
        return np.array([float(sum(t)) for t in self.layer_thicknesses])

    def intervals(self, cut: Any) -> tuple[np.ndarray, ...]:
        """Per segment, its layers as intervals ``(n0, n1)`` of ``n`` through the wall (decision 0036).

        ``n`` is along the segment's laminate normal from the mid-surface
        (``cut.mid_surface()``: out of the section on skins). As on the mesh
        (:func:`~implicit_geometry_kernel.mesh.layer_intervals`), a skin
        segment's stack ends on the outer mould line, ``n = +g / 2`` with ``g``
        the gauge of the skin run it lies on, and a web stack is centred.
        ``(k, 2)`` per segment, innermost first; ``(0, 2)`` where uncovered.
        """
        mid = cut.mid_surface()
        graph = cut.shell_graph()
        gauge = {r.name: float(r.thickness) for r in (*graph.loop, *graph.webs)}
        out = []
        for seg, host, lt in zip(mid.segments, self.hosts, self.layer_thicknesses):
            stack = np.asarray(lt, float).reshape(-1)
            total = float(stack.sum())
            top = 0.5 * gauge.get(host, total) if seg.kind == "skin" else 0.5 * total
            edges = top - total + np.concatenate([[0.0], np.cumsum(stack)])
            out.append(np.column_stack([edges[:-1], edges[1:]]))
        return tuple(out)


def _project_t(points: np.ndarray, xy: np.ndarray) -> tuple[float, float]:
    """``(t, distance)`` of the nearest point on a polyline to ``xy``."""
    pts = np.asarray(points, float)[:, :2]
    if len(pts) < 2:
        return 0.0, float("inf")
    tt = run_t(pts)
    a, b = pts[:-1], pts[1:]
    ab = b - a
    denom = np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-300)
    w = np.clip(np.einsum("ij,ij->i", xy[None, :] - a, ab) / denom, 0.0, 1.0)
    foot = a + w[:, None] * ab
    d = np.linalg.norm(foot - xy[None, :], axis=1)
    k = int(np.argmin(d))
    return float(tt[k] + w[k] * (tt[k + 1] - tt[k])), float(d[k])


def cut_layer_assignment(cut: Any, geo: Any, extents: Sequence[Any]) -> CutLayerAssignment:
    """Layer keys and thicknesses of each mid-surface segment of ``cut`` from ``extents``.

    Parameters
    ----------
    cut:
        ``geo.section_at(z)``.
    geo:
        The blade the extents are placed on.
    extents:
        :class:`~implicit_geometry_kernel.structure.LayerExtent` layers, as
        passed to :func:`~implicit_geometry_kernel.mesh.assign_layer_extents`.
        Metric :class:`~implicit_geometry_kernel.structure.Inset` ends are
        resolved at the cut's ``z``.

    Raises
    ------
    ValueError
        A layer thickness is negative.

    Examples
    --------
    >>> from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
    >>> from implicit_geometry_kernel.structure import LayerExtent
    >>> geo = BladeGeometry([Station(0.0, 1.0, Airfoil.naca4("2418"), pitch_axis=0.3),
    ...                      Station(4.0, 0.8, Airfoil.naca4("2418"), pitch_axis=0.3)],
    ...                     "0A-LC-0R", 0.004, pitch_axis=0.3)
    >>> hosts = {r.name for r in geo.section_at(2.0).shell_graph().loop}
    >>> shell = [LayerExtent(f"shell@{h}", h, (0.0, 1.0), 0.004, layer="shell") for h in hosts]
    >>> a = cut_layer_assignment(geo.section_at(2.0), geo, shell)
    >>> bool(a.covered.all()), round(float(a.thickness().max()), 6)
    (True, 0.004)
    """
    z = float(cut.z)
    extents = [e for e in resolve_insets(extents, geo, (z,))
               if e.z_range is None or e.z_range[0] - 1e-12 <= z <= e.z_range[1] + 1e-12]
    order = sorted(range(len(extents)), key=lambda k: (extents[k].position, k))
    by_host: dict[str, list[Any]] = {}
    for k in order:
        by_host.setdefault(extents[k].host, []).append(extents[k])
    graph = geo.section_at(z).shell_graph()
    loop = [r for r in graph.loop if len(r.points) >= 2]
    webs = [r for r in graph.webs if len(r.points) >= 2]
    mid = cut.mid_surface()
    P = np.asarray(mid.points, float)[:, :2]
    hosts: list[str] = []
    layers: list[tuple[str, ...]] = []
    thick: list[tuple[float, ...]] = []
    shares: list[tuple[float, ...]] = []
    covered = np.zeros(len(mid.segments), bool)
    straddles = np.zeros(len(mid.segments), bool)
    for i, seg in enumerate(mid.segments):
        a, b = P[seg.start], P[seg.end]
        runs = webs if seg.kind == "web" else loop
        best, best_d, best_t = "", float("inf"), (0.0, 0.0)
        for run in runs:
            pts = np.asarray(run.points, float)
            tm, d = _project_t(pts, 0.5 * (a + b))
            if d < best_d:
                ta, _ = _project_t(pts, a)
                tb, _ = _project_t(pts, b)
                best, best_d, best_t = run.name, d, (min(ta, tb), max(ta, tb))
        hosts.append(best)
        t0, t1 = best_t
        tm = 0.5 * (t0 + t1)
        keys, ts, ss = [], [], []
        for e in by_host.get(best, ()):
            w0, w1 = (float(v) for v in e.t_window(z))
            if t1 > t0:
                share = max(0.0, min(t1, w1) - max(t0, w0)) / (t1 - t0)
            else:
                share = float(w0 <= tm <= w1)
            if share <= _MIN_SHARE:
                continue
            tq = min(max(tm, w0), w1)
            th = float(e.thickness_at(tq, z))
            if th < 0.0:
                raise ValueError(f"layer extent {e.name!r} has a negative thickness")
            keys.append(e.layer)
            ts.append(th * share)
            ss.append(share)
            if getattr(e, "mesh_lines", "all") == "all" and (t0 < w0 < t1 or t0 < w1 < t1):
                straddles[i] = True
        layers.append(tuple(keys))
        thick.append(tuple(ts))
        shares.append(tuple(ss))
        covered[i] = bool(keys)
    return CutLayerAssignment(z, tuple(hosts), tuple(layers), tuple(thick), tuple(shares), covered, straddles)


__all__ = ["CutLayerAssignment", "cut_layer_assignment"]
