"""Layer extents on a section cut: the layer keys and thicknesses of each wall segment (decision 0028).

:func:`~implicit_geometry_kernel.mesh.assign_layer_extents` reports, for each shell
element, the ordered layer keys and thicknesses of the extents that cover it.
:meth:`SectionJet.layer_assignment <implicit_geometry_kernel.blade.SectionJet.layer_assignment>` reports the same for each segment of a section's
mid-surface, so a section model can bind each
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

Where an extent carries a fibre rule, the segment or point also reports the layer's
fibre angle, from the evaluator the shell mesh uses
(:func:`~implicit_geometry_kernel.blade.fibre_rule_angles`, decision 0051).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL
from implicit_geometry_kernel._numeric import segment_param

from implicit_geometry_kernel.blade.hosts import _run_length, check_rule_on_piece, extents_on, resolve_insets
from implicit_geometry_kernel.blade.skeleton import run_point_at, run_t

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
    layer_angles:
        Per segment, aligned with ``layers``: the fibre angle (rad) each layer's rule
        gives, NaN for a layer whose extent has no rule. Empty when no extent has a rule.
        As on the mesh (:attr:`~implicit_geometry_kernel.mesh.ShellMesh.layer_angles`),
        it is counter-clockwise about the wall's normal ``e3`` (out of the section on the
        skin, towards the trailing edge on webs, which is the segment's own normal) from
        ``e1``, the reference axis tangent projected onto the wall, in ``(-pi/2, pi/2]``.
    """

    z: float
    hosts: tuple[str, ...]
    layers: tuple[tuple[str, ...], ...]
    layer_thicknesses: tuple[tuple[float, ...], ...]
    layer_shares: tuple[tuple[float, ...], ...]
    covered: np.ndarray
    straddles: np.ndarray
    layer_angles: tuple[tuple[float, ...], ...] = ()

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
    w = segment_param(np.einsum("ij,ij->i", xy[None, :] - a, ab), np.einsum("ij,ij->i", ab, ab))
    foot = a + w[:, None] * ab
    d = np.linalg.norm(foot - xy[None, :], axis=1)
    k = int(np.argmin(d))
    return float(tt[k] + w[k] * (tt[k + 1] - tt[k])), float(d[k])


def _interval_share(t0: float, t1: float, w0: float, w1: float) -> float:
    """The share of ``[t0, t1]`` that the window ``[w0, w1]`` covers."""
    if t1 > t0:
        return max(0.0, min(t1, w1) - max(t0, w0)) / (t1 - t0)
    return float(w0 <= 0.5 * (t0 + t1) <= w1)


def _segment_extents(cut: Any, geo: Any, extents: Sequence[Any]) -> list[tuple[str, float, list[tuple[Any, float, float]]]]:
    """``(run, length, [(extent, t0, t1), ...])`` of each segment of ``cut.mid_surface()``.

    The run is the one the segment lies on, the length the segment's along it (m), the extents those on it, innermost first, each
    with the segment's interval in its own host's ``t``: a layer hosted on a region reaches
    the region's pieces, and its ``t`` is the region's (R9.43).
    """
    by_host: dict[str, list[Any]] = {}
    for k in sorted(range(len(extents)), key=lambda k: (extents[k].position, k)):
        by_host.setdefault(extents[k].host, []).append(extents[k])
    graph = geo.section_at(float(cut.z)).shell_graph()
    loop = [r for r in graph.loop if len(r.points) >= 2]
    webs = [r for r in graph.webs if len(r.points) >= 2]
    mid = cut.mid_surface()
    P = np.asarray(mid.points, float)[:, :2]
    out = []
    for seg in mid.segments:
        a, b = P[seg.start], P[seg.end]
        best, best_d, best_t, length = "", float("inf"), (0.0, 0.0), 0.0
        for run in webs if seg.kind == "web" else loop:
            pts = np.asarray(run.points, float)
            _, d = _project_t(pts, 0.5 * (a + b))
            if d < best_d:
                ta, _ = _project_t(pts, a)
                tb, _ = _project_t(pts, b)
                best, best_d, best_t = run.name, d, (min(ta, tb), max(ta, tb))
                length = abs(tb - ta) * _run_length(pts)
        on = sorted(extents_on(by_host, (*loop, *webs), best), key=lambda item: item[0].position)
        out.append((best, length, [(e, at + by * best_t[0], at + by * best_t[1]) for e, at, by in on]))
    return out


def _at(extents: Sequence[Any], z: float) -> list[Any]:
    """The extents whose span window holds ``z``, before any inset is resolved (#288).

    An extent whose window misses ``z`` is left out first: resolving its ``Inset``
    ends at ``z`` would ask for a host length where the extent does not reach.
    """
    return [e for e in extents if e.z_range is None or e.z_range[0] - _TOL.coincident <= z <= e.z_range[1] + _TOL.coincident]


class _Angles:
    """The places on a cut where layers with a fibre rule ask for their angle (decision 0051)."""

    def __init__(self, geo: Any, field: Any, z: float, extents: Sequence[Any]) -> None:
        self.geo, self.field, self.z = geo, field, z
        self.asked = any(getattr(e, "fibre", None) is not None for e in extents)
        self._jobs: dict[str, tuple[Any, list[tuple[int, int, float, np.ndarray]]]] = {}

    def ask(self, extent: Any, place: int, layer: int, t: float, normal: np.ndarray) -> None:
        """The angle of layer number ``layer`` of ``place``, at ``t`` of its host with in-plane ``normal``."""
        if getattr(extent, "fibre", None) is not None:
            self._jobs.setdefault(extent.name, (extent, []))[1].append((place, layer, t, normal))

    def answer(self, layers: Sequence[Sequence[str]], what: str) -> tuple[tuple[float, ...], ...]:
        if not self.asked:
            return ()
        out = [[float("nan")] * len(keys) for keys in layers]
        if self._jobs:
            from implicit_geometry_kernel.blade.field import BladeField
            from implicit_geometry_kernel.blade.fibre_rules import fibre_rule_angles

            field = self.field if self.field is not None else BladeField(self.geo)
            for extent, places in self._jobs.values():
                t = np.array([p[2] for p in places])
                frame = field.reference_frame(extent.host, t, self.z)
                # E's e3 is the wall's laminate normal: turn the frame about e1 where x_t x x_z runs against it
                sense = np.sign(np.einsum("ij,ij->i", frame[:, 2, :2], np.array([p[3] for p in places])))
                a = fibre_rule_angles(self.geo, extent, t, np.full(t.size, self.z), frame[:, 0],
                                      sense[:, None] * frame[:, 2], field.run_stations(extent.host, self.z),
                                      what, [p[0] for p in places])
                for (place, layer, _, _), v in zip(places, a):
                    out[place][layer] = float(v)
        return tuple(tuple(a) for a in out)


@dataclass(frozen=True)
class LayerShareRate:
    """How fast one layer's share of one segment or element changes with one of its edges.

    One entry per segment (or shell element), layer extent and edge whose share changes,
    from ``SectionJet.layer_share_rates`` on a section cut and ``mesh.layer_share_rates``
    on a shell mesh. A rate is per metre the edge moves along its host towards ``+t``, with
    the host, the other edge and the segments or the mesh held.

    The rates are those of the *covered* share, (R9.38) on the mesh, before any rounding.
    ``assign_layer_extents`` rounds a share within 1 % of none or all where a layer's edge
    stands on a mesh line near it and on the pieces of a region, and gives a whole layer or none for the other extents
    with ``mesh_lines="all"``; :attr:`rounded` says where the reported share is not the
    covered one.

    Attributes
    ----------
    host:
        The extent's host: a shell-graph run, or a region whose pieces the item lies on (R9.43).
    item:
        The segment of ``cut.mid_surface().segments``, or the element of the mesh.
    extent:
        The layer extent's name.
    layer:
        Its layer key.
    index:
        The place in the report's ``layers[item]`` of the entry the extent's share is in;
        ``None`` where there is none, as the edge only borders the item. A mesh adds up the
        extents of one layer key in an element, a cut lists each.
    edge:
        ``"start"`` or ``"end"``: the edge that moves, ``t_range[0]`` or ``t_range[1]``.
    z:
        The rows the edge is moved at: the cut's ``z``, or the two span rows of the
        element, root side first, held inside the layer's span window where an end of it cuts
        the element (R9.45). On an element the edge is linear in ``z`` between them,
        so a motion of ``d0`` and ``d1`` changes the share by ``rate[0] d0 + rate[1] d1``.
    backward, forward:
        Per row, the rate (1/m) for an edge that moves towards ``-t`` and ``+t``. They
        differ only where :attr:`on_boundary` is true. Both are changes per metre *along*
        ``+t``: an end edge has no negative rate and a start edge no positive one. Past the
        end of the host there is nothing to cover, so the outward one is 0 there.
    on_boundary:
        True where the edge runs along a boundary of the item, where the rate jumps.
    mesh_follows:
        True on a mesh for an extent with ``mesh_lines="all"``, but on the pieces of a
        region it is hosted on, where it has no lines: the mesh is built on its edges, so on a mesh built again the nodes move and the share does not. Use either
        these rates or the motion of the nodes, never both. False on a cut.
    rounded:
        True where the reported share was rounded to none or all (of the part of the
        element on the extent's host) and the covered share is another
        value. ``backward`` and ``forward`` are the unrounded rates there too. So an item the
        layer has not reached (:attr:`index` ``None``) has a rate of 0 for the way the layer
        retreats, ``forward`` for a start edge and ``backward`` for an end edge, unless this
        is true: then a part of the layer that was rounded to none is in the item, and it can
        retreat.
    """

    host: str
    item: int
    extent: str
    layer: str
    index: int | None
    edge: str
    z: tuple[float, ...]
    backward: tuple[float, ...]
    forward: tuple[float, ...]
    on_boundary: bool
    mesh_follows: bool = False
    rounded: bool = False


def _cut_layer_assignment(cut: Any, geo: Any, extents: Sequence[Any], field: Any = None) -> CutLayerAssignment:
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
    field:
        The blade's :class:`~implicit_geometry_kernel.blade.BladeField`, which fibre rules
        are evaluated on; built when a rule needs one and none is given.

    Raises
    ------
    ValueError
        A layer thickness is negative, or a fibre rule has no answer on a segment its
        extent reaches.
    """
    z = float(cut.z)
    angles = _Angles(geo, field, z, extents)
    extents = resolve_insets(_at(extents, z), geo, (z,))
    mid = cut.mid_surface()
    P = np.asarray(mid.points, float)[:, :2]
    hosts: list[str] = []
    layers: list[tuple[str, ...]] = []
    thick: list[tuple[float, ...]] = []
    shares: list[tuple[float, ...]] = []
    covered = np.zeros(len(mid.segments), bool)
    straddles = np.zeros(len(mid.segments), bool)
    for i, (best, _length, on_segment) in enumerate(_segment_extents(cut, geo, extents)):
        a, b = P[mid.segments[i].start], P[mid.segments[i].end]
        hosts.append(best)
        keys: list[str] = []
        ts, ss = [], []
        for e, t0, t1 in on_segment:
            tm = 0.5 * (t0 + t1)
            w0, w1 = (float(v) for v in e.t_window(z))
            share = _interval_share(t0, t1, w0, w1)
            if share <= _MIN_SHARE:
                continue
            if e.host != best:
                check_rule_on_piece(e, best)
            tq = min(max(tm, w0), w1)
            th = float(e.thickness_at(tq, z))
            if th < 0.0:
                raise ValueError(f"layer extent {e.name!r} has a negative thickness")
            if th <= _TOL.coincident:
                continue  # it fades to nothing here (BG-273)
            angles.ask(e, i, len(keys), tq, np.array([a[1] - b[1], b[0] - a[0]]))
            keys.append(e.layer)
            ts.append(th * share)
            ss.append(share)
            if getattr(e, "mesh_lines", "all") == "all" and (t0 < w0 < t1 or t0 < w1 < t1):
                straddles[i] = True
        layers.append(tuple(keys))
        thick.append(tuple(ts))
        shares.append(tuple(ss))
        covered[i] = bool(keys)
    return CutLayerAssignment(z, tuple(hosts), tuple(layers), tuple(thick), tuple(shares), covered, straddles,
                              angles.answer(layers, "segment"))


def _cut_layer_share_rates(cut: Any, geo: Any, extents: Sequence[Any]) -> tuple[LayerShareRate, ...]:
    """The rate of each segment's layer shares with each layer edge (R9.47).

    ``extents`` as for :func:`_cut_layer_assignment`, whose segments and shares these are.
    """
    z = float(cut.z)
    extents = resolve_insets(_at(extents, z), geo, (z,))
    tol = _TOL.parameter
    out = []
    for i, (_run, length, on_segment) in enumerate(_segment_extents(cut, geo, extents)):
        index = 0
        for e, t0, t1 in on_segment:
            w = tuple(float(v) for v in e.t_window(z))
            reached = _interval_share(t0, t1, *w) > _MIN_SHARE
            for k, edge in enumerate(("start", "end")):
                if t1 - t0 <= tol or length <= 0.0:
                    continue
                # an edge that opens a layer of no width has a rate, one that would turn it over has none
                per_metre = (-1.0, 1.0)[k] / length
                opens, closes = w[1] >= w[0] - tol, w[1] > w[0] + tol
                backward = per_metre if t0 + tol < w[k] <= t1 + tol and (opens, closes)[k] else 0.0
                forward = per_metre if t0 - tol <= w[k] < t1 - tol and (closes, opens)[k] else 0.0
                if backward or forward:
                    out.append(LayerShareRate(e.host, i, e.name, e.layer, index if reached else None, edge, (z,),
                                              (backward,), (forward,), backward != forward))
            index += reached
    return tuple(out)


@dataclass(frozen=True)
class PointLayers:
    """The layers at points along one wall of a cut (decision 0036, per-point report).

    Attributes
    ----------
    z:
        Span position of the cut, metres.
    host:
        The shell-graph run the points lie on (a loop partition or a web).
    t:
        ``(m,)`` the points' normalised arc positions on ``host``.
    layers, layer_thicknesses:
        Per point, the keys and thicknesses (m) of the extents whose window holds
        it, innermost first; empty where none does. No share: a point is in a
        layer or not.
    intervals:
        Per point, ``(k, 2)`` the layers as intervals ``(n0, n1)`` of ``n``, as
        :meth:`CutLayerAssignment.intervals` gives them for a segment: a skin stack
        ends on the outer mould line, a web stack is centred.
    layer_angles:
        Per point, aligned with ``layers``: each layer's fibre angle (rad), as
        :attr:`CutLayerAssignment.layer_angles` gives it for a segment. Empty when no
        extent has a rule.
    """

    z: float
    host: str
    t: np.ndarray
    layers: tuple[tuple[str, ...], ...]
    layer_thicknesses: tuple[tuple[float, ...], ...]
    intervals: tuple[np.ndarray, ...]
    layer_angles: tuple[tuple[float, ...], ...] = ()


def _wall_normals(cut: Any, points: np.ndarray, web: bool) -> np.ndarray:
    """``(n, 2)`` laminate normal of the mid-surface segment nearest each point, webs or skins only."""
    mid = cut.mid_surface()
    P = np.asarray(mid.points, float)[:, :2]
    ends = np.array([(s.start, s.end) for s in mid.segments if (s.kind == "web") == web])
    a, ab = P[ends[:, 0]], P[ends[:, 1]] - P[ends[:, 0]]
    out = np.zeros((len(points), 2))
    for i, x in enumerate(points):
        w = segment_param(np.einsum("ij,ij->i", x - a, ab), np.einsum("ij,ij->i", ab, ab))
        d = ab[int(np.argmin(np.linalg.norm(a + w[:, None] * ab - x, axis=1)))]
        out[i] = -d[1], d[0]
    return out


def point_layers(cut: Any, geo: Any, extents: Sequence[Any], host: str, t: Any, field: Any = None) -> PointLayers:
    """Layer keys, thicknesses and ``n`` intervals at points ``t`` of one wall of ``cut``.

    The per-point counterpart of :meth:`SectionJet.layer_assignment <implicit_geometry_kernel.blade.SectionJet.layer_assignment>`, so a laminate may vary
    within a wall: each extent on ``host`` whose window at the cut's ``z`` holds a point
    reaches it, with its thickness at that point. Where the layers are uniform along a
    segment, the report at any point of it equals the segment's. The layer keys stay
    opaque; binding them to laminates is the ply book's. ``field`` is the blade's
    :class:`~implicit_geometry_kernel.blade.BladeField`, which fibre rules are evaluated
    on; it is built when a rule needs one and none is given.

    Raises
    ------
    KeyError
        ``host`` is not a loop or web run of the cut's shell graph.
    ValueError
        A layer thickness is negative, or a fibre rule has no answer at a point.
    """
    z = float(cut.z)
    angles = _Angles(geo, field, z, extents)
    graph = geo.section_at(z).shell_graph()
    gauge = {r.name: float(r.thickness) for r in (*graph.loop, *graph.webs)}
    if host not in gauge:
        raise KeyError(f"{host!r} is not a loop or web run of the section at z = {z:g}")
    is_web = host in {r.name for r in graph.webs}
    by_host: dict[str, list[Any]] = {}
    for e in resolve_insets(_at(extents, z), geo, (z,)):
        by_host.setdefault(e.host, []).append(e)
    reach = extents_on(by_host, (*graph.loop, *graph.webs), host)
    reach = [reach[k] for k in sorted(range(len(reach)), key=lambda k: (reach[k][0].position, k))]
    windows = [tuple(float(v) for v in e.t_window(z)) for e, _a, _b in reach]
    tt = np.atleast_1d(np.asarray(t, float))
    layers: list[tuple[str, ...]] = []
    thick: list[tuple[float, ...]] = []
    intervals: list[np.ndarray] = []
    normals = np.zeros((tt.size, 2))
    if angles.asked:
        run = next(r for r in (*graph.loop, *graph.webs) if r.name == host)
        pts = np.asarray(run.points, float)[:, :2]
        normals = _wall_normals(cut, np.array([run_point_at(pts, float(tq)) for tq in tt])[:, :2], is_web)
    for i, tq in enumerate(tt):
        keys: list[str] = []
        ts = []
        piece_tq = float(tq)
        for (e, at, by), (w0, w1) in zip(reach, windows):
            tq = at + by * piece_tq  # the layer's own t: the region's where it is hosted on the region (R9.43)
            if not (w0 - _TOL.parameter <= tq <= w1 + _TOL.parameter):
                continue
            th = float(e.thickness_at(min(max(float(tq), w0), w1), z))
            if th < 0.0:
                raise ValueError(f"layer extent {e.name!r} has a negative thickness")
            if th <= _TOL.coincident:
                continue  # it fades to nothing here (BG-273)
            if e.host != host:
                check_rule_on_piece(e, host)
            angles.ask(e, i, len(keys), float(np.clip(tq, 0.0, 1.0)), normals[i])
            keys.append(e.layer)
            ts.append(th)
        stack = np.asarray(ts, float)
        total = float(stack.sum())
        top = 0.5 * total if is_web else 0.5 * gauge[host]
        edges = top - total + np.concatenate([[0.0], np.cumsum(stack)])
        layers.append(tuple(keys))
        thick.append(tuple(ts))
        intervals.append(np.column_stack([edges[:-1], edges[1:]]))
    return PointLayers(z, host, tt, tuple(layers), tuple(thick), tuple(intervals), angles.answer(layers, "point"))


__all__ = ["CutLayerAssignment", "LayerShareRate", "PointLayers", "point_layers"]
