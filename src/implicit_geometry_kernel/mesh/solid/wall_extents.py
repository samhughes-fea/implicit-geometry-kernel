"""Layers that end inside a wall, in the section solid mesh (R14 Section 3.7, decision 0050 rules 3 and 7).

:func:`~implicit_geometry_kernel.mesh.section_solid_mesh` gives each run of a section
one stack. With ``extents`` (:class:`~implicit_geometry_kernel.structure.LayerExtent`)
the stack changes along the run, and this module's mesher builds it:

- every edge of an extent is a column of the loop, or a row across a web;
- a column where the stack changes carries the row lines of both its sides, so the
  layer's elements end on a face there, the layers inside it step out to the outer
  mould line, and the elements on both sides share the column's nodes;
- on a cap's run, the layers that lie inside the skin end on the cap's end faces, as the
  cap does, and run on under a web that passes through the cap (BG-276);
- in a bend of the outline tighter than the layers are deep, the columns end on one node,
  the corner of the inner face (:mod:`~implicit_geometry_kernel.mesh.solid.fans`, BG-249);
- a web whose layers end along it is a chain of straight bands, one per stack
  (:mod:`~implicit_geometry_kernel.mesh.solid.web_extents`).

Geometry only: extents carry layer keys and thicknesses, never a laminate.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.blade import extents_on, resolve_insets, run_t
from implicit_geometry_kernel.mesh.extent_checks import extent_problems, extents_at
from implicit_geometry_kernel.mesh.solid.closure import cut_to, rows_between
from implicit_geometry_kernel.mesh.solid.fans import fans
from implicit_geometry_kernel.mesh.solid.layer_areas import GivenAreas
from implicit_geometry_kernel.mesh.solid.section import (
    _COINCIDENT, _MERGE, _SUM_ROUNDOFF, _TINY, _Layer, _Mesher, _split_layers,
)
from implicit_geometry_kernel.provenance import emit_event

__all__ = ["extent_thickness", "on_partitions", "window_on"]

#: where this package's extents report a clamp from
_WHERE = "mesh.solid.wall_extents"


def on_partitions(extents: Sequence[Any], geo: Any, z: float) -> Callable[[str], list[tuple[Any, float, float]]]:
    """``on(partition)``: the extents on one partition at ``z``, each with ``(a, b)``.

    An extent's own ``t`` is ``a + b * t`` of the partition: one hosted on a region that a
    web's foot or a cap has split covers the pieces in turn (R9.43, BG-268), as on the
    shell mesh and in a cut's laminates.
    """
    graph = geo.section_at(z).shell_graph()
    runs = (*graph.loop, *graph.webs)
    by_host: dict[str, list[Any]] = {}
    for e in extents:
        by_host.setdefault(e.host, []).append(e)
    found: dict[str, list[tuple[Any, float, float]]] = {}

    def on(partition: str) -> list[tuple[Any, float, float]]:
        if partition not in found:
            found[partition] = extents_on(by_host, runs, partition)
        return found[partition]

    return on


def window_on(extent: Any, z: float, a: float, b: float) -> tuple[float, float]:
    """``extent``'s window at ``z`` in the ``t`` of a partition it is on, within the partition."""
    w0, w1 = ((float(v) - a) / b for v in extent.t_window(z))
    return min(max(w0, 0.0), 1.0), min(max(w1, 0.0), 1.0)


def extent_thickness(extents: Sequence[Any], geo: Any, z: float) -> Callable[[str, str, float, float], float]:
    """``thickness(host, layer key, t, default)`` of ``extents`` at ``z``.

    The extent of that key on that host whose window is nearest ``t``; ``default`` (the
    run's own layer) where the host has none of the key.
    """
    here = on_partitions(resolve_insets(extents_at(extents, z), geo, (z,)), geo, z)

    def thickness(host: str, key: str, t: float, default: float) -> float:
        found = []
        for e, a, b in here(host):
            if e.layer == key:
                w0, w1 = (float(v) for v in e.t_window(z))
                found.append((max(w0 - (a + b * t), a + b * t - w1, 0.0), min(max(a + b * t, w0), w1), e))
        if not found:
            return float(default)
        _off, at, e = min(found, key=lambda f: f[0])
        return float(e.thickness_at(at, z))

    return thickness


@dataclass
class _ExtentLayer(_Layer):
    """A sub-layer as it stands at one place of a wall."""

    share: float = 1.0                                #: its part of its layer's thickness
    stack: tuple[tuple[str, float], ...] = ()         #: the whole stack there, ``(key, thickness)``
    law: Callable[[float], float] | None = None       #: its thickness by position on its run (metres)


@dataclass
class _Placed:
    """One extent on its run at the section's ``z``: its window in metres along the run."""

    index: int             # in ``extents``
    extent: Any
    x0: float
    x1: float
    thickness: Callable[[float], float]


class _WallExtents(_Mesher):
    """The section mesher's skins and caps with the stacks of ``extents`` (see the module's text)."""

    def __init__(self, cut: Any, element_size: float | None, rows: int, order: int, split: Any, regions: str, *,
                 extents: Sequence[Any]) -> None:
        super().__init__(cut, element_size, rows, order, split, regions)
        self.extents = tuple(extents)
        problems = extent_problems(self.extents)
        z = float(cut.z)
        resolved = resolve_insets(extents_at(self.extents, z), _OneGraph(self.graph), (z,))
        problems = problems or extent_problems(resolved)
        if problems:
            raise ValueError("section_solid_mesh: " + "; ".join(problems))
        index = {e.name: k for k, e in enumerate(self.extents)}
        here = on_partitions(resolved, _OneGraph(self.graph), z)
        source = self._source_t()
        loop = self.loop
        self._x = [np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]) for P in loop.pts]
        self._placed: list[list[_Placed]] = []
        for k, run in enumerate(loop.runs):
            self._placed.append(self._place(here(run.name), source[run.name], self._x[k], index))
        self._web_placed: dict[str, list[_Placed]] = {}
        self._web_x: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        for run in self.graph.webs:
            P = np.asarray(run.points, float)[:, :2]
            if len(P) >= 2:
                x = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])
                self._web_x[run.name] = (source[run.name], x)
                self._web_placed[run.name] = self._place(here(run.name), source[run.name], x, index)
        self._keep_web_lines(p.thickness(x) for ps in self._web_placed.values() for p in ps for x in (p.x0, p.x1))
        placed = {p.index for ps in (*self._placed, *self._web_placed.values()) for p in ps}
        for e in resolved:
            w0, w1 = (float(v) for v in e.t_window(z))
            if index[e.name] not in placed and w1 > w0:
                emit_event("clamp", _WHERE, "layer extent has no wall at this section: its host is not here",
                           extent=e.name, host=e.host, z=z)
        #: loop position of a stack change that is a web foot's corner -> the side the web is on
        self._foot_side: dict[float, int] = {}
        self._depth_lines: dict[float, list[float]] = {}
        self._edges: list[float] = []
        self._steps: list[float] = []
        self._wedge_open: list[tuple[float, float]] = []
        self.wedge_pairs = False
        self._medial_scale = lambda a, sd=0: 1.0
        self._dropped: set[str] = set()
        self._skin_under_cap()
        self._drop_faces()
        self._given = self._given_areas()
        self._face_skin: dict[int, float] = {}
        self._fit_faces()
        self._snap_edges()
        while self._fit_faces():        # an edge that moved onto a face changed the skin beside it
            self._snap_edges()
        loop.fans = fans(loop, lambda a: _total(self._stack_beside(loop.run_index(a), a, 0)))
        if loop.fans:
            loop.bends = [b for b in loop.bends if not any(f.holds(b.a, loop.length, loop.tol) for f in loop.fans)]
        self.el_stack: list[int] = []
        self.wall_stacks: list[tuple[tuple[str, float], ...]] = []
        self._stack_index: dict[tuple[tuple[str, float], ...], int] = {}

    def _across_webs(self, parts: Any) -> Any:
        """``parts`` with the two parts of a cap that face each other across a web's foot joined (BG-276).

        The section's cap stops at both faces of a web that passes through it. A layer given
        as an extent is laid along the wall and covers its whole window: the web stands on its
        inner face. The two faces are no ends of the cap here.
        """
        out = [(label, list(ends), list(faces)) for label, ends, faces in parts]
        webs = [(run.name, 0) for run in self.graph.webs if len(run.points) >= 2]
        i = 0
        while i < len(out):
            label, ends, faces = out[i]
            on = [w for w in webs if faces[1] is not None and self._on_web_face(w, faces[1].outer, faces[1].inner)]
            j = next((j for j, (other, _, theirs) in enumerate(out) if j != i and other == label and theirs[0] is not None
                      and any(self._on_web_face(w, theirs[0].outer, theirs[0].inner) for w in on)
                      and (theirs[0].a - faces[1].a) % self.loop.length < 0.5 * self.loop.length), None) if on else None
            if j is None:
                i += 1
                continue
            out[i] = (label, [ends[0], out[j][1][1]], [faces[0], out[j][2][1]])
            del out[j]
            i -= j < i
        return out

    # --------------------------------------------------------------- what was given
    def _given_areas(self) -> GivenAreas:
        """Each layer's area on each run, from the stacks as given: before a face or an edge is moved."""
        loop = self.loop
        faces = [float(f.a) for f in self._faces]
        breaks = [[*faces, *(float(loop.a0[k]) + x for p in placed for x in (p.x0, p.x1))]
                  for k, placed in enumerate(self._placed)]

        def stack(k: int, a: float) -> list[tuple[str, float]]:
            x = self._on_run(k, a)
            return [(lay.key, lay.law(x) if isinstance(lay, _ExtentLayer) and lay.law is not None else float(lay.thickness))
                    for lay in self._stack_beside(k, a, 0)]

        return GivenAreas(loop, self.h, breaks, stack)

    def _check_layers(self, mesh: Any) -> None:
        closing = [(self.wedge[0], self.wedge[2]), *self._wedge_open] if self.wedge_pairs else []
        past = self._at_corners(self.wedge[1] if closing else None)
        if closing and self.columns is None:
            past += self._past_the_loop()
        self._given.check(mesh, closing, self.order == 1, past)
        if closing and self.columns is None:
            self._report_closing(self._given.lost(mesh, closing, past))

    def _report_closing(self, layers: Sequence[tuple[str, str, float, float]]) -> None:
        """Say what the closing trailing edge takes from each layer, and where it leaves a slit."""
        for run, key, given, got in layers:
            if given - got > self.merge * self.h:
                emit_event("clamp", "mesh.solid.section", "layer ends where the two walls of the trailing edge meet",
                           region=run, layer=key, given_m2=given, area_m2=got, lost_m2=given - got)
        for ring, area in self._slits():
            at = np.mean([self.nodes[q] for q in ring], axis=0)
            emit_event("clamp", "mesh.solid.section", "slit between the two walls of the trailing edge left empty",
                       at=[float(v) for v in at], area_m2=area)

    def _at_corners(self, tip: float | None) -> list[tuple[int, str, float]]:
        """What the layers have beyond the mid-line's length at its corners, but for the wedge's ``tip``.

        Two walls of one depth meet at a corner on its mitre, so a layer whose middle is ``e``
        outside the line the lengths are measured on is ``e tan(turn / 2)`` longer on each.
        """
        out = []
        for a in self.loop.corners():
            if tip is not None and self._away(a, tip) <= self.merge:
                continue
            sides = [(self.loop.run_index(a, side), self._stack_beside(self.loop.run_index(a, side), a, side)) for side in (-1, 1)]
            if abs(_total(sides[0][1]) - _total(sides[1][1])) > self.merge or self.face_at(a) is not None:
                continue
            T0, T1 = self.loop.at(a, -1)[1][0], self.loop.at(a, +1)[1][0]
            turn = float(np.arctan2(T0[0] * T1[1] - T0[1] * T1[0], T0 @ T1)) * (1.0 if self.loop.ccw else -1.0)
            for k, layers in sides:
                d = 0.0
                for lay in layers[::-1]:
                    e = 0.5 * float(self.loop.gauge[k]) - d - 0.5 * float(lay.thickness)
                    out.append((k, lay.key, float(lay.thickness) * e * float(np.tan(0.5 * turn))))
                    d += float(lay.thickness)
        return out

    def _past_the_loop(self) -> list[tuple[int, str, float]]:
        """Each layer's thickness times the outline's length past the loop's end, ``(run index, layer key, area)``."""
        out = []
        tip = self.wedge[1]
        ends = {-1: [self.column_point(tip, 0.0, None, -1)], 1: [self.column_point(tip, 0.0, None, 1)]}
        for side in (-1, 1):
            at = [i for i in sorted(self.tail, key=lambda i: -side * i) if self.side[i] == side]
            ends[side] += [self.tail[i][0] for i in at]
        if self._base is None and self.bond_tail:
            return []
        end = self._tip_point(tip)
        for side, points in ends.items():
            k = self.loop.run_index(tip, side)
            way = np.diff(np.array([*points, end]), axis=0)
            length = np.linalg.norm(way, axis=1)
            ahead = -side * self.loop.at(tip, side)[1][0]
            if len(way) > 1 and way[0] @ ahead < 0.0 and not self.loop.on_base:
                # the tail's first column stands behind the corner's own foot
                length[0] *= -1.0
            for lay in self._stack_beside(k, tip, side):
                out.append((k, lay.key, float(length.sum()) * float(lay.thickness)))
        return out

    # --------------------------------------------------------------- extents on their runs
    def _source_t(self) -> dict[str, np.ndarray]:
        """Each run's ``t`` at its points: the cut's own, also where a jet's plane moved the points."""
        jet = getattr(self.cut, "jet", None)
        graph = self.graph if jet is None else jet.cut.shell_graph()
        return {r.name: run_t(np.asarray(r.points, float)) for r in (*graph.loop, *graph.webs)}

    def _place(self, extents: Sequence[tuple[Any, float, float]], t: np.ndarray, x: np.ndarray, index: dict[str, int]
               ) -> list[_Placed]:
        """The extents on one run (:func:`on_partitions`), innermost first."""
        z = float(self.cut.z)
        out = []
        for e, a, b in sorted(extents, key=lambda one: (one[0].position, index[one[0].name])):
            w0, w1 = window_on(e, z, a, b)
            if not w1 > w0:
                continue

            def thickness(q: float, e: Any = e, a: float = a, b: float = b, w0: float = w0, w1: float = w1) -> float:
                th = float(e.thickness_at(a + b * min(max(float(np.interp(q, x, t)), w0), w1), z))
                if th < 0.0:
                    raise ValueError(f"layer extent {e.name!r} has a negative thickness")
                return th

            x0, x1 = float(np.interp(w0, t, x)), float(np.interp(w1, t, x))
            if max(thickness(float(q)) for q in (x0, *x[(x > x0) & (x < x1)], x1)) <= _COINCIDENT:
                continue  # it fades to nothing here (BG-273)
            out.append(_Placed(index[e.name], e, x0, x1, thickness))
        return out

    def _split_of(self, p: _Placed, thickness: float, at: int, stack: tuple[tuple[str, float], ...]) -> list[_Layer]:
        """One extent's sub-layers at a place where it is ``thickness`` thick."""
        out: list[_Layer] = []
        for one, lay in zip(_split_layers([p.extent.layer], [1.0], self.split),
                            _split_layers([p.extent.layer], [thickness], self.split)):
            share = float(one.thickness)
            out.append(_ExtentLayer(lay.key, lay.thickness, at, lay.sublayer, None, share, stack,
                                    _scaled(p.thickness, share)))
        return out

    def _built(self, placed: Sequence[tuple[_Placed, float]]) -> list[_Layer]:
        """The layers of a stack of extents, innermost first."""
        stack = tuple((p.extent.layer, th) for p, th in placed)
        return [lay for j, (p, th) in enumerate(placed) for lay in self._split_of(p, th, j, stack)]

    def _run_built(self, layers: Sequence[_Layer]) -> list[_Layer]:
        """The run's own layers, with their stack."""
        keys: dict[int, tuple[str, float]] = {}
        for lay in layers:
            key, th = keys.get(lay.position, (lay.key, 0.0))
            keys[lay.position] = (key, th + float(lay.thickness))
        stack = tuple(keys.values())
        place = {p: j for j, p in enumerate(keys)}
        whole = [keys[lay.position][1] for lay in layers]
        return [_ExtentLayer(lay.key, lay.thickness, place[lay.position], lay.sublayer, None,
                             float(lay.thickness) / max(w, _TINY), stack) for lay, w in zip(layers, whole)]

    # --------------------------------------------------------------- the stack at a place
    def _on_run(self, k: int, a: float) -> float:
        """Metres along run ``k`` at loop position ``a`` (clamped to the run)."""
        L = self.loop.length
        x = (float(a) - float(self.loop.a0[k])) % L
        length = float(self.loop.a1[k] - self.loop.a0[k])
        if x <= length:
            return x
        return length if x - length < L - x else 0.0

    def _away(self, a: float, b: float) -> float:
        L = self.loop.length
        return abs((a - b + 0.5 * L) % L - 0.5 * L)

    def _skin_under_cap(self) -> None:
        """Per run that holds a cap, the depth of the skin over it: the layers inside that depth are the cap's."""
        self._skin_depth: list[float | None] = []
        for run in self.loop.runs:
            keys = tuple(run.layers)
            th = tuple(getattr(run, "layer_thicknesses_m", ()) or ())
            if len(th) == len(keys) and any(key in self.partial for key in keys):
                self._skin_depth.append(float(sum(t for key, t in zip(keys, th) if key not in self.partial)))
            else:
                self._skin_depth.append(None)
        # an extent is the cap's by its layer key, or where it lies (at its deepest) more
        # than half inside the skin
        self._of_cap: set[int] = set()
        for k, placed in enumerate(self._placed):
            limit = self._skin_depth[k]
            if limit is None:
                continue
            ends = sorted({q for p in placed for q in (p.x0, p.x1)})
            deepest: dict[int, float] = {}
            for u, v in zip(ends[:-1], ends[1:]):
                q = 0.5 * (u + v)
                depth = 0.0
                for p in [p for p in placed if p.x0 <= q <= p.x1][::-1]:
                    g = p.thickness(q)
                    deepest[p.index] = max(deepest.get(p.index, 0.0), depth + 0.5 * g)
                    depth += g
            self._of_cap |= {p.index for p in placed
                             if p.extent.layer in self.partial or deepest.get(p.index, 0.0) > limit}

    def _drop_faces(self) -> None:
        """Leave out a cap's end faces where the layers given beside them are not as deep as the section's (BG-293).

        The section's cap has a face as deep as the section's own skin and cap. Where the
        layers beside it are given and add up to other depths, they say where the cap ends:
        a layer's edge is a step on the wall's own normal, as deep as the layers there.
        """
        eps = 4.0 * self.loop.tol
        given: dict[str, bool] = {}
        own: dict[str, bool] = {}
        for (label, _part, _end), face in zip(self._face_ranges, self._faces):
            # the cap's run can end a little off the face: the layers beside its end count as well
            end = min((float(b) for b in self.loop.a0), key=lambda b: self._away(b, face.a))
            for a in (face.a - eps, face.a + eps, end - eps, end + eps):
                k = self.loop.run_index(a)
                x = self._on_run(k, a)
                off = _total(self._stack_beside(k, a, 0)) - _total(super().present(k, a % self.loop.length))
                given[label] = given.get(label, True) and any(p.x0 <= x <= p.x1 for p in self._placed[k])
                own[label] = own.get(label, True) and abs(off) <= _COINCIDENT
        self._dropped = {label for label in given if given[label] and not own[label]}
        keep = [q for q, (label, _part, _end) in enumerate(self._face_ranges) if label not in self._dropped]
        self._faces = [self._faces[q] for q in keep]
        self._face_ranges = [self._face_ranges[q] for q in keep]
        self._face_order = sorted(range(len(keep)), key=lambda q: (float(self._faces[q].a) % self.loop.length, self._faces[q].depth))

    def _in_cap(self, k: int, a: float) -> bool:
        """True where run ``k``'s cap is present at ``a``: between its end faces, or all along it where it has none."""
        L = self.loop.length
        if any(key in self._dropped for key in self.loop.runs[k].layers):
            return True
        return any((a - lo) % L <= (hi - lo) % L + _SUM_ROUNDOFF
                   for key in self.loop.runs[k].layers for lo, hi in self.partial.get(key, ()))

    def _stack_beside(self, k: int, a: float, side: int) -> list[_Layer]:
        """The layers of run ``k`` just beside ``a``, innermost first."""
        eps = 4.0 * self.loop.tol
        x = self._on_run(k, a)
        length = float(self.loop.a1[k] - self.loop.a0[k])
        q = min(max(x + side * eps, 0.0), length)
        reach = [p for p in self._placed[k] if p.x0 <= q <= p.x1]
        a_q = (float(self.loop.a0[k]) + q) % self.loop.length
        if not reach:
            return self._run_built(super().present(k, a_q))
        capped = self._skin_depth[k] is not None and not self._in_cap(k, a_q)
        out = []
        for p in reach[::-1]:
            if capped and p.index in self._of_cap:
                break          # outside the cap's faces its layers, and all inside them, are the web's
            out.append((p, p.thickness(x)))
        return self._built(out[::-1])

    def _beside(self, a: float, side: int) -> list[_Layer]:
        """The layers just beside ``a``, on whichever run is there."""
        a = float(a) % self.loop.length
        return self._stack_beside(self.loop.run_index(a + 4.0 * side * self.loop.tol), a, side)

    def _inner_depth(self, a: float) -> float:
        """The wall's thickness at ``a``: on a step, on the side a web stands on, else the deeper one."""
        for b in self._steps:
            if self._away(a, b) <= 2.0 * self.loop.tol:
                side = next((s for f, s in self._foot_side.items() if self._away(f, b) <= self.loop.tol), None)
                if side is not None:
                    return _total(self._beside(b, side))
                return max(_total(self._beside(b, -1)), _total(self._beside(b, +1)))
        return _total(self.present(self.loop.run_index(a), a))

    def _inner_face(self, a: float, side: int) -> np.ndarray:
        if self.face_at(a) is not None:
            return super()._inner_face(a, side)
        return self.column_point(a, self._inner_depth(a))

    def _foot_node(self, a: float, loop_node: Any, col_depths: list[np.ndarray]) -> int:
        L = self.loop.length
        i = int(np.argmin(np.abs((np.asarray(self.stations) - a + 0.5 * L) % L - 0.5 * L)))
        at = self.stations[i]
        if self.face_at(at) is not None:
            return super()._foot_node(a, loop_node, col_depths)
        d = min(self._inner_depth(at), max(self.stop[i])) if self.by_layer else self._inner_depth(at) * self.scale[i]
        return int(loop_node(i, float(col_depths[i][np.argmin(np.abs(col_depths[i] - d))])))

    def present(self, k: int, a: float) -> list[_Layer]:
        """The layers of run ``k`` at ``a``; on a stack change the side with more, or the side a web stands on."""
        x = self._on_run(k, a)
        length = float(self.loop.a1[k] - self.loop.a0[k])
        if x <= 2.0 * self.loop.tol:
            return self._stack_beside(k, a, +1)
        if x >= length - 2.0 * self.loop.tol:
            return self._stack_beside(k, a, -1)
        for b, side in self._foot_side.items():
            if self._away(a, b) <= 2.0 * self.loop.tol:
                return self._stack_beside(k, a, side)
        if not any(self._away(a, b) <= 2.0 * self.loop.tol for b in self._breaks()):
            return self._stack_beside(k, a, 0)
        before, after = self._stack_beside(k, a, -1), self._stack_beside(k, a, +1)
        return before if _total(before) > _total(after) else after

    def depths(self, k: int, a: float, layers: list[_Layer], scale: float = 1.0, stop: float = np.inf) -> np.ndarray:
        """As the base's, each layer as thick as it is at ``a``; depths that are one to round-off are one number."""
        x = self._on_run(k, a)
        th = [lay.law(x) if isinstance(lay, _ExtentLayer) and lay.law is not None else float(lay.thickness)
              for lay in layers][::-1]
        out = [0.0]
        for t in th:
            out += list(out[-1] + t * np.arange(1, self.rows + 1) / self.rows)
        d = np.asarray(out)
        if scale < 1.0:
            # the column stops at the medial depth: a stack that reaches it is pressed to
            # it, each side of a stack change by its own amount
            ref = k if scale <= 0.0 or self.loop.is_corner(a) else self.loop.run_index(a)
            medial = scale * _total(self.present(ref, a))
            d = d * min(1.0, medial / max(float(d[-1]), _TINY))
        d = cut_to(d, stop, self.merge)
        lines = self._depth_lines.setdefault(round(float(a), 12), [])
        for i, v in enumerate(d):
            near = [u for u in lines if abs(u - v) <= _COINCIDENT]
            if not near:
                near = [round(float(v), 15)]
                lines.append(near[0])
            d[i] = near[0]
        return d

    # --------------------------------------------------------------- stack changes on the loop
    def _fit_faces(self) -> bool:
        """Start each cap end face at the depth of the skin beside it, along the face's own line; True if one moved."""
        any_moved = False
        loop = self.loop
        eps = 4.0 * loop.tol
        for q, face in enumerate(self._faces):
            label, part, end = self._face_ranges[q]
            out = face.a + (eps if end else -eps)
            k = loop.run_index(out)
            skin = _total(self._stack_beside(k, out, 0))
            # from the depth it starts at now, not from ``face.depth``: that has the chord error of the regions
            moved = skin - self._face_skin.get(q, _total(super().present(k, out % loop.length)))
            if abs(moved) <= _COINCIDENT:
                continue
            self._face_skin[q] = skin
            any_moved = True
            P, ray, c = loop.column(face.a)
            inner = 0.5 * loop.gauge_at(face.a) - float((face.inner - P) @ ray) * c
            f = moved / max(inner - face.depth, _TINY)
            face.outer = face.outer + f * (face.inner - face.outer)
            face.depth += moved
            if not loop.is_corner(face.a):
                old = face.a
                face.a = float(loop.locate(face.outer, window=(face.a - 2.0 * self.h, face.a + 2.0 * self.h))[0])
                rng = list(self.partial[label][part])
                rng[end] = face.a
                self.partial[label][part] = (rng[0], rng[1])
                for run, placed in enumerate(self._placed):     # a layer's edge on the face goes with it
                    for p in placed:
                        for side, x in enumerate((p.x0, p.x1)):
                            if loop.tol < x < float(loop.a1[run] - loop.a0[run]) - loop.tol and \
                                    self._away(float(loop.a0[run]) + x, old) <= loop.tol:
                                self._move(p, side, run, face.a)
        return any_moved

    def _snap_edges(self) -> None:
        """Make each extent edge the loop position it shares with a run end, a cap face or another edge.

        Edges within the merge distance of one another, or of a run end or a cap face, are
        one column; so is an edge in the arc a slanted cap face leans over. A move is a
        ``clamp`` event.
        """
        loop = self.loop
        L = loop.length
        fixed = super()._breaks()
        taken: list[float] = []
        for k, placed in enumerate(self._placed):
            length = float(loop.a1[k] - loop.a0[k])
            for p, end in sorted(((p, e) for p in placed for e in (0, 1)), key=lambda v: v[0].x1 if v[1] else v[0].x0):
                x = p.x1 if end else p.x0
                if x <= loop.tol or x >= length - loop.tol:
                    continue
                a = (float(loop.a0[k]) + x) % L
                at = next((b for b in [*fixed, *taken] if self._away(a, b) <= self.merge), None)
                if at is None:
                    for f in self._faces:
                        lean = (f.a_inner - f.a + 0.5 * L) % L - 0.5 * L
                        off = (a - f.a + 0.5 * L) % L - 0.5 * L
                        if min(0.0, lean) - self.merge <= off <= max(0.0, lean) + self.merge:
                            at = float(f.a)
                            break
                if at is None:
                    taken.append(a)
                    continue
                self._move(p, end, k, at)
        self._edges = [a for a in taken if self._changes(a)]
        #: stack changes that move the wall's inner face: layer edges, and run ends whose
        #: two runs' extents differ (a cap's end face is a column of its own kind)
        self._steps = [a for a in dict.fromkeys([*self._edges, *(float(a) for a in loop.a0)])
                       if self.face_at(a) is None
                       and abs(_total(self._beside(a, -1)) - _total(self._beside(a, +1))) > _COINCIDENT]

    def _move(self, p: _Placed, end: int, k: int, a: float) -> None:
        """Put one end of an extent on loop position ``a``."""
        x = self._on_run(k, a)
        old = p.x1 if end else p.x0
        if abs(x - old) > self.loop.tol:
            emit_event("clamp", _WHERE, "layer edge moved onto a column beside it", extent=p.extent.name, end=end,
                       moved_m=float(x - old))
        if end:
            p.x1 = x
        else:
            p.x0 = x

    def _changes(self, a: float) -> bool:
        """True where the stack differs between the two sides of ``a``."""
        k = self.loop.run_index(a)
        two = [[(lay.key, lay.position, lay.sublayer) for lay in self._stack_beside(k, a, s)] for s in (-1, 1)]
        return two[0] != two[1]

    def _breaks(self) -> list[float]:
        ends = [a for f in self.loop.fans for a in (f.lo, f.hi)]
        return [*super()._breaks(), *self._edges, *ends]

    def _mid_column(self, i: int, j: int, am: float, d: float) -> float:
        """Where a mid-side node of the segment from column ``i`` to ``j`` stands at depth ``d``.

        Beside a layer's edge a segment can be narrower than a slanted cap face leans over:
        the node stands half-way between the two columns at its own depth.
        """
        ends = [self.stations[i], self.stations[j]]
        if not any(self._away(a, b) <= self.loop.tol for a in ends for b in self._edges):
            return am
        L = self.loop.length
        for a in ends:
            face = self.face_at(a)
            if face is None or d <= face.depth * (1.0 + _MERGE):
                continue
            P, ray, c = self.loop.column(a)
            inner = 0.5 * self.loop.gauge_at(a) - float((face.inner - P) @ ray) * c
            lean = (face.a_inner - face.a + 0.5 * L) % L - 0.5 * L
            am += 0.5 * lean * (d - face.depth) / max(inner - face.depth, _TINY)
        return am % L

    def _sources(self, webs: list[dict]) -> list[tuple[float, Any, Any]]:
        return [*super()._sources(webs), *((a, ("layer edge", j), None) for j, a in enumerate(sorted(self._edges)))]

    # --------------------------------------------------------------- the trailing-edge wedge
    def _wedge(self, stations: list[float]) -> tuple:
        out = super()._wedge(stations)
        if not self.wedge_pairs:
            self._medial_scale, self._leaving = (lambda a, sd=0: 1.0), (lambda a, sd=0: np.inf)
            return out
        if self.by_layer:
            return out
        # outside the wedge no stack reaches the medial axis: the scale is 1, unmeasured
        L, h, scale_of = self.loop.length, self.h, self._medial_scale
        a_s, _, a_p = self.wedge
        ends = [(a_s, a_p), *self._wedge_open]
        known: dict[tuple[float, int], float] = {}

        def scale(a: float, sd: int = 0) -> float:
            if not any((a - lo + h) % L <= (hi - lo) % L + 2.0 * h for lo, hi in ends):
                return 1.0
            key = (float(a), sd)
            if key not in known:
                known[key] = float(scale_of(a, sd))
            return known[key]

        self._medial_scale = scale
        return out

    def _wedge_ends(self, a_s: float, tip: float, a_p: float, step: float, across: Any) -> tuple[float, float]:
        """The part of the wedge where both sides reach the medial axis.

        With one stack on both sides they reach it together. With two, the thicker side
        reaches it first: it is pressed there alone, and the two are paired from where the
        thinner one reaches it.
        """
        L = self.loop.length
        if any(r.kind == "trailing_edge_bond" for r in self.graph.branches):
            for side in (-1, 1):
                if self._medial_scale(tip, side) >= 1.0 - _MERGE:
                    k = self.loop.run_index(tip, side)
                    raise ValueError(
                        f"section_solid_mesh: the extents on {self.loop.runs[k].name!r} leave "
                        f"{_total(self.present(k, tip)):.6g} m at the trailing edge, which does not reach the bond "
                        f"between the two skins (margin {self._medial_scale(tip, side) - 1.0:.3g} of the stack); "
                        "carry more of the wall's layers to the trailing edge")
        self._wedge_open, self._open_columns = [], []
        if self.by_layer:
            return super()._wedge_ends(a_s, tip, a_p, step, across)
        reach = max((tip - a_s) % L, (a_p - tip) % L) + 2.0 * step
        meets = across(a_p, ((tip - reach) % L, tip))
        ahead = (meets - a_s + 0.5 * L) % L - 0.5 * L
        if ahead > self.merge:
            self._wedge_open = [(a_s, meets)]
            self._open_columns = [a_s]
            a_s = meets
        elif ahead < -self.merge:
            meets = across(a_s, (tip, (tip + reach) % L))
            self._wedge_open = [(meets, a_p)]
            self._open_columns = [a_p]
            a_p = meets
        self._open_columns = [a for a in self._open_columns
                              if all(self._away(a, b) > self.merge for b in self._breaks())]
        for b in self._edges:
            if self._away(b, a_s) <= self.merge:
                a_s = b
            if self._away(b, a_p) <= self.merge:
                a_p = b
        return a_s, a_p

    def _open_scale(self, a: float) -> float:
        L = self.loop.length
        if any((a - lo) % L <= (hi - lo) % L + self.loop.tol for lo, hi in self._wedge_open):
            return float(self._medial_scale(a))
        return 1.0

    def _wedge_columns(self, s_st: list[float], a_s: float, tip: float, a_p: float, step: float, across: Any
                       ) -> tuple[list[float], list[float]]:
        """The wedge's columns, one on every layer edge of either side."""
        if self.by_layer:
            return super()._wedge_columns(s_st, a_s, tip, a_p, step, across)
        L = self.loop.length

        def inside(a: float, lo: float, hi: float) -> bool:
            return self.merge < (a - lo) % L < (hi - lo) % L - self.merge

        first = [b for b in self._edges if inside(b, a_s, tip)]
        second = [b for b in self._edges if inside(b, tip, a_p)]
        if not first and not second:
            return super()._wedge_columns(s_st, a_s, tip, a_p, step, across)
        partner: dict[float, float] = {}
        fixed = [a_s, *first]
        for b in second:
            a = across(b, ((a_s - step) % L, tip))
            at = next((q for q in fixed if self._away(a, q) <= self.merge), None)
            if at is None:
                at = a
                fixed.append(a)
            partner[at] = b
        fixed.sort(key=lambda a: (a - a_s) % L)
        columns = []
        for a, b in zip(fixed, [*fixed[1:], tip]):
            span = (b - a) % L
            n = max(1, int(np.ceil(span / self.h - _COINCIDENT)))
            columns += [a, *((a + span * q / n) % L for q in range(1, n))]
        window = (tip, (a_p + step) % L)
        return columns, [partner[a] if a in partner else across(a, window) for a in columns]

    # --------------------------------------------------------------- elements
    def _strip(self, Lc: list[float], Rc: list[float], dl: np.ndarray, dr: np.ndarray, closed: bool
               ) -> list[tuple[float, float, float, float, float, float, float, float, int]]:
        """A segment's elements row by row, so none crosses a layer interface whatever the two columns hold."""
        return rows_between(Lc, Rc, dl, dr)

    def add(self, corners: list[int], mids: list[Any], region: str, rkind: str, layer: _Layer | None,
            t: np.ndarray, n: np.ndarray, row: int = -1) -> None:
        before = len(self.el)
        super().add(corners, mids, region, rkind, layer, t, n, row)
        if len(self.el) == before:
            return
        sid = -1
        if isinstance(layer, _ExtentLayer):
            sid = self._stack_index.setdefault(layer.stack, len(self.wall_stacks))
            if sid == len(self.wall_stacks):
                self.wall_stacks.append(layer.stack)
        self.el_stack.append(sid)


class _OneGraph:
    """The section's own shell graph as a blade for ``resolve_insets``: the host widths at its ``z``."""

    def __init__(self, graph: Any) -> None:
        self._graph = graph

    def section_at(self, z: float) -> Any:
        return self

    def shell_graph(self) -> Any:
        return self._graph


def _scaled(law: Callable[[float], float], share: float) -> Callable[[float], float]:
    return lambda q: share * law(q)


def _total(layers: Sequence[_Layer]) -> float:
    return float(sum(lay.thickness for lay in layers))


def _names(layers: Sequence[_Layer]) -> list[tuple[str, int, int]]:
    return [(lay.key, lay.position, lay.sublayer) for lay in layers]


def _nearest(row: Sequence[tuple[float, int]], x: float) -> int:
    """The node of ``row`` (``(offset, node)``) at offset ``x``."""
    return min(row, key=lambda v: abs(v[0] - x))[1]
