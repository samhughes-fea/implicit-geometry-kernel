"""Webs whose layers end along them, in the section solid mesh (R14 Section 3.7).

The part of the mesher of :mod:`~implicit_geometry_kernel.mesh.solid.wall_extents` that
builds webs, fills the cells between them and records the nodes: a web of several stacks
is a chain of straight bands that share the nodes of the rows they meet on.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence
from typing import Any

import numpy as np

from implicit_geometry_kernel.mesh.solid.section import (
    _COINCIDENT, _FACE_SNAP, _TINY, SectionSolidMesh, _Layer, _min_jacobian,
)
from implicit_geometry_kernel.mesh.solid.wall_extents import (
    _WHERE, _between, _ExtentLayer, _fan, _names, _nearest, _total, _WallExtents,
)
from implicit_geometry_kernel.provenance import emit_event
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__: list[str] = []

#: a fill triangle this thin, as a part of its longest side, has no area: its nodes are on one line to round-off
_FLAT = DEFAULT_TOLERANCES.solve


class _ExtentMesher(_WallExtents):
    """The section mesher with the stacks of ``extents``."""

    def __init__(self, cut: Any, element_size: float | None, rows: int, order: int, split: Any, regions: str, *,
                 extents: Sequence[Any]) -> None:
        super().__init__(cut, element_size, rows, order, split, regions, extents=extents)
        self._pieced = {r.name: p for r in self.graph.webs if len(r.points) >= 2
                        for p in [self._web_pieces(r)] if len(p) > 1}
        #: a band node on a stack change: the band it is recorded in and its offset
        self._band_nodes: dict[int, tuple[dict, float]] = {}
        #: the loop nodes' columns and depths, made when the mesh is
        self._loop_at: dict[int, tuple[int, float]] = {}

    # --------------------------------------------------------------- webs
    def _web_at(self, run: Any, x: float) -> list[_Layer]:
        """A web's layers from its first face to its last, ``x`` metres from its first point."""
        reach = [(p, p.thickness(x)) for p in self._web_placed[run.name] if p.x0 <= x <= p.x1]
        return self._built(reach) if reach else self._run_built(super()._web_stack(run))

    def _web_pieces(self, run: Any) -> list[tuple[float, float, list[_Layer]]]:
        """The web's parts of one stack each, ``(from, to, layers)`` in metres from its first point."""
        length = float(self._web_x[run.name][1][-1])
        for p in self._web_placed[run.name]:
            ends = [p.thickness(q) for q in np.linspace(p.x0, p.x1, 5)]
            if max(ends) - min(ends) > _COINCIDENT:
                raise NotImplementedError(f"layer extent {p.extent.name!r}: a thickness that varies along a web is "
                                          "not meshed")
        cuts: list[float] = []
        for x in sorted(q for p in self._web_placed[run.name] for q in (p.x0, p.x1)):
            if self.merge < x < length - self.merge and (not cuts or x - cuts[-1] > self.merge):
                cuts.append(x)
        out: list[tuple[float, float, list[_Layer]]] = []
        for u, v in zip([0.0, *cuts], [*cuts, length]):
            layers = self._web_at(run, 0.5 * (u + v))
            if out and _names(out[-1][2]) == _names(layers):
                out[-1] = (out[-1][0], v, out[-1][2])
            else:
                out.append((u, v, layers))
        return out

    def _web_runs(self) -> tuple[Any, ...]:
        return tuple(r for r in self.graph.webs if r.name not in self._pieced)

    def _web_stack(self, run: Any) -> list[_Layer]:
        layers = self._web_pieces(run)[0][2]
        self._check_web(run, layers, (0, 1))
        return layers

    def _check_web(self, run: Any, layers: list[_Layer], ends: Sequence[int]) -> None:
        """Refuse a web of another thickness than its geometry where a cap's end face stands on it."""
        P = np.asarray(run.points, float)[:, :2]
        gauge, total = float(run.thickness), _total(layers)
        tol = _FACE_SNAP * gauge
        if abs(total - gauge) <= tol:
            return
        e = (P[-1] - P[0]) / float(np.linalg.norm(P[-1] - P[0]))
        m = np.array([-e[1], e[0]])
        for end in ends:
            w = P[-1] if end else P[0]
            for f in self._faces:
                if float(np.linalg.norm(f.inner - w)) <= 4.0 * (gauge + float(self.loop.gauge.max())) and \
                        abs(abs(float((f.inner - w) @ m)) - 0.5 * gauge) <= tol:
                    raise ValueError(f"section_solid_mesh: the extents make web {run.name!r} {total * 1e3:.4g} mm thick "
                                     f"where a cap ends on its faces, {gauge * 1e3:.4g} mm apart in the geometry "
                                     f"(margin {(tol - abs(total - gauge)) * 1e3:.3g} mm); give the web that thickness")

    def _foot_samples(self, a_end: float, span: float) -> np.ndarray:
        L = self.loop.length
        eps = 4.0 * self.loop.tol
        more = []
        for b in self._steps:
            off = (b - a_end + 0.5 * L) % L - 0.5 * L
            if abs(off) < span:
                more += [a_end + off - eps, a_end + off + eps]
        return np.unique(np.concatenate([super()._foot_samples(a_end, span), more]))

    def _first_foot(self, cand: list[int], xs: np.ndarray, a_end: float) -> int:
        """Beside a layer's edge a web line can cross the inner face on both levels: its foot is on the one inside."""
        best = super()._first_foot(cand, xs, a_end)
        if not self._steps:
            return best

        def level(i: int) -> tuple[float, float]:
            a = 0.5 * float(xs[i] + xs[i + 1]) % self.loop.length
            return a, self._inner_depth(a)

        a0, d0 = level(best)
        for i in cand:
            a, d = level(i)
            lo, hi = sorted((float(xs[i]), float(xs[best])))
            L = self.loop.length
            stepped = any(lo - self.merge <= b + L * w <= hi + self.merge for b in self._steps for w in (-1, 0, 1))
            faced = any(lo <= f.a + L * w <= hi for f in self._faces for w in (-1, 0, 1))
            if stepped and not faced and d > d0 + _COINCIDENT:
                best, d0 = i, d
        return best

    def _on_row_line(self, lines: np.ndarray, x: float, feet: list[float], a: float) -> bool:
        """A ply interface within the merge tolerance of the junction's line is that line: it ends on the junction."""
        q = int(np.argmin(np.abs(lines - x)))
        if abs(float(lines[q]) - x) > self.merge or not 0 < q < len(lines) - 1:
            return False
        feet[q] = a
        return True

    def _webs(self) -> list[dict]:
        out = super()._webs()
        for run in self.graph.webs:
            if run.name in self._pieced:
                out.append(self._pieced_web(run))
        # a stack change on the corner of a web's foot: the web stands on the side it is on
        L = self.loop.length
        for w in out:
            for end in w["feet"]:
                lo = min(end, key=lambda a: (a - end[0] + 0.5 * L) % L)
                hi = max(end, key=lambda a: (a - end[0] + 0.5 * L) % L)
                for b in self._steps:
                    if self._away(b, lo) <= self.merge < self._away(lo, hi):
                        self._foot_side[b] = +1
                    elif self._away(b, hi) <= self.merge < self._away(lo, hi):
                        self._foot_side[b] = -1
        return out

    def _lines(self, layers: list[_Layer]) -> tuple[np.ndarray, list[_Layer]]:
        """A centred stack's row lines and the layer of each row."""
        lines = [-0.5 * _total(layers)]
        rows: list[_Layer] = []
        for lay in layers:
            lines += list(lines[-1] + lay.thickness * np.arange(1, self.rows + 1) / self.rows)
            rows += [lay] * self.rows
        return np.asarray(lines), rows

    def _pieced_web(self, run: Any) -> dict:
        """A web of several stacks: its bands, and where the first and the last meet the loop."""
        P = np.asarray(run.points, float)[:, :2]
        w0, w1 = P[0], P[-1]
        length = float(np.linalg.norm(w1 - w0))
        e = (w1 - w0) / length
        m = np.array([-e[1], e[0]])
        if np.max(np.abs((P - w0) @ m)) > _COINCIDENT * 1e3 * max(1.0, length):
            raise NotImplementedError(f"web {run.name!r} is not straight")
        pieces = list(self._pieced[run.name])
        junctions = {at[1]: float(self.loop.a0[k]) for k, at in self._junctions().items() if at[0] == run.name}
        ends = []
        for end in (0, 1):
            while True:
                u, v, layers = pieces[-1] if end else pieces[0]
                lines, rows = self._lines(layers)
                found = self._band_end(w0, e, m, lines, rows, w1 if end else w0, junctions.get(end))
                along = [float((self._inner_face(a, -1) - w0) @ e) for a in found[2]]
                if len(pieces) == 1 or (min(along) - u if end else v - max(along)) > self.merge:
                    break
                # the change of stack is in the skin, or in the corner between its slope and
                # the web's end: the web ends in the next stack
                emit_event("clamp", _WHERE, "a web's stack change in the skin is left out", web=run.name,
                           at_m=float(u if end else v))
                pieces.pop(-1 if end else 0)
            self._check_web(run, layers, (end,))
            ends.append(found)
        bands: list[dict[str, Any]] = []
        for q, (u, v, layers) in enumerate(pieces):
            lines, rows = self._lines(layers)
            first, last = q == 0, q == len(pieces) - 1
            if first and last:
                raise NotImplementedError(f"web {run.name!r}: its layers change only inside the skin")
            if first:
                lines, rows = ends[0][0], ends[0][1]
            elif last:
                lines, rows = ends[1][0], ends[1][1]
            bands.append(dict(u=u, v=v, lines=lines, rows=rows, layers=layers))
        ids = list(range(max(len(b["lines"]) for b in bands)))
        self.web_lines[run.name] = (tuple(("own", i) for i in ids), None, np.asarray(ids))
        return dict(run=run, w0=w0, e=e, m=m, lines=bands[0]["lines"], feet=[ends[0][2], ends[1][2]],
                    layers=bands[0]["rows"], stack=pieces[0][2], ids=ids, bands=bands)

    def _band_end(self, w0: np.ndarray, e: np.ndarray, m: np.ndarray, lines: np.ndarray, rows: list[_Layer],
                  end: np.ndarray, junction: float | None) -> tuple[np.ndarray, list[_Layer], list[float]]:
        """A band's row lines, each row's layer and each line's foot at one end.

        The loop's columns between the feet (a run end, a cap face, a layer's edge) are
        row lines too; the web's own mid-line takes the junction's column.
        """
        L = self.loop.length
        feet = self._feet(w0, e, m, lines, end)
        lines, rows = np.array(lines), list(rows)
        lo = min(feet, key=lambda a: (a - feet[0] + 0.5 * L) % L)
        hi = max(feet, key=lambda a: (a - feet[0] + 0.5 * L) % L)
        between = [b for b in self._breaks()
                   if (b - lo) % L < (hi - lo) % L - self.merge and (b - lo) % L > self.merge]
        for b in sorted(set(between), key=lambda b: (b - lo) % L):
            if any(self._away(b, a) <= self.merge for a in feet):
                continue
            x = 0.0 if b == junction else float((self._inner_face(b, -1) - w0) @ m)
            q = int(np.argmin(np.abs(lines - x)))
            if abs(float(lines[q]) - x) <= self.merge and 0 < q < len(lines) - 1:
                feet[q] = b
                continue
            q = int(np.clip(np.searchsorted(lines, x), 1, len(lines) - 1))
            lines = np.insert(lines, q, x)
            feet.insert(q, b)
            rows.insert(q, rows[q - 1])
        return lines, rows, feet

    def _mesh_webs(self, webs: list[dict], loop_node: Any, col_depths: list[np.ndarray]) -> None:
        plain = [w for w in webs if "bands" not in w]
        super()._mesh_webs(plain, loop_node, col_depths)
        for q, w in enumerate(w for w in webs if "bands" in w):
            self._mesh_bands(len(plain) + q, w, loop_node, col_depths)
        for w in webs:
            for end, feet in enumerate(w["feet"]):
                rows = w["layers"] if "bands" not in w else w["bands"][-1 if end else 0]["rows"]
                self._close_steps(w, feet, rows, loop_node, col_depths)

    def _close_steps(self, w: dict, feet: list[float], rows: list[_Layer], loop_node: Any,
                     col_depths: list[np.ndarray]) -> None:
        """Fill the corner between a web's end and a layer edge inside its foot.

        The web's row line ends on the inner corner of the step, so between it and the next
        line on the thin side there is a triangle of the web's material.
        """
        loop = self.loop
        L = loop.length
        st = np.asarray(self.stations)
        inside = [b for b in self._steps if any(self._away(b, a) <= self.merge for a in feet)
                  and not any(self._away(b, f) <= self.merge for f in self._foot_side)]
        gaps: dict[tuple[int, int], dict[int, list[int]]] = {}
        for b in inside:
            q = int(np.argmin([self._away(b, a) for a in feet]))
            i = int(np.argmin(np.abs((st - b + 0.5 * L) % L - 0.5 * L)))
            totals = {s: self.scale[i] * _total(self._beside(b, s)) for s in (-1, 1)}
            deep = max(totals.values())
            for side, shallow in totals.items():
                near = [j for j in (q - 1, q + 1) if 0 <= j < len(feet)
                        and side * ((feet[j] - b + 0.5 * L) % L - 0.5 * L) > self.merge]
                if near and deep - shallow > _COINCIDENT:
                    gaps.setdefault((min(q, near[0]), max(q, near[0])), {})[q] = [
                        loop_node(i, float(d)) for d in col_depths[i] if shallow - _COINCIDENT <= d <= deep + _COINCIDENT]
        for (q, j), sides in gaps.items():
            # the other line's own foot closes the corner; where a layer ends on that line too
            # (a gap between two layers, narrower than the web) the two ends face each other
            left, right = (sides[k] if k in sides else [self._foot_node(feet[k], loop_node, col_depths)] for k in (q, j))
            for u, v, *_ in _fan(np.linspace(0.0, 1.0, len(left)).tolist(), np.linspace(0.0, 1.0, len(right)).tolist()):
                self.add([left[u[0]], right[v[0]], right[v[1]], left[u[1]]], [None] * 4,
                         w["run"].name, w["run"].kind, rows[q], w["e"], w["m"], 0)

    def _mesh_bands(self, wn: int, w: dict, loop_node: Any, col_depths: list[np.ndarray]) -> None:
        """Mesh a web of several stacks: straight bands that share the nodes of the rows they meet on."""
        run, w0, e, m, bands = w["run"], w["w0"], w["e"], w["m"], w["bands"]
        names: list[Any] = []
        mids = set(self.mid.values())
        loop_ids = [i for i, h in enumerate(self.host) if h == "loop" and i not in mids]
        X = np.asarray(self.nodes)[loop_ids]
        along, off = (X - w0) @ e, (X - w0) @ m

        def ring(values: Sequence[np.ndarray]) -> list[float]:
            out: list[float] = []
            for v in sorted(float(x) for a in values for x in a):
                if not out or v - out[-1] > _COINCIDENT:
                    out.append(v)
            return out

        def column(name: Any, offsets: Sequence[float], s: Sequence[float], on: dict[int, int],
                   at: Sequence[float] | None = None) -> list[tuple[float, int]]:
            """A row of nodes across the web (``at``: their own offsets); ``on`` gives those that are the loop's."""
            names.append(name)
            j = len(names) - 1
            return [(x, on[kk] if kk in on else self.node(("web", wn, kk, j), w0 + sk * e + y * m, run.name, sk, float(y)))
                    for kk, (x, y, sk) in enumerate(zip(offsets, offsets if at is None else at, s))]

        feet = [[self._foot_node(a, loop_node, col_depths) for a in f] for f in w["feet"]]
        # the loop's nodes on the web's two faces (a cap's end face), in order along the web,
        # and the loop elements' sides between them, which no node of the web may split
        sides = {frozenset((int(el[q]), int(el[(q + 1) % nc]))) for el, nc in
                 ((el, 4 if kind[0] == "Q" else 3) for el, kind in zip(self.el, self.el_kind)) for q in range(nc)}
        taken = set(feet[0]) | set(feet[1])
        faces: list[list[tuple[float, int]]] = [[], []]
        for b in bands:
            tol = max(self.merge, _FACE_SNAP * _total(b["layers"]))
            for side in (0, -1):
                near = (np.abs(off - float(b["lines"][side])) <= tol) & (along > b["u"] - tol) & (along < b["v"] + tol)
                faces[side] += [(float(along[i]), loop_ids[i]) for i in np.flatnonzero(near) if loop_ids[i] not in taken]
        faces = [sorted({*face, *((float((self.nodes[f[side]] - w0) @ e), f[side]) for f in feet)})
                 for side, face in zip((0, -1), faces)]

        def held(side: int, at: float) -> int | None:
            """The loop node a row of the web ends on where its own would split a loop element's side."""
            face = faces[side]
            q = int(np.searchsorted([x for x, _ in face], at))
            if not 0 < q < len(face) or frozenset((face[q - 1][1], face[q][1])) not in sides:
                return None
            return min(face[q - 1:q + 1], key=lambda f: abs(f[0] - at))[1]

        start = [(float(x), i) for x, i in zip(bands[0]["lines"], feet[0])]
        names.append(("end", 0))
        for q, b in enumerate(bands):
            lines = b["lines"]
            last = q == len(bands) - 1
            if last:
                stop = [(float(x), i) for x, i in zip(lines, feet[1])]
            else:
                offsets = ring([lines, bands[q + 1]["lines"]])
                # beside a cap the change is on the cap's nearest layer interface
                on_cap = {c: held(side, b["v"]) for c, side in ((0, 0), (len(offsets) - 1, -1))}
                stop = column(("change", q), offsets, [b["v"]] * len(offsets),
                              {c: i for c, i in on_cap.items() if i is not None})
            ends = [np.array([[float((self.nodes[i] - w0) @ e), float((self.nodes[i] - w0) @ m)]
                              for i in (_nearest(side, float(x)) for x in lines)]) for side in (start, stop)]
            length = float(np.mean(ends[1][:, 0] - ends[0][:, 0]))
            # the loop's nodes on the band's two faces (a cap's end face)
            tol = max(self.merge, _FACE_SNAP * _total(b["layers"]))
            used = {i for side in (start, stop) for _, i in side} | taken
            found: list[list[tuple[float, int, int]]] = []
            for side, face in zip((0, len(lines) - 1), faces):
                s0, s1 = float(ends[0][side, 0]), float(ends[1][side, 0])
                found.append([((x - s0) / (s1 - s0), side, i) for x, i in face
                              if s0 + tol < x < s1 - tol and i not in used])
            groups: list[list[tuple[float, int, int]]] = []
            if len(found[0]) == len(found[1]):
                # as many on each face (a cap the web cuts): paired by their order
                groups = [list(pair) for pair in zip(*found)]
            for h in [] if groups else sorted(found[0] + found[1]):
                if groups and h[0] - groups[-1][0][0] <= tol / length and all(h[1] != g[1] for g in groups[-1]):
                    groups[-1].append(h)
                else:
                    groups.append([h])
            fixed: list[tuple[float, dict[int, int]]] = [(0.0, {})]
            fixed += [(float(np.mean([h[0] for h in g])), {h[1]: h[2] for h in g}) for g in groups]
            fixed.append((1.0, {}))
            left = start
            for (u0, _), (u1, on) in zip(fixed[:-1], fixed[1:]):
                n = max(1, int(np.ceil((u1 - u0) * length / self.h - _COINCIDENT)))
                if any(frozenset((left[k][1], on.get(kk, stop[k][1] if u1 >= 1.0 else -1))) in sides
                       for k, kk in ((0, 0), (-1, len(lines) - 1))):
                    n = 1       # along one side of a loop element (BG-155)
                for c in range(1, n + 1):
                    u = u0 + (u1 - u0) * c / n
                    if c == n and u1 >= 1.0:
                        if last:
                            names.append(("end", 1))
                        right = stop
                    else:
                        at = ends[0] + u * (ends[1] - ends[0])
                        on_face = {kk: held(side, float(at[kk, 0])) for kk, side in ((0, 0), (len(lines) - 1, -1))}
                        if c == n:
                            on_face.update(on)
                        right = column(("own", len(names)), [float(x) for x in lines], [float(v) for v in at[:, 0]],
                                       {kk: i for kk, i in on_face.items() if i is not None}, at[:, 1])
                    self._band_cell(run, e, m, b, left, right)
                    left = right
            for row in (start, stop):
                for x, i in row:
                    if self.host[i] == run.name and lines[0] - _COINCIDENT <= x <= lines[-1] + _COINCIDENT:
                        self._keep_band(i, b, x)
            start = stop
        self._web_names[wn] = (run.name, names, list(w["ids"]) + list(range(len(w["ids"]), 4 * len(w["ids"]) + 8)))

    def _keep_band(self, node: int, b: dict, x: float) -> None:
        """The band a node on a change of stack is recorded in: one where it is on a row line."""
        def on_line(band: dict) -> bool:
            own = self._lines(band["layers"])[0]
            return bool(np.min(np.abs(own - x)) <= _COINCIDENT)

        old = self._band_nodes.get(node)
        if old is None or (on_line(b) and (not on_line(old[0]) or _total(b["layers"]) > _total(old[0]["layers"]))):
            self._band_nodes[node] = (b, x)

    def _band_cell(self, run: Any, e: np.ndarray, m: np.ndarray, b: dict, left: list[tuple[float, int]],
                   right: list[tuple[float, int]]) -> None:
        """One column of a band's elements between two rows of nodes, row by row."""
        lines, rows = b["lines"], b["rows"]
        for r in range(len(lines) - 1):
            ln = _between([x for x, _ in left], float(lines[r]), float(lines[r + 1]))
            rn = _between([x for x, _ in right], float(lines[r]), float(lines[r + 1]))
            row = sum(1 for q in range(r) if rows[q] is rows[r])
            for i, j, *_ in _fan([f for _, f in ln], [f for _, f in rn]):
                c = [_nearest(left, ln[i[0]][0]), _nearest(left, ln[i[1]][0]),
                     _nearest(right, rn[j[1]][0]), _nearest(right, rn[j[0]][0])]
                self.add(c, [None] * 4, run.name, run.kind, rows[r], e, m, row)

    # --------------------------------------------------------------- cells
    def _core_triangles(self, ring: np.ndarray, tris: np.ndarray) -> np.ndarray:
        """Without the triangles of no area that lie along a web's face past a short layer in it.

        The face is one line on both sides of the layer, so three nodes of the ring on it
        can make a triangle outside the ring; its sides are then sides of the ring that a
        triangle inside already has.
        """
        ids = np.argmin(np.linalg.norm(tris[:, :, None, :] - ring[None, None], axis=-1), axis=-1)
        near = np.linalg.norm(tris - ring[ids], axis=-1) <= _COINCIDENT
        ids = np.where(near, ids, -1)
        n = len(ring)
        use: dict[frozenset[int], int] = {}
        sides = []
        for t in ids.tolist():
            on = [frozenset((a, b)) for a, b in zip(t, [*t[1:], t[0]])
                  if a >= 0 and b >= 0 and (a - b) % n in (1, n - 1)]
            sides.append(on)
            for side in on:
                use[side] = use.get(side, 0) + 1
        u, v = tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]
        area = np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
        flat = area <= _FLAT * np.max(np.sum(np.stack([u, v, u - v]) ** 2, axis=2), axis=0)
        keep = [not (flat[q] and any(use[side] > 1 for side in sides[q])) for q in range(len(tris))]
        return np.asarray(tris[np.asarray(keep, bool)])

    # --------------------------------------------------------------- result
    def _after_walls(self) -> None:
        """Refuse a wall element that is inside out, with its margin (decision 0050 rule 8)."""
        self._straighten_tip()
        for q in range(len(self.el)):
            jac = self._jacobian(q)
            if not jac > 0.0:
                c = np.mean([self.nodes[i] for i in self.el[q]], axis=0)
                raise ValueError(f"section_solid_mesh: the extents turn an element of {self.el_region[q]!r}, layer "
                                 f"{self.el_layer[q]!r}, inside out at ({c[0]:.6g}, {c[1]:.6g}) (margin {jac:.3g} m²); a "
                                 "layer's edge is too close to a corner, a web or another edge for its thickness")

    def _jacobian(self, q: int) -> float:
        return _min_jacobian(np.asarray([self.nodes[i] for i in self.el[q]]), self.el_kind[q])

    def _straighten_tip(self) -> None:
        """Give the triangles at a pinched trailing edge straight sides where a curved one folds them.

        The mid-line ends a wall thickness short of the tip of the outer mould line, so half-way
        along the mid-line is less than half-way along the outer line; where the last column is
        close to the end it is less than a quarter, and the mid-side node folds its triangle
        (BG-156).
        """
        tips = {i for i, name in enumerate(self.column_names) if name == ("tip",)}
        tip = {node for key, node in self.node_key.items() if key[0] == "loop" and key[1] in tips}
        if self.order != 2 or not tip:
            return
        at_tip = [q for q, el in enumerate(self.el) if tip & set(el)]
        if all(self._jacobian(q) > 0.0 for q in at_tip):
            return
        for (a, b), mid in self.mid.items():
            if a in tip or b in tip:
                self.nodes[mid] = 0.5 * (self.nodes[a] + self.nodes[b])
                self.straight_mid.add(mid)

    def _share(self, lay: _Layer, whole: dict[str, float]) -> float:
        return float(lay.share) if isinstance(lay, _ExtentLayer) else super()._share(lay, whole)

    def _node_records(self) -> tuple:
        names, t, stack_id, entry, frac, scale, stacks, outward, feet = super()._node_records()
        run = list(names)
        stacks = list(stacks)
        index = {s: k for k, s in enumerate(stacks)}

        def sid(layers: Sequence[_Layer]) -> int:
            s = tuple((lay.key, self._share(lay, {})) for lay in layers)
            if s not in index:
                index[s] = len(stacks)
                stacks.append(s)
            return index[s]

        def place(layers: Sequence[_Layer], lines: np.ndarray, d: float) -> tuple[int, float]:
            j = int(np.clip(np.searchsorted(lines, d + _COINCIDENT, side="right") - 1, 0, len(layers) - 1))
            return j, float(np.clip((d - lines[j]) / max(float(lines[j + 1] - lines[j]), _TINY), 0.0, 1.0))

        # a node on the medial axis is as near one side's mid-line as the other's, and the
        # sides' stacks can differ: in the wedge a node is read on the column it was made on
        L = self.loop.length
        wedge = [(self.wedge[0], self.wedge[2]), *self._wedge_open] if self.wedge_pairs else []
        for node, host in enumerate(self.host):
            a = float(self.na[node])
            if host != "loop" or not run[node] or node in self.straight_mid or self.loop.is_corner(a) or \
                    not any((a - lo + self.merge) % L <= (hi - lo) % L + 2.0 * self.merge for lo, hi in wedge):
                continue
            k = self.loop.run_index(a)
            layers = self.present(k, a)
            lines = self.depths(k, a, layers, self._medial_scale(a))[:: self.rows]
            pts = self.loop.pts[k]
            along = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))])
            run[node] = self.loop.runs[k].name
            t[node] = float(np.interp(self._on_run(k, a), along, self.loop.tt[k]))
            entry[node], frac[node] = place(layers[::-1], lines, 0.5 * self.loop.gauge_at(a) - float(self.nn[node]))
            stack_id[node] = sid(layers[::-1])
            scale[node] = self._medial_scale(a)

        # a node on a stack change belongs to the side it is a row line of (to the thicker one of two)
        M = len(self.stations)
        cols = {i for i, a in enumerate(self.stations) if any(self._away(a, b) <= self.loop.tol for b in self._edges)}
        edge_of = {i: self._edge_ends(self.stations[i]) for i in cols}
        node_edge: list[tuple[int, int, int]] = []
        self._loop_at = {i: (int(k[1]), float(k[2])) for k, i in self.node_key.items() if k[0] == "loop"}
        for key, node in self.node_key.items():
            if key[0] == "loop":
                pair = [self._loop_at[node]]
            elif key[0] == "mid" and all(q in self._loop_at for q in key[1:]):
                pair = [self._loop_at[q] for q in key[1:]]
            else:
                continue
            i = pair[0][0]
            if i not in cols or any(p[0] != i for p in pair) or not run[node]:
                continue
            d = float(np.mean([p[1] for p in pair]))
            best: tuple[tuple[int, float], Any] | None = None
            for q in (i - 1, i):
                k, _, layers, _ = self._seg_layers[q % M]
                lines = self.depths(k, self.stations[i], layers, self.scale[i])
                if d > lines[-1] + _COINCIDENT:
                    continue
                on = sum(1 for p in pair if bool(np.min(np.abs(lines - p[1])) <= _COINCIDENT))
                rank = (on, float(lines[-1]))
                if best is None or rank > best[0]:
                    best = (rank, (layers[::-1], lines[:: self.rows]))
            if best is None:
                continue
            layers, lines = best[1]
            entry[node], frac[node] = place(layers, lines, d)
            stack_id[node] = sid(layers)
            full = float(sum(lay.law(self._on_run(self.loop.run_index(self.stations[i]), self.stations[i]))
                             if getattr(lay, "law", None) else lay.thickness for lay in layers))
            scale[node] = min(1.0, float(lines[-1]) / max(full, _TINY))
            node_edge += [(int(node), *edge) for edge in edge_of[i][:1]]
        # the nodes of a web of several stacks, each in its own band
        bands = {w["run"].name: w for w in self._web_info if "bands" in w}
        kept = self._band_nodes
        for node, host in enumerate(self.host):
            if host not in bands or not run[node]:
                continue
            w = bands[host]
            x, s = float(self.nn[node]), float(self.na[node])
            b = kept[node][0] if node in kept else next((b for b in w["bands"] if b["u"] <= s <= b["v"]), w["bands"][-1])
            lines = self._lines(b["layers"])[0][:: self.rows]
            entry[node], frac[node] = place(b["layers"], lines, x)
            stack_id[node] = sid(b["layers"])
            if node in kept:
                at = float(kept[node][0]["u"] if abs(s - kept[node][0]["u"]) < abs(s - kept[node][0]["v"])
                           else kept[node][0]["v"])
                node_edge += [(int(node), p.index, end) for p in self._web_placed[host] for end in (0, 1)
                              if abs((p.x1 if end else p.x0) - at) <= self.merge][:1]
        own_feet = [f for f in feet if f[1] not in bands]
        for name, w in bands.items():
            length = float(w["bands"][-1]["v"])
            for f in (f for f in feet if f[1] == name):
                b = w["bands"][-1 if f[2] > 0.5 else 0]
                x = float((self.nodes[f[0]] - w["w0"]) @ w["m"])
                j, u = place(b["layers"], self._lines(b["layers"])[0][:: self.rows], x)
                own_feet.append((f[0], name, float(np.clip(f[2], 0.0, 1.0)) if length else 0.0, sid(b["layers"]), j, u))
        self._node_edge = tuple(sorted(set(node_edge)))
        return tuple(run), t, stack_id, entry, frac, scale, tuple(stacks), outward, tuple(own_feet)

    def _edge_ends(self, a: float) -> list[tuple[int, int]]:
        """The extents that end at loop position ``a``: ``(index in extents, end)``."""
        k = self.loop.run_index(a)
        x = self._on_run(k, a)
        return [(p.index, end) for p in self._placed[k] for end in (0, 1)
                if abs((p.x1 if end else p.x0) - x) <= 2.0 * self.loop.tol]

    def _result(self) -> SectionSolidMesh:
        mesh = super()._result()
        return dataclasses.replace(mesh, wall_stacks=tuple(self.wall_stacks), element_stack=np.asarray(self.el_stack, int),
                                   extents=self.extents, node_edge=self._node_edge)
