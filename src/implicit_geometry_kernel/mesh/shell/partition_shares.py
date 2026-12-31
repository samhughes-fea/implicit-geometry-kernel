"""The share of each partition an element covers, where a mesh line is not on the partitions' edge (R9.42).

The mesher puts a mesh line on its neighbour where the strip between them is
narrower than a tenth of the local element edge (decision 0052, rule 1). The
strip then has no elements of its own: the elements beside it cover it, and
carry their own partition's name. These functions measure what each element
covers, so that the strip's wall and layers are carried at its share of the
element and nothing of a partition is lost at a coarse element size.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.mesh.shell.partition_mesh import prefetch_shell_graphs, shell_graph_at
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

#: A share of an element this small is none: the arc positions of two nodes on one
#: line differ by rounding only.
_NO_SHARE = 1e-9


#: The levels a bay is cut at where its two rows do not have the same partitions: the
#: layout changes inside the bay.
_LEVELS = 8
#: Halvings of the step between two of those levels that do not have the same partitions:
#: halfway between the last two stands for 1/1024 of the bay, within the fidelity tolerance.
_HALVINGS = 6
#: Part of a change of width that is left in one half of the step where the width jumps. A
#: width that changes evenly leaves half of it, a jump all of it.
_JUMP = 0.75


def _clip(poly: list[tuple[float, float]], a: float, b: float, c: float) -> list[tuple[float, float]]:
    """The part of a convex polygon ``(x, y)`` where ``a * x + b * y + c >= 0``."""
    out: list[tuple[float, float]] = []
    for q, (x1, y1) in enumerate(poly):
        x0, y0 = poly[q - 1]
        d0, d1 = a * x0 + b * y0 + c, a * x1 + b * y1 + c
        if (d0 < 0.0) != (d1 < 0.0):
            w = d0 / (d0 - d1)
            out.append((x0 + w * (x1 - x0), y0 + w * (y1 - y0)))
        if d1 >= 0.0:
            out.append((x1, y1))
    return out


def _overlap(element: tuple[float, float, float, float], strip: tuple[float, float, float, float]) -> float:
    """Mean width, over one slab of span, of an element on a strip (R9.42).

    Each is ``(lo, hi)`` of the loop's arc at the slab's root level and ``(lo,
    hi)`` at its tip level, with straight edges between: the area the two
    trapezoids share, over the slab's height.
    """
    e0, e1, f0, f1 = element
    s0, s1, t0, t1 = strip
    if max(s1, t1) <= min(e0, f0) or min(s0, t0) >= max(e1, f1):
        return 0.0
    poly = [(e0, 0.0), (e1, 0.0), (f1, 1.0), (f0, 1.0)]
    poly = _clip(poly, 1.0, -(t0 - s0), -s0)  # arc >= the strip's lower edge at this height
    poly = _clip(poly, -1.0, t1 - s1, s1) if poly else poly
    if len(poly) < 3:
        return 0.0
    x = np.array([q[0] for q in poly])
    y = np.array([q[1] for q in poly])
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def _turn(arc: np.ndarray, ring: float) -> np.ndarray:
    """``arc`` on the turn of the loop within half a ring of zero."""
    return arc if ring <= 0.0 else (arc + 0.5 * ring) % ring - 0.5 * ring


@dataclass(frozen=True)
class _Slab:
    """An element between two levels of its bay: ``(first point's arc, lo, hi)`` on the loop at each, and the height."""

    low: float
    high: float
    at_low: tuple[float, float, float]
    at_high: tuple[float, float, float]
    height: float


class _Bays:
    """The skin loop's partitions over the bays of a mesh, level by level (R9.42)."""

    def __init__(self, mesh, geo) -> None:
        self.geo = geo
        self.stations = np.asarray(sorted({float(z) for z in mesh.stations}), float)
        self._cut: dict[float, tuple[dict, float, dict]] = {}
        self._edges: dict[float, list[tuple]] = {}
        self._levels: dict[int, list[float]] = {}
        nodes = np.asarray(mesh.nodes, float)
        origin = tuple(getattr(mesh, "node_origin", ()))
        self.inside: dict[int, set[float]] = {}  # bay -> the z of the nodes inside it
        bay = tuple(getattr(mesh, "bay", ()))
        for i, conn in enumerate(mesh.elements if len(bay) == len(mesh.elements) else ()):
            if mesh.surface[i] == "skin":
                for k in conn:
                    if len(origin) > k and origin[k] == "transition":
                        self.inside.setdefault(int(bay[i]), set()).add(float(nodes[k, 2]))

    def cut(self, z: float) -> tuple[dict, float, dict]:
        """``(intervals, ring, runs)`` of the skin loop at ``z``."""
        if z not in self._cut:
            graph = shell_graph_at(self.geo, z)
            every = graph.arc_intervals()
            loop = {r.name: every[r.name] for r in graph.loop}
            self._cut[z] = (loop, max((a1 for _a0, a1 in loop.values()), default=0.0), {r.name: r for r in graph.loop})
        return self._cut[z]

    def changes(self, bay: int) -> bool:
        """Whether the layout changes in the bay, by its two rows and the section half-way between them.

        The rows alone do not say it: a layout can change just before a row and be back on it, and a row
        where a member ends still has it (BG-143, BG-281). Nor do the names: where a web ends, a cap can be a tenth
        as wide on the row as just before it. With one layout each partition is half-way as wide as the mean of its
        widths on the rows.
        """
        z0, z1 = float(self.stations[bay]), float(self.stations[bay + 1])
        (at0, ring, _r0), (at, _ring, _r), (at1, _ring1, _r1) = (self.cut(z) for z in (z0, 0.5 * (z0 + z1), z1))
        if not set(at0) == set(at) == set(at1):
            return True
        return any(abs((a1 - a0) - 0.5 * (at0[n][1] - at0[n][0] + at1[n][1] - at1[n][0])) > DEFAULT_TOLERANCES.fidelity * ring
                   for n, (a0, a1) in at.items())

    def _moved(self, low: float, high: float) -> float:
        """The largest change of a partition's width between two levels, in loop lengths; infinite where a name changes."""
        (at, ring, _runs), (there, _ring, _runs_there) = self.cut(low), self.cut(high)
        if set(at) != set(there):
            return math.inf
        widths = (abs((there[name][1] - there[name][0]) - (a1 - a0)) for name, (a0, a1) in at.items())
        return max(widths, default=0.0) / ring if ring > 0.0 else 0.0

    def steps(self, bay: int) -> list[float]:
        """The equal steps of a bay whose layout changes, and the nodes inside it."""
        z0, z1 = float(self.stations[bay]), float(self.stations[bay + 1])
        side = min(DEFAULT_TOLERANCES.solve, 0.25 * (z1 - z0))
        inside = {z for z in self.inside.get(bay, ()) if z0 + side < z < z1 - side}
        return sorted({float(z) for z in np.linspace(z0 + side, z1 - side, _LEVELS + 1)} | inside)

    def levels(self, bay: int) -> list[float]:
        """The span positions the bay is read at, root to tip.

        Its two rows and the positions of the nodes inside it; and, where the
        layout changes (:meth:`changes`), :data:`_LEVELS` equal steps from
        just past the root row to just short of the tip row, the bay's own
        layouts (a row where a member ends still has it, BG-143), and the two
        sides of each place between two steps where the layout changes.
        """
        z0, z1 = float(self.stations[bay]), float(self.stations[bay + 1])
        if bay in self._levels:
            return self._levels[bay]
        if not self.changes(bay):
            found = sorted({z0, z1, *self.inside.get(bay, ())})
        else:
            found = self.steps(bay)
            steps = set(found)
            for low, high in zip(found[:-1], found[1:]):
                for _ in range(_LEVELS):  # one step can hold several changes
                    sides = self._change(low, high)
                    if not sides:
                        break
                    steps.update(sides)
                    low = sides[1]
            found = sorted(steps)
        self._levels[bay] = found
        return found

    def _change(self, low: float, high: float) -> tuple[float, ...]:
        """The two sides of the first change of layout between two levels, or nothing where there is none.

        A partition of the same name on both can have jumped in width between them. A jump keeps its
        size when the step is halved, where a width that narrows along the span does not.
        """
        whole = self._moved(low, high)
        if whole <= DEFAULT_TOLERANCES.fidelity:
            return ()
        for _ in range(_HALVINGS):
            mid = 0.5 * (low + high)
            root = self._moved(low, mid)
            half = root if math.isinf(root) else max(root, self._moved(mid, high))
            if half < _JUMP * whole:
                return ()
            whole = half
            low, high = (low, mid) if root == half else (mid, high)
        return low, high

    def _run_edges(self, z: float) -> list[tuple]:
        """Per run of the loop at ``z``: its arc on the loop and its edges' starts, vectors, lengths and arcs."""
        if z not in self._edges:
            loop, _ring, runs = self.cut(z)
            out = []
            for name, run in runs.items():
                p = np.asarray(run.points, float)[:, :2]
                d = np.diff(p, axis=0)
                length = np.linalg.norm(d, axis=1)
                out.append((loop[name][0], p[:-1], d, length, np.r_[0.0, np.cumsum(length)][:-1]))
            self._edges[z] = out
        return self._edges[z]

    def arc(self, z: float, xy: np.ndarray, along: np.ndarray | None = None) -> float:
        """The loop arc at level ``z`` of the loop's point nearest ``xy``.

        ``along`` is a direction in the section: only the parts of the loop that run that way count, so on a
        thin section the foot is not found on the other side's skin.
        """
        from implicit_geometry_kernel.mesh.shell.fields import _foot_arc

        loop, _ring, runs = self.cut(z)
        if along is not None:
            near = (np.inf, 0.0)
            for first, starts, d, length, before in self._run_edges(z):
                keep = (length > 0.0) & (d @ along > 0.0)
                if keep.any():
                    a, d, size = starts[keep], d[keep], length[keep]
                    w = np.clip(np.einsum("ij,ij->i", xy - a, d) / size**2, 0.0, 1.0)
                    dist = np.linalg.norm(a + w[:, None] * d - xy, axis=1)
                    k = int(np.argmin(dist))
                    if dist[k] < near[0]:
                        near = (float(dist[k]), first + float(before[keep][k] + w[k] * size[k]))
            if np.isfinite(near[0]):
                return near[1]
        best = (np.inf, 0.0)
        for name, run in runs.items():
            if len(run.points) >= 2:
                dist, foot = _foot_arc(run.points, xy)
                if dist < best[0]:
                    best = (dist, loop[name][0] + foot)
        return float(best[1])

    def along(self, points: np.ndarray, arcs: np.ndarray) -> np.ndarray:
        """The section direction in which the loop's arc grows under an element, read on its most chordwise edge."""
        d = np.roll(points, -1, axis=0) - points
        k = int(np.argmax(np.linalg.norm(d[:, :2], axis=1) / np.linalg.norm(d, axis=1)))
        ring = self.cut(float(points[k, 2]))[1]
        grows = float(_turn(np.array([arcs[(k + 1) % len(arcs)] - arcs[k]]), ring)[0]) > 0.0
        return d[k, :2] if grows else -d[k, :2]

    def run(self, bay: int, name: str):
        """``(run, z)`` of partition ``name`` at the first level of the bay that has it; ``run`` is ``None`` if none has."""
        for z in self.levels(bay):
            found = self.cut(z)[2].get(name)
            if found is not None:
                return found, z
        return None, float(self.stations[bay])

    def slabs(self, bay: int, points: np.ndarray, arcs: np.ndarray) -> list[_Slab]:
        """The element with corners ``points``, cut at the bay's levels (R9.42).

        At a level it covers the loop's arc between the feet of the points where its edges cross the
        level, the partitions cover theirs, and between two levels both run straight. Where two levels
        do not have the same partitions each is held to halfway.

        ``arcs`` are the corners' own places on the loop. They tell which way it runs under the
        element (:meth:`along`), so that near a thin tip no foot is found on the other side's skin.
        """
        along = self.along(points, arcs)
        z = points[:, 2]
        levels = self.levels(bay)
        lo_z, hi_z = float(z.min()), float(z.max())
        spans: list[tuple[float, float, float] | None] = []
        for q, level in enumerate(levels):
            # the first and last level stand for the bay's rows
            at = lo_z if q == 0 else hi_z if q == len(levels) - 1 else level
            if not lo_z <= at <= hi_z:
                spans.append(None)
                continue
            crossing = []
            for k in range(len(points)):
                a, b = points[k], points[(k + 1) % len(points)]
                if min(a[2], b[2]) <= at <= max(a[2], b[2]):
                    w = 0.0 if b[2] == a[2] else (at - a[2]) / (b[2] - a[2])
                    crossing += [a[:2] + w * (b[:2] - a[:2])] if b[2] != a[2] else [a[:2], b[:2]]
            feet = np.array([self.arc(level, xy, along) for xy in crossing])
            ring = self.cut(level)[1]
            # arcs are read from the element's own first point, so a loop whose start moves
            # between two levels (a closure that ends) moves nothing here
            rel = _turn(feet - feet[0], ring)
            spans.append((float(feet[0]), float(rel.min()), float(rel.max())))
        out: list[_Slab] = []
        for q in range(len(levels) - 1):
            ea, eb = spans[q], spans[q + 1]
            if ea is None or eb is None:
                continue
            za = lo_z if q == 0 else levels[q]
            zb = hi_z if q == len(levels) - 2 else levels[q + 1]
            if zb - za <= 0.0:
                continue
            if set(self.cut(levels[q])[0]) == set(self.cut(levels[q + 1])[0]):
                out.append(_Slab(levels[q], levels[q + 1], ea, eb, zb - za))
            else:  # each level's partitions, and the element as it stands there, held to halfway
                out.append(_Slab(levels[q], levels[q], ea, ea, 0.5 * (zb - za)))
                out.append(_Slab(levels[q + 1], levels[q + 1], eb, eb, 0.5 * (zb - za)))
        return out

    def area_on(self, slabs: Sequence[_Slab], name: str, window=None) -> float:
        """Area (loop arc times span) of a cut element on partition ``name``.

        ``window(z, runs)`` gives the part of the partition's ``t`` that counts at a level, all of it if
        ``None``: with a layer's edges there it is the layer's area on the element (R9.38).
        """
        total = 0.0
        for slab in slabs:
            low, ring_a, runs_a = self.cut(slab.low)
            if name not in low:
                continue
            high, ring_b, runs_b = self.cut(slab.high)
            (a0, a1), (b0, b1) = low[name], high[name]
            (ref_a, e0, e1), (ref_b, f0, f1) = slab.at_low, slab.at_high
            s0 = float(_turn(np.array([a0 - ref_a]), ring_a)[0])
            # the same turn of the loop at both levels: the one nearest the root level's, as a part of
            # each level's own loop, since near a tip the loop can halve inside a bay (BG-281)
            part = s0 / ring_a
            t0 = ring_b * (part + float(_turn(np.array([(b0 - ref_b) / ring_b - part]), 1.0)[0]))
            (u0, u1), (v0, v1) = ((0.0, 1.0),) * 2 if window is None else (
                window(slab.low, runs_a), window(slab.high, runs_b))
            for turn in (0.0, -1.0):  # a partition longer than half the loop reaches the element from behind
                s, t = s0 + turn * ring_a, t0 + turn * ring_b
                total += slab.height * _overlap((e0, e1, f0, f1), (
                    s + u0 * (a1 - a0), s + u1 * (a1 - a0), t + v0 * (b1 - b0), t + v1 * (b1 - b0)))
        return total

    def shares(self, bay: int, points: np.ndarray, arcs: np.ndarray) -> dict[str, float]:
        """Each partition's share of the area of the element with corners ``points`` (R9.42)."""
        slabs = self.slabs(bay, points, arcs)
        whole = sum(0.5 * ((s.at_low[2] - s.at_low[1]) + (s.at_high[2] - s.at_high[1])) * s.height for s in slabs)
        if not whole > 0.0:
            return {}
        on = {name: self.area_on(slabs, name) for name in dict.fromkeys(n for s in slabs for n in self.cut(s.low)[0])}
        return {name: area / whole for name, area in on.items() if area > 0.0}


def partition_shares(mesh, geo, bays: _Bays | None = None) -> tuple[tuple[tuple[str, float], ...], ...]:
    """Per element, the partitions it covers and the share of its area on each (R9.42).

    An element's edge along a station is an interval of the skin loop's arc
    there (:attr:`ShellMesh.node_arc`), and the section's partitions tile that
    arc (``ShellGraph.arc_intervals``). The share of a partition is the length
    of the element's edges on it over the length of the edges, summed over the
    element's stations: its share of the element's area where the partitions'
    edges run straight between the two stations, as the mesh's own lines do.

    In a bay whose two rows do not have the same partitions the layout
    changes inside the bay, and the root row's partitions are not the bay's.
    Every skin element of such a bay is cut at levels of the bay instead and
    measured on the partitions of each (:class:`_Bays`).

    An element of a count change, with a node between the two rows, is cut at
    the rows and at the bay's inside nodes.

    Only a skin element with every node on the loop is measured. Every other
    element (a web's, a rib's) is wholly its own partition's.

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
    out: list[tuple[tuple[str, float], ...]] = list(own)
    bays = _Bays(mesh, geo) if bays is None else bays
    n_bays = stations.size - 1
    # the cuts between the rows, built together where the mesher runs a pool
    prefetch_shell_graphs(geo, [0.5 * (a + b) for a, b in zip(stations[:-1], stations[1:])])
    prefetch_shell_graphs(geo, [z for b in range(n_bays) if bays.changes(b) for z in bays.steps(b)])
    in_bay = tuple(getattr(mesh, "bay", ()))

    def others_first(i: int, shares: Mapping[str, float]) -> None:
        part = mesh.partition[i]
        # a mesh line is straight between two rows and a partition's edge need not be: a share
        # under the fidelity tolerance is that chord error, not a strip the element covers
        others = sorted(((s, name) for name, s in shares.items()
                         if name != part and s > DEFAULT_TOLERANCES.fidelity), reverse=True)
        if others:
            rest = sum(s for s, _name in others)
            left = 1.0 - rest
            if left <= DEFAULT_TOLERANCES.fidelity:  # nor is its own partition's: the others hold it all
                left, others = 0.0, [(s / rest, name) for s, name in others]
            out[i] = ((part, left),) + tuple((name, s) for s, name in others)

    for i in range(n):
        if mesh.surface[i] != "skin":
            continue
        conn = [int(k) for k in mesh.elements[i]]
        if any(host[k] != "loop" for k in conn):
            continue
        row = np.argmin(np.abs(stations[None, :] - nodes[conn, 2][:, None]), axis=1)
        on_rows = not np.any(np.abs(stations[row] - nodes[conn, 2]) > DEFAULT_TOLERANCES.coincident)
        bay = int(in_bay[i]) if len(in_bay) == n else -1
        if 0 <= bay < n_bays and (bays.changes(bay) or not on_rows):
            # a bay whose layout changes, every element of it cut level by level; or a count
            # change's own element, cut at the rows and at its inside nodes (BG-281)
            others_first(i, bays.shares(bay, nodes[conn], arc[conn]))
            continue
        if not on_rows:
            continue
        part = mesh.partition[i]
        on: dict[str, float] = {}
        edges = 0.0
        for j in sorted(set(row.tolist())):
            a = arc[[k for k, r in zip(conn, row) if r == j]]
            if a.size < 2:
                continue
            loop, ring, _runs = bays.cut(float(stations[j]))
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


def with_shared_walls(mesh, geo, sub_partitions: Sequence = ()):
    """``mesh`` with the wall of every element that covers a second partition shared between them (R9.42).

    Each such element takes :func:`shared_wall` of its own wall and the walls the
    other partitions have in the section at the element's owning station, and the
    mesh records the shares (:attr:`ShellMesh.partition_shares`). A mesh whose
    elements are each wholly on their own partition is returned as it is. A wall
    whose layers are not one thickness each (the trailing-edge closure's bonded
    skins) is not shared: its share goes to the element's own partition, and an
    element of the closure keeps its own wall whole. A ``fallback`` event counts
    these elements and gives the largest share left out.

    In a bay a band's window ends inside, close to a row it shares, each wall is the one at the
    element's own side of the end, or both at their shares of its span (R9.46).

    Parameters
    ----------
    mesh : ShellMesh
        A shell mesh with its node records.
    geo : BladeGeometry
        The blade the mesh was built from.
    sub_partitions : collections.abc.Sequence
        The bands the mesh was built with.

    Returns
    -------
    ShellMesh
        ``mesh`` itself, or a new mesh with the shared walls.
    """
    from dataclasses import replace

    from implicit_geometry_kernel.mesh.shell.span_walls import SpanEnds

    bays = _Bays(mesh, geo)
    shares = list(partition_shares(mesh, geo, bays))
    mixed = [i for i, s in enumerate(shares) if len(s) > 1]
    ends = SpanEnds(mesh, geo, sub_partitions) if sub_partitions else None
    beside = frozenset(ends.beside) if ends is not None else frozenset()
    if not mixed and not beside:
        return mesh
    thickness = np.array(mesh.thickness, float, copy=True)
    eccentricity = np.array(mesh.eccentricity, float, copy=True)
    layers = list(mesh.layers)
    layer_t = list(mesh.layer_thicknesses)
    owner = tuple(getattr(mesh, "wall_z", ())) or tuple(getattr(mesh, "owner_z", ())) or tuple(mesh.z0)
    runs: dict[float, dict] = {}
    unshared: list[tuple[int, float]] = []  # (element, the share of it on other partitions)
    if ends is not None:
        for i in ends.beside:
            thickness[i], eccentricity[i], layers[i], layer_t[i] = ends.wall(
                i, mesh.partition[i], float(owner[i]),
                (float(thickness[i]), float(eccentricity[i]), tuple(layers[i]), tuple(layer_t[i])))
    for i in mixed:
        z = float(owner[i])
        if z not in runs:
            runs[z] = {r.name: r for r in shell_graph_at(geo, z).loop}
        walls = {mesh.partition[i]: (thickness[i], eccentricity[i], tuple(layers[i]), tuple(layer_t[i]))}
        for name, _s in shares[i][1:]:
            run, at = runs[z].get(name), z
            if run is None:  # not at the element's owning station: the level of its bay that has it
                run, at = bays.run(int(mesh.bay[i]), name)
            if run is None:
                walls = {}
                break
            walls[name] = (run.thickness, run.eccentricity_m, tuple(run.layers), tuple(run.layer_thicknesses_m))
            if ends is not None and i in beside:
                walls[name] = ends.wall(i, name, at, walls[name])
        if not walls:
            continue
        # a wall whose layers are not one thickness each (the trailing-edge closure's bonded skins)
        # cannot be stacked with another: its share goes to the element's own partition, and an
        # element whose own wall is such a wall keeps it whole
        stacks = {name for name, wall in walls.items() if len(wall[2]) == len(wall[3])}
        if len(stacks) < len(walls):
            own = mesh.partition[i]
            kept = tuple((name, s) for name, s in shares[i][1:] if own in stacks and name in stacks)
            before = float(shares[i][0][1])
            shares[i] = ((own, max(1.0 - sum(s for _n, s in kept), 0.0)), *kept)
            unshared.append((i, float(shares[i][0][1]) - before))
            if not kept:
                continue
        thickness[i], eccentricity[i], layers[i], layer_t[i] = shared_wall(shares[i], walls)
    if unshared:
        from implicit_geometry_kernel.provenance import emit_event

        worst = max(unshared, key=lambda item: item[1])
        emit_event("fallback", "mesh.shell.partition_shares",
                   "elements take their own wall for the share of a second partition whose wall has layers "
                   "that are not one thickness each (the trailing-edge closure)",
                   elements=len(unshared), largest_share=worst[1], partition=mesh.partition[worst[0]])
    return replace(mesh, thickness=thickness, eccentricity=eccentricity, layers=tuple(layers),
                   layer_thicknesses=tuple(layer_t), partition_shares=tuple(shares))


__all__ = ["partition_shares", "shared_wall", "with_shared_walls"]
