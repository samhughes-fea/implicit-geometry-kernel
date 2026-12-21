"""Physical section charts and conforming local graphs for the BG-127 trial."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from implicit_geometry_kernel.blade.skeleton import run_point_at
from implicit_geometry_kernel.mesh.shell.fields import _foot_arc
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES
from _shared.shell_chart_figures import _phase, section_chart
from _shared.shell_patch_audit import edges, key

TOL = DEFAULT_TOLERANCES.coincident


class TrialBlocked(ValueError):
    """The selected exterior or measured geometry precludes this construction."""


def material(run):
    # A foot splits a host name and gauges vary with z. Resolve the actual run
    # and its gauge on each physical cut, using this identity only for tracing.
    return (run.name.split(":")[0], run.skin_side or "")


class Section:
    """Arc coordinate between the two feet of an actual aft web, increasing PS to SS."""

    def __init__(self, cut, web):
        self.z = float(cut.z)
        graph = cut.shell_graph(include_solids=False)
        self.chart = section_chart(cut)
        self.iv = graph.arc_intervals()
        self.runs = sorted(graph.loop, key=lambda r: self.iv[r.name][0])
        feet = next((r for r in graph.webs if r.name == web), None)
        if feet is None:
            raise TrialBlocked(f"{web} absent at z={cut.z:.9f}")
        bounds = []
        for p in feet.points[[0, -1]]:
            distance, arc = min(
                (d, self.iv[r.name][0] + a) for r in self.runs for d, a in [_foot_arc(r.points, p[:2])]
            )
            if distance > TOL:
                raise TrialBlocked(f"Detached web foot at z={cut.z:.9f}")
            bounds.append(self.signed(arc))
        self.lo, self.hi = sorted(bounds)
        if self.lo > TOL or self.hi < -TOL or self.hi - self.lo <= TOL:
            raise TrialBlocked("The two web feet do not enclose the seam")
        self.width = self.hi - self.lo
        knots = [0.0, 1.0]
        for r in self.runs:
            q = self.q(self.iv[r.name][0])
            if TOL < q * self.width and TOL < (1 - q) * self.width:
                knots.append(q)
        knots = sorted(set(knots))
        self.bands = []
        for a, b in zip(knots, knots[1:]):
            run, _ = self.run((a + b) / 2)
            self.bands.append((a, b, material(run), run.name))

    def signed(self, arc):
        s = self.chart
        return _phase(arc, s.te, s.perimeter, -1) * s.perimeter

    def q(self, arc):
        return (self.signed(arc) - self.lo) / self.width

    def run(self, q):
        arc = (self.chart.te - self.lo - q * self.width) % self.chart.perimeter
        for r in self.runs:
            a, b = self.iv[r.name]
            if arc <= b and b > a:
                return r, np.clip((arc - a) / (b - a), 0.0, 1.0)
        raise TrialBlocked("Arc outside physical loop")

    def point(self, q):
        run, t = self.run(q)
        return run_point_at(run.points, t)


def cavity(geo, mesh, first, last):
    """Select the TE components enclosed by the same live web across the window."""
    rows = np.asarray(mesh.stations)
    graphs = [geo.section_at(float(z)).shell_graph(include_solids=False) for z in rows[first : last + 1]]
    common = set.intersection(*[{r.name for r in graph.webs} for graph in graphs])
    if not common:
        raise TrialBlocked("No common web to bound the cavity")

    def at(z, web):
        return Section(geo.section_at(float(z)), web)

    web = min(sorted(common), key=lambda w: at(rows[first], w).width)

    @lru_cache(None)
    def section(z):
        result = at(z, web)
        owners = [part[2] for part in result.bands]
        if len(owners) != len(set(owners)):
            raise TrialBlocked("Multiple distinct runs of one owner family inside the selected web bay")
        return result

    ids = []
    uv = {}
    for j in range(first, last):
        for i in np.flatnonzero((np.asarray(mesh.bay) == j) & (np.asarray(mesh.surface) == "skin")):
            cell = mesh.elements[i]
            qs = []
            for n in cell:
                if n not in uv:
                    z = float(mesh.nodes[n, 2])
                    uv[n] = (z, section(z).q(mesh.node_arc[n]))
                qs.append(uv[n][1])
            if min(qs) >= -1e-7 and max(qs) <= 1 + 1e-7:
                ids.append(int(i))
    if not ids:
        raise TrialBlocked("No skin cells inside the aft web")
    uses = defaultdict(list)
    for i in ids:
        for a, b in edges(mesh.elements[i]):
            uses[key(a, b)].append((a, b))
    external = [v[0] for v in uses.values() if len(v) == 1]
    exterior = {n for e in external for n in e}
    for n in exterior:
        z, q = uv[n]
        if min(abs(q), abs(q - 1)) < 1e-7:
            uv[n] = (z, float(q > 0.5))
        elif z not in (rows[first], rows[last]):
            raise TrialBlocked("Cavity boundary leaves the selected web between its end rows")
    nodes = {n for i in ids for n in mesh.elements[i]}
    interior = nodes - exterior
    for i, e in enumerate(mesh.elements):
        if mesh.surface[i] != "skin" and any(n in interior for n in e):
            raise TrialBlocked("Cavity contains an attached interior member")
    return web, section, ids, external, uv


def trace_slabs(section, rows, observations):
    """At a bounded jump use both one-sided cuts at the same abstract event row."""
    z0, z1 = rows[0], rows[-1]
    brackets = sorted(
        {
            tuple(e["bracket"])
            for e in observations
            if e["bracket"]
            and e["bracket"][1] >= z0
            and e["bracket"][0] <= z1
            and e["kind"] in ("adjacency", "physical_te")
        }
    )
    # Several named adjacencies can change in the same bisection bracket.
    breaks = {float(z): (float(z), float(z)) for z in rows}
    for lo, hi in brackets:
        touched = [z for z in rows if lo <= z <= hi]
        if len(touched) > 1:
            raise TrialBlocked("Event bracket contains multiple exterior rows")
        z = touched[0] if touched else (lo + hi) / 2
        a, b = breaks.get(z, (lo, hi))
        breaks[z] = min(lo, a), max(hi, b)
    stations = sorted(breaks)
    slabs = []
    for z, end in zip(stations, stations[1:]):
        left, right = breaks[z][1], breaks[end][0]
        if right <= left:
            raise TrialBlocked("Overlapping event brackets")
        zs = np.linspace(left, right, 9)
        cuts = [section(float(z)) for z in zs]
        signatures = [tuple(b[2] for b in s.bands) for s in cuts]
        if any(v != signatures[0] for v in signatures[1:]):
            raise TrialBlocked(f"Additional owner change inside [{left:.9f}, {right:.9f}] m")
        zs[[0, -1]] = z, end
        slabs.append((zs, cuts))
    return slabs


def point_key(z, q):
    return (round(float(z), 12), round(float(q), 10))


@dataclass
class Graph:
    faces: list
    lines: list
    exterior: dict
    owners: list


def build_graph(slabs, external, uv):
    """Union adjacent owner bands, retaining transverse interfaces and the original exterior nodes."""
    ext = {point_key(*uv[n]): n for edge in external for n in edge}
    if len(ext) != len({n for edge in external for n in edge}):
        raise TrialBlocked("Coincident exterior nodes")
    aliases = {}

    def limits(s):
        return np.array([b[0] for b in s.bands[1:]])

    for zs, secs, i in ((*slabs[0], 0), (*slabs[-1], -1)):
        z = point_key(zs[i], 0)[0]
        fixed = [p for p in ext if p[0] == z]
        for q in limits(secs[i]):
            nearest = min(fixed, key=lambda p: abs(p[1] - q))
            if abs(nearest[1] - q) * secs[i].width <= TOL:
                aliases[point_key(z, q)] = nearest
    for (lzs, left), (rzs, right) in zip(slabs, slabs[1:]):
        a, b = left[-1], right[0]
        lq, rq = limits(a), limits(b)
        if not len(lq) or not len(rq) or a.z == b.z:
            continue
        # Motion over the observation bracket is not a transverse edge.
        # Match mutual neighbours only within the one-sided travel estimate.
        lrate = abs((lq - limits(left[-2])) / (a.z - left[-2].z))
        rrate = abs((limits(right[1]) - rq) / (right[1].z - b.z))
        for i, x in enumerate(lq):
            k = int(np.argmin(abs(rq - x)))
            if np.argmin(abs(lq - rq[k])) != i:
                continue
            if abs(x - rq[k]) <= TOL / a.width + 2 * (b.z - a.z) * max(lrate[i], rrate[k]):
                mid = (x + rq[k]) / 2
                for q in (x, rq[k]):
                    aliases[point_key(rzs[0], q)] = point_key(rzs[0], mid)

    def point(z, q):
        p = point_key(z, q)
        return aliases.get(p, p)

    knots = defaultdict(set)
    for z, q in ext:
        knots[z].add(q)
    for zs, secs in slabs:
        for z, s in zip(zs, secs):
            for a, b, _, _ in s.bands:
                knots[point_key(z, 0)[0]].update([point(z, a)[1], point(z, b)[1]])
    tiles = defaultdict(set)

    def row(z, a, b):
        z, a = point(z, a)
        _, b = point(z, b)
        return [(z, q) for q in sorted(knots[z]) if a <= q <= b]

    for zs, secs in slabs:
        for z, Z, s, S in zip(zs, zs[1:], secs, secs[1:]):
            for (a, b, owner, _), (A, B, _, _) in zip(s.bands, S.bands):
                cycle = row(z, a, b) + row(Z, A, B)[::-1]
                boundary = tiles[owner]
                for e in edges(cycle):
                    if e[::-1] in boundary:
                        boundary.remove(e[::-1])
                    else:
                        boundary.add(e)
    adjacent = defaultdict(set)
    for boundary in tiles.values():
        for a, b in boundary:
            adjacent[a].add(b)
            adjacent[b].add(a)
    corners = set(ext)
    for p, nb in adjacent.items():
        if len(nb) != 2 or any(n[0] == p[0] for n in nb) and any(n[0] != p[0] for n in nb):
            corners.add(p)
    lines, index, faces, owners = [], {}, [], []
    for owner, boundary in tiles.items():
        following = dict(boundary)
        if len(following) != len(boundary):
            raise TrialBlocked("Owner component touches itself at an event")
        while following:
            start = next((p for p in sorted(following) if p in corners), None)
            if start is None:
                raise TrialBlocked("Closed interface has no identified corner")
            p = start
            face = []
            while True:
                chain = [p]
                while True:
                    p = following.pop(p)
                    chain.append(p)
                    if p in corners:
                        break
                backwards = chain[0] > chain[-1]
                ref = tuple(reversed(chain) if backwards else chain)
                if ref not in index:
                    index[ref] = len(lines) + 1
                    lines.append(ref)
                face.append(-index[ref] if backwards else index[ref])
                if p == start:
                    break
            faces.append(face)
            owners.append(owner)
    external_keys = {key(point_key(*uv[a]), point_key(*uv[b])) for a, b in external}
    uses = defaultdict(int)
    for face in faces:
        for i in face:
            uses[abs(i)] += 1
    found = {key(line[0], line[-1]) for i, line in enumerate(lines, 1) if uses[i] == 1}
    if found != external_keys or any(n > 2 for n in uses.values()):
        extra = sorted(found - external_keys)
        raise TrialBlocked(f"Physical interfaces require splitting the fixed exterior: {extra[:3]}")
    return Graph(faces, lines, ext, owners)


def resolve_traces(graph, section, tolerance):
    """Keep sampled bends that depart from a straight span edge by more than the geometric tolerance."""
    uses = defaultdict(int)
    for face in graph.faces:
        for i in face:
            uses[abs(i)] += 1
    lines = []
    replacement = {}
    for i, line in enumerate(graph.lines, 1):
        endpoints = {0, len(line) - 1}
        if uses[i] == 2 and line[0][0] != line[-1][0]:
            points = np.array([section(z).point(q) for z, q in line])
            zs = points[:, 2]
            todo = [(0, len(line) - 1)]
            while todo:
                a, b = todo.pop()
                if b - a < 2:
                    continue
                t = (zs[a + 1 : b] - zs[a]) / (zs[b] - zs[a])
                predicted = points[a] + t[:, None] * (points[b] - points[a])
                err = np.linalg.norm(points[a + 1 : b] - predicted, axis=1)
                k = a + 1 + int(np.argmax(err))
                if err.max() > tolerance:
                    endpoints.add(k)
                    todo.extend([(a, k), (k, b)])
        idx = sorted(endpoints)
        replacement[i] = list(range(len(lines) + 1, len(lines) + len(idx)))
        lines.extend(line[a : b + 1] for a, b in zip(idx, idx[1:]))
    faces = [
        [k for i in face for k in (replacement[i] if i > 0 else [-j for j in reversed(replacement[-i])])]
        for face in graph.faces
    ]
    return Graph(faces, lines, graph.exterior, graph.owners)
