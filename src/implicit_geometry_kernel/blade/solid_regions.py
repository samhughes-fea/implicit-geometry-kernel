"""The exact solid regions of a section cut, keyed by shell-graph partition (decision 0032, 0040).

:func:`solid_regions` takes the constructive section polygons the kernel already
builds (skins, caps, webs, cores, inserts: the exact solid, with none of the shell
model's idealisations) into the blade frame and splits the skin and cap material
among the partitions of the shell graph: each loop partition (a skin panel, a cap
with the skin under it, a trailing-edge closure) and the trailing-edge bond. A web,
core or insert is its own region. The regions tile the section's material with no
gap or overlap, so the shell mesh, a section model and the solid benchmark describe
the same material, region by region.

Each region carries the layer keys of its partition, never a laminate: binding a
laminate to them is the ply book's (the maintainer's boundary supplement).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.geos import LineString, MultiPolygon, Polygon
from implicit_geometry_kernel.section.boundary import OPS, ensure_polygon, unary_union
from implicit_geometry_kernel.section.boundary.labels import is_residual_label
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

@dataclass(frozen=True)
class SolidRegion:
    """One region of a cut's exact solid, in the blade frame, metres.

    Attributes
    ----------
    name:
        The shell-graph partition it belongs to (a loop partition, a web, a core,
        an insert or the trailing-edge bond).
    kind:
        That partition's kind (``skin``, ``cap``, ``web``, ``core``,
        ``trailing_edge_closure``, ``trailing_edge_bond``, ...).
    layers:
        The partition's layer keys, as on the shell graph.
    polygon:
        The region, a polygon or multipolygon in blade ``(x, y)``.
    partials:
        The layers present over part of the region only (a spar cap between its end
        faces), as ``(layer key, polygon)``: the layer's material inside the region.
        Its end faces are where the solid mesh ends the layer (decision 0050 rule 2).
    """

    name: str
    kind: str
    layers: tuple[str, ...]
    polygon: Any
    partials: tuple[tuple[str, Any], ...] = ()

    @property
    def area(self) -> float:
        """Area in m²."""
        return float(self.polygon.area)

    def rings(self) -> list[np.ndarray]:
        """Each part's outer ring then its holes, ``(n, 2)`` in blade metres."""
        out: list[np.ndarray] = []
        for part in _parts(self.polygon):
            out.append(np.asarray(part.exterior.coords, float))
            out.extend(np.asarray(h.coords, float) for h in part.interiors)
        return out


def _parts(geom: Any) -> list[Any]:
    if geom is None or getattr(geom, "is_empty", True):
        return []
    return [g for g in (getattr(geom, "geoms", None) or (geom,)) if not g.is_empty]


def _to_blade(cut: Any, geom: Any) -> Any:
    """A chord-frame constructive polygon (host metres) in blade ``(x, y)``."""
    k = float(getattr(cut, "scale", 1.0) or 1.0)
    pa = float(cut.pitch_axis) * float(cut.chord)

    def ring(coords: Any) -> list[tuple[float, float]]:
        xy = np.asarray(coords, float)[:, :2] / k
        b = np.asarray(cut.to_blade(xy[:, 0] - pa, xy[:, 1]), float)
        return [(float(x), float(y)) for x, y in b[:, :2]]

    polys = [Polygon(ring(p.exterior.coords), [ring(h.coords) for h in p.interiors]) for p in _parts(geom)]
    if not polys:
        return Polygon()
    # A ring that nearly touches itself (a core pinched at a web foot) can cross at
    # round-off once moved; repair it so every Boolean on the regions holds.
    return ensure_polygon(polys[0] if len(polys) == 1 else MultiPolygon(polys), allow_empty=True)


def _despike_ring(coords: Any, tol: float) -> list[tuple[float, float]] | None:
    """A closed ring without repeated vertices or zero-width spikes (BG-104).

    GEOS overlays can return a ring that runs out to a vertex and straight back
    (``p, q, p``): no area, valid to GEOS, but another kernel (OpenCascade) reads
    the antenna as an edge and integrates the face wrongly. Drop a vertex equal to
    the one before it, and a vertex where the ring turns straight back (its two
    neighbours coincide, or both lie on one line through it, on the same side), until
    none is left. A ring that this collapses below three vertices has no area (a
    sliver hole ``p, q, p'`` from the overlay) and comes back as ``None`` for the
    caller to drop: kept next to a cleaned outer ring, it can touch that ring and make
    the polygon invalid (BG-108).
    """
    pts = [np.asarray(c, float)[:2] for c in coords]
    if len(pts) > 1 and np.linalg.norm(pts[0] - pts[-1]) <= tol:
        pts = pts[:-1]
    changed = True
    while changed and len(pts) >= 3:
        changed = False
        n = len(pts)
        for k in range(n):
            u, v = pts[k] - pts[k - 1], pts[(k + 1) % n] - pts[k]
            # a spike: the ring runs out to the vertex and back along the same line, with
            # legs of any length (the far leg overlaps the near one, so the ring crosses itself)
            back = float(u @ v) < 0.0 and abs(float(u[0] * v[1] - u[1] * v[0])) <= tol * float(
                max(np.linalg.norm(u), np.linalg.norm(v)))
            if np.linalg.norm(u) <= tol or np.linalg.norm(pts[k - 1] - pts[(k + 1) % n]) <= tol or back:
                del pts[k]
                changed = True
                break
    if len(pts) < 3:
        return None
    out = [(float(x), float(y)) for x, y in pts]
    return out + out[:1]


def _despike(geom: Any, tol: float = DEFAULT_TOLERANCES.coincident) -> Any:
    """``geom`` with every ring through :func:`_despike_ring`, collapsed rings dropped; area unchanged."""
    parts = _parts(geom)
    if not parts:
        return geom
    polys = []
    for p in parts:
        shell = _despike_ring(p.exterior.coords, tol)
        if shell is None:
            continue
        holes = [h for h in (_despike_ring(r.coords, tol) for r in p.interiors) if h is not None]
        polys.append(Polygon(shell, holes))
    if not polys:
        return geom
    return polys[0] if len(polys) == 1 else MultiPolygon(polys)


def _rejoined(parts: list[Any], tol: float) -> list[Any]:
    """The parts of one region, with two that share an edge but for round-off made one (BG-246).

    A cut across a region and its union again can leave the two sides of the cut with ends a
    round-off apart, on some GEOS versions and not on others (3.12.1 left 2e-11 m at a blunt
    trailing edge where 3.14.1 left none). The parts then touch and no union joins them, so
    one region comes back in two. Where an edge of one part and an edge of another run
    between the same two points within ``tol``, those two vertices of the second are put on
    the first's and the two are united. Nothing else moves, so the area changes by no more
    than the shift times the edges that meet there: round-off. Parts that meet at one point only are left apart, and so are parts whose
    union is still not one polygon.
    """
    parts = list(parts)
    k = 0
    while k < len(parts):
        for m in range(k + 1, len(parts)):
            one = _united_on_an_edge(parts[k], parts[m], tol)
            if one is not None:
                parts[k] = one
                del parts[m]
                break
        else:
            k += 1
    return parts


def _united_on_an_edge(a: Any, b: Any, tol: float) -> Any:
    """``a`` and ``b`` as one polygon where an outer edge of each is the same within ``tol``, else ``None``."""
    # each ring closed (a ring may or may not repeat its first point; an edge of no length matches none)
    P, Q = (np.vstack([c[:, :2], c[:1, :2]]) for c in (np.asarray(g.exterior.coords, float) for g in (a, b)))
    for p0, p1 in zip(P[:-1], P[1:]):
        if np.linalg.norm(p1 - p0) <= tol:
            continue
        # the two rings run along the edge in opposite senses or, where one of them is turned the
        # other way round, in the same
        for start, end in ((p1, p0), (p0, p1)):
            same = (np.linalg.norm(Q[:-1] - start, axis=1) <= tol) & (np.linalg.norm(Q[1:] - end, axis=1) <= tol)
            if not same.any():
                continue
            j = int(np.argmax(same))
            moved = Q.copy()
            for old, to in ((Q[j], start), (Q[j + 1], end)):
                moved[np.all(Q == old, axis=1)] = to
            shell = [(float(x), float(y)) for x, y in moved]
            one = _parts(unary_union([a, Polygon(shell, [list(h.coords) for h in b.interiors])]))
            if len(one) == 1 and isinstance(one[0], Polygon):
                return one[0]
    return None


def _area(geom: Any) -> float:
    return float(getattr(geom, "area", 0.0) or 0.0) if geom is not None else 0.0


#: Two loop runs that leave their joint within 30 degrees of each other (the cosine) close a
#: sharp wedge: its material is split by the medial axis, not by a column through the joint.
_SHARP_WEDGE = 0.8660254037844386


def _end_columns(graph: Any, reach: float, columns: dict[str, list[Any]] | None = None,
                 blunt: set[frozenset[str]] | None = None,
                 sharp: dict[frozenset[str], np.ndarray] | None = None) -> dict[str, list[Any]]:
    """Per loop run, the boxes beyond the column through each of its ends.

    Each box lies on the far side of the column, within twice ``reach`` of the run end,
    so it cuts only the band's material at that corner (a whole half-plane would also
    cut a far part of a curved run that comes back across the column's line).

    The loop runs follow ``ShellGraph.arc_intervals`` (decision 0037), so each run starts
    where the one before it ends. The column there is the mitre of the two runs' outward
    normals; where the two normals are opposite (a pinched trailing edge) it is the
    bisector of the two tangents; where a trailing-edge bond starts at the joint, each run
    ends on its own normal and the bond takes the material between.
    """
    columns = {} if columns is None else columns
    runs = [r for r in graph.loop if len(r.points) >= 2]
    if len(runs) < 2:
        return {}
    iv = graph.arc_intervals()
    runs.sort(key=lambda r: iv[r.name][0])
    pts = [np.asarray(r.points, float)[:, :2] for r in runs]
    ring = np.vstack([p[:-1] for p in pts])
    ccw = float(np.sum(ring[:, 0] * np.roll(ring[:, 1], -1) - np.roll(ring[:, 0], -1) * ring[:, 1])) > 0.0
    bond_ends = [np.asarray(b.points, float)[[0, -1], :2] for b in graph.branches
                 if b.kind == "trailing_edge_bond" and len(b.points) >= 2]
    size = 2.0 * reach

    def unit(v: np.ndarray) -> np.ndarray:
        return v / float(np.linalg.norm(v))

    def outward(t: np.ndarray) -> np.ndarray:
        right = np.array([t[1], -t[0]])
        return right if ccw else -right

    def beyond(P: np.ndarray, b: np.ndarray, into: np.ndarray, size: float = size) -> Any:
        # the box on the side of the line through P along b away from P + into
        u = unit(b)
        w = np.array([-u[1], u[0]])
        if float(w @ into) > 0.0:
            w = -w
        q = [P - size * u, P + size * u, P + size * u + size * w, P - size * u + size * w]
        return Polygon([(float(x), float(y)) for x, y in q])

    def away(P: np.ndarray) -> np.ndarray:
        # the direction from a run's end P[0] to its point one reach along it
        d = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])
        at = min(reach, float(d[-1]))
        return unit(np.array([np.interp(at, d, P[:, 0]), np.interp(at, d, P[:, 1])]) - P[0])

    def stub(P: np.ndarray, run: Any) -> bool:
        # whether the run, seen from its end P[0], starts with an edge shorter than its wall is
        # thick that turns a corner into the next: the base of a blunt edge, not a wall of its own
        if len(P) < 3:
            return False
        e0, e1 = P[1] - P[0], P[2] - P[1]
        l0, l1 = float(np.linalg.norm(e0)), float(np.linalg.norm(e1))
        stack = float(sum(run.layer_thicknesses_m) or run.thickness)
        return 0.0 < l0 < stack and l1 > 0.0 and float(e0 @ e1) <= _SHARP_WEDGE * l0 * l1

    out: dict[str, list[Any]] = {r.name: [] for r in runs}
    n = len(runs)
    for k in range(n):
        prev, cur = pts[k - 1], pts[k]
        P = cur[0]
        t_prev, t_cur = unit(prev[-1] - prev[-2]), unit(cur[1] - cur[0])
        n_prev, n_cur = outward(t_prev), outward(t_cur)
        at_bond = any(min(float(np.linalg.norm(e - P)) for e in ends) <= DEFAULT_TOLERANCES.coincident_at(float(np.ptp(ring, axis=0).max()))
                      for ends in bond_ends)
        if stub(prev[::-1], runs[k - 1]) or stub(cur, runs[k]):
            # a blunt edge whose base is lower than a wall is thick: the two walls close on each
            # other before the base, and no column through the joint parts them. The medial
            # axis of their outer mould lines does, as in the solid mesh (BG-246)
            if blunt is not None:
                blunt.add(frozenset((runs[k - 1].name, runs[k].name)))
            continue
        if at_bond:
            out[runs[k - 1].name].append(beyond(P, n_prev, -t_prev))
            out[runs[k].name].append(beyond(P, n_cur, t_cur))
            continue
        b = n_prev + n_cur
        if float(np.linalg.norm(b)) <= DEFAULT_TOLERANCES.solve:
            b = t_prev - t_cur
        near = size
        if float(away(prev[::-1]) @ away(cur)) > _SHARP_WEDGE:
            # a sharp trailing edge: the two runs leave the joint the same way. The column cuts
            # the two walls at the tip only; a column as long as the reach would cut a skin that
            # curves across its line, and the medial axis of the two outer mould lines splits the
            # wedge behind the tip (BG-213)
            if sharp is not None:
                sharp[frozenset((runs[k - 1].name, runs[k].name))] = P
            near = 2.0 * max(float(sum(r.layer_thicknesses_m) or r.thickness) for r in (runs[k - 1], runs[k]))
        out[runs[k - 1].name].append(beyond(P, b, -t_prev, near))
        out[runs[k].name].append(beyond(P, b, t_cur, near))
        # the column's own stretch at the joint: well inside the thinner of the two walls
        own = 0.25 * min(float(sum(r.layer_thicknesses_m) or r.thickness) for r in (runs[k - 1], runs[k])) * unit(b)
        stretch = LineString([(float(x), float(y)) for x, y in (P - own, P + own)])
        columns.setdefault(runs[k - 1].name, []).append(stretch)
        columns.setdefault(runs[k].name, []).append(stretch)
    return out


def _oml(run: Any, ccw: bool) -> tuple[np.ndarray, np.ndarray]:
    """The run's outer mould line (its mid-line moved out by half its gauge) and inward unit normals."""
    P = np.asarray(run.points, float)[:, :2]
    T = np.gradient(P, axis=0)
    T /= np.maximum(np.linalg.norm(T, axis=1, keepdims=True), float(np.finfo(float).tiny))
    out = np.column_stack([T[:, 1], -T[:, 0]]) * (1.0 if ccw else -1.0)
    return P + 0.5 * float(run.thickness) * out, -out


def _medial_side(a: Any, b: Any, ccw: bool, reach: float, near: Any) -> Any:
    """The polygon between run ``a``'s outer mould line and its medial axis with run ``b``'s.

    Each sample of ``a``'s outer mould line near ``near`` goes in along its normal to the
    point as far from ``b``'s outer mould line as from the sample (bisection, the solid
    mesher's trailing-edge pairing); the polygon is those samples and their medial points.
    Material in it is nearer ``a``'s surface than ``b``'s (decision 0050 rule 2).
    """
    oa, na = _oml(a, ccw)
    ob, _ = _oml(b, ccw)
    V = np.vstack([np.asarray(r, float)[:, :2] for part in _parts(near)
                   for r in (part.exterior.coords, *(h.coords for h in part.interiors))])
    keep = np.linalg.norm(oa[:, None, :] - V[None], axis=2).min(axis=1) <= 2.0 * reach
    if keep.sum() < 2:
        return Polygon()
    idx = np.flatnonzero(keep)
    lo, hi = max(int(idx[0]) - 1, 0), min(int(idx[-1]) + 2, len(oa))
    seg = oa[lo:hi]
    # densify to a spacing of a tenth of the reach, so the medial curve is resolved
    fine: list[np.ndarray] = [seg[:1]]
    normals: list[np.ndarray] = [na[lo:lo + 1]]
    for k in range(1, len(seg)):
        m = max(1, int(np.ceil(float(np.linalg.norm(seg[k] - seg[k - 1])) / (0.1 * reach))))
        w = (np.arange(1, m + 1) / m)[:, None]
        fine.append(seg[k - 1] + w * (seg[k] - seg[k - 1]))
        nn = na[lo + k - 1] + w * (na[lo + k] - na[lo + k - 1])
        normals.append(nn / np.linalg.norm(nn, axis=1, keepdims=True))
    X0, N = np.vstack(fine), np.vstack(normals)
    A, E = ob[:-1], np.diff(ob, axis=0)
    L2 = np.maximum(np.einsum("ij,ij->i", E, E), float(np.finfo(float).tiny))

    def far(t: np.ndarray) -> np.ndarray:
        X = X0 + t[:, None] * N
        u = np.clip(np.einsum("pij,ij->pi", X[:, None, :] - A[None], E) / L2, 0.0, 1.0)
        return np.linalg.norm(A[None] + u[..., None] * E[None] - X[:, None, :], axis=2).min(axis=1) - t

    lo_t, hi_t = np.zeros(len(X0)), np.full(len(X0), 2.0 * reach)
    for _ in range(60):
        m = 0.5 * (lo_t + hi_t)
        f = far(m) > 0.0
        lo_t, hi_t = np.where(f, m, lo_t), np.where(f, hi_t, m)
    t = 0.5 * (lo_t + hi_t)
    ring = np.vstack([X0, (X0 + t[:, None] * N)[::-1]])
    return ensure_polygon(OPS.buffer(Polygon([(float(x), float(y)) for x, y in ring]), 0.0), allow_empty=True)


#: The spacing of the outline's samples in :func:`_nearer_side`, in the thinner wall's stack: the
#: boundary between the two sides is then true to a small part of the base of a blunt edge.
_OUTLINE_STEP = 0.05


def _to_polyline(X: np.ndarray, E0: np.ndarray, P: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The distance from each point of ``X`` to the polyline ``P``, and how far the unit vector
    ``E0`` at each point lies along the polyline's edge nearest it (the cosine, unsigned)."""
    A, E = P[:-1], np.diff(P, axis=0)
    L2 = np.maximum(np.einsum("ij,ij->i", E, E), float(np.finfo(float).tiny))
    u = np.clip(np.einsum("pij,ij->pi", X[:, None, :] - A[None], E) / L2, 0.0, 1.0)
    d = np.linalg.norm(A[None] + u[..., None] * E[None] - X[:, None, :], axis=2)
    # nearest a vertex of the polyline, both its edges are as near: the one the vector lies along more
    cos = np.abs(np.einsum("pj,ij->pi", E0, E / np.sqrt(L2)[:, None]))
    nearest = d.min(axis=1)
    return nearest, np.where(d <= nearest[:, None] * (1.0 + _SAME_DISTANCE), cos, 0.0).max(axis=1)


#: Two edges of a polyline are as near a point within this part of the distance (round-off of two
#: distances to one shared vertex).
_SAME_DISTANCE = 1.0e-9
#: Two mid-lines are as near an edge of the outline as each other within this factor: at the joint
#: of two runs both are, and the edge is then the one's it runs along.
_AS_NEAR = 1.5
#: And an edge runs along both as well within this difference of the two cosines.
_AS_ALONG = 0.1


#: How much longer than the tail the disc that holds it is (the disc is a polygon inside its circle).
_TAIL_ROOM = 1.0 / 16.0


def _tail_length(material: Any, joint: np.ndarray, runs: list[Any]) -> float:
    """How far the outline runs on past the ``joint`` of two runs: to its furthest vertex nearest the joint on both."""
    V = np.asarray(max(_parts(material), key=_area).exterior.coords, float)[:, :2]
    far = np.linalg.norm(V - joint, axis=1)
    tail = np.ones(len(V), bool)
    for r in runs:
        d, _ = _to_polyline(V, np.zeros_like(V), np.asarray(r.points, float)[:, :2])
        tail &= d >= far * (1.0 - _SAME_DISTANCE)
    return float(far[tail].max()) if tail.any() else 0.0


def _parted_at_the_tip(A: np.ndarray, B: np.ndarray, mine: np.ndarray, even: np.ndarray) -> np.ndarray:
    """``mine`` with each stretch of ``even`` outline edges parted at its sharpest corner.

    The edges ``A[k] B[k]`` run round a closed outline. A stretch that neither run is nearer,
    between one run's edges and the other's, is the tail of a sharp trailing edge past the
    joint of the two runs, and its sharpest corner is the tip: each side of the tail goes to
    the run it goes on from (BG-269). Between two edges of one run it is that run's.
    """
    if not even.any() or even.all():
        return mine
    out, n = mine.copy(), len(A)
    E = (B - A) / np.linalg.norm(B - A, axis=1)[:, None]
    for first in np.flatnonzero(even & ~np.roll(even, 1)):
        run = [int(first)]
        while even[(run[-1] + 1) % n]:
            run.append((run[-1] + 1) % n)
        before, after = bool(mine[run[0] - 1]), bool(mine[(run[-1] + 1) % n])
        ring = np.array([run[0] - 1, *run, (run[-1] + 1) % n])
        turn = np.einsum("ij,ij->i", E[ring[:-1]], E[ring[1:]])
        at = int(np.argmin(turn))
        out[run[:at]], out[run[at:]] = before, after
    return out


def _nearer_side(a: Any, b: Any, material: Any, reach: float, near: Any) -> Any:
    """The material near ``near`` that is nearer run ``a``'s part of the outline than run ``b``'s.

    The rule of :func:`_medial_side` (decision 0050 rule 2), read on the outline itself: at
    a blunt edge a run's outer mould line turns the corner into the base, which no offset
    of its mid-line follows. Each edge of the outline belongs to the run whose mid-line is
    nearer its middle (of two as near, as at the runs' joint, the one it runs along; an edge that runs along both is halved). A sample of ``a``'s edges goes in along the edge's normal to the
    point as far from ``b``'s edges as from the sample; every point of that stretch is
    nearer ``a``, and the stretches of all the samples are the side. They cross where the
    outline turns a corner, so the side is their union, strip by strip (BG-246).
    """
    part = max(_parts(material), key=_area)
    ring = np.asarray(part.exterior.coords, float)[:, :2]
    A, B = ring[:-1], ring[1:]
    keep = np.linalg.norm(B - A, axis=1) > 0.0
    A, B = A[keep], B[keep]
    ccw = float(np.sum(A[:, 0] * B[:, 1] - B[:, 0] * A[:, 1])) > 0.0
    pa, pb = (np.asarray(r.points, float)[:, :2] for r in (a, b))
    V = np.vstack([np.asarray(r, float)[:, :2] for q in _parts(near)
                   for r in (q.exterior.coords, *(h.coords for h in q.interiors))])

    def whose(A: np.ndarray, B: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        mid = 0.5 * (A + B)
        along = (B - A) / np.linalg.norm(B - A, axis=1)[:, None]
        (da, ca), (db, cb) = _to_polyline(mid, along, pa), _to_polyline(mid, along, pb)
        tie = np.maximum(da, db) <= _AS_NEAR * np.minimum(da, db)
        both = tie & (np.abs(ca - cb) <= _AS_ALONG)
        mine = np.where(tie & ~both, ca >= cb, da <= db)
        # past the joint of the two runs the joint is the nearest point of both: neither is nearer
        even = np.abs(da - db) <= _SAME_DISTANCE * np.maximum(da, db)
        return _parted_at_the_tip(A, B, mine, even), both, da, db

    # an edge both mid-lines run along as well (a base between two runs that each turn into it) is
    # halved, and each half is the nearer run's
    _, both, da, db = whose(A, B)
    halve = both & (np.minimum(da, db) <= reach)
    if halve.any():
        twice = np.repeat(np.arange(len(A)), 1 + halve)     # in their order round the outline
        second = np.concatenate([[False], twice[1:] == twice[:-1]])
        first = np.concatenate([second[1:], [False]])
        H = 0.5 * (A + B)[twice]
        A, B = np.where(second[:, None], H, A[twice]), np.where(first[:, None], H, B[twice])
    mid = 0.5 * (A + B)
    a_nearer, _, da, db = whose(A, B)
    close = np.array([float(np.linalg.norm(V - m, axis=1).min()) <= 2.0 * reach for m in mid])
    mine, theirs = close & a_nearer & (da <= reach), ~a_nearer & (db <= reach)
    if not mine.any() or not theirs.any():
        return Polygon()
    step = _OUTLINE_STEP * min(float(sum(r.layer_thicknesses_m) or r.thickness) for r in (a, b))
    oA, oE = A[theirs], (B - A)[theirs]
    L2 = np.maximum(np.einsum("ij,ij->i", oE, oE), float(np.finfo(float).tiny))
    strips = []
    for P0, P1 in zip(A[mine], B[mine]):
        e = P1 - P0
        length = float(np.linalg.norm(e))
        inward = np.array([-e[1], e[0]]) / length * (1.0 if ccw else -1.0)
        m = max(1, int(np.ceil(length / step)))
        X0 = P0 + (np.arange(m + 1) / m)[:, None] * e

        def far(t: np.ndarray, X0: np.ndarray = X0, inward: np.ndarray = inward) -> np.ndarray:
            X = X0 + t[:, None] * inward
            u = np.clip(np.einsum("pij,ij->pi", X[:, None, :] - oA[None], oE) / L2, 0.0, 1.0)
            return np.linalg.norm(oA[None] + u[..., None] * oE[None] - X[:, None, :], axis=2).min(axis=1) - t

        lo_t, hi_t = np.zeros(len(X0)), np.full(len(X0), 2.0 * reach)
        for _ in range(60):
            half = 0.5 * (lo_t + hi_t)
            f = far(half) > 0.0
            lo_t, hi_t = np.where(f, half, lo_t), np.where(f, hi_t, half)
        M = X0 + (0.5 * (lo_t + hi_t))[:, None] * inward
        for k in range(m):
            for tri in ((X0[k], X0[k + 1], M[k]), (X0[k + 1], M[k + 1], M[k])):
                (ax, ay), (bx, by), (cx, cy) = tri
                if abs((bx - ax) * (cy - ay) - (by - ay) * (cx - ax)) > 0.0:
                    strips.append(Polygon([(float(x), float(y)) for x, y in tri]))
    return ensure_polygon(unary_union(strips), allow_empty=True) if strips else Polygon()


#: how near the corner where two walls' inner faces meet the line that parts the walls runs, as a
#: share of the bands' reach: the line is found at samples and is straight between them, which
#: leaves it some hundred-thousandths of the reach off, so a corner within the gap that counts as
#: closed is the line's own end
_AT_CORNER = DEFAULT_TOLERANCES.gap


def _through_corners(side: Any, material: Any, tol: float) -> Any:
    """``side`` with its outline taken through the corners of ``material`` it passes within ``tol``.

    The line that parts two walls that close on each other starts where their inner faces meet,
    a corner of the material as far from one wall's outline as from the other's. A line that
    misses the corner by some nanometres leaves one region an edge that long (BG-316).
    """
    corners = np.vstack([np.asarray(r.coords, float)[:, :2] for q in _parts(material)
                         for r in (q.exterior, *q.interiors)])
    out = []
    for part in _parts(side):
        ring = np.asarray(part.exterior.coords, float)[:-1, :2]
        for c in corners:
            e = np.roll(ring, -1, axis=0) - ring
            L2 = np.maximum(np.einsum("ij,ij->i", e, e), float(np.finfo(float).tiny))
            u = np.clip(np.einsum("ij,ij->i", c - ring, e) / L2, 0.0, 1.0)
            away = np.linalg.norm(ring + u[:, None] * e - c, axis=1)
            k = int(np.argmin(away))
            if not 0.0 < away[k] <= tol:
                continue
            at = np.linalg.norm(ring - c, axis=1)
            j = int(np.argmin(at))
            if at[j] <= tol:
                ring[j] = c
            else:
                ring = np.insert(ring, k + 1, c, axis=0)
        out.append(Polygon([(float(x), float(y)) for x, y in ring], [list(h.coords) for h in part.interiors]))
    return ensure_polygon(unary_union(out), allow_empty=True)


def constructive_polygons(cut: Any) -> dict[str, Any]:
    """The cut's constructive polygons (skins, caps, webs, cores) in blade ``(x, y)``, by label.

    The polygons :func:`solid_regions` splits among the partitions; the solid mesher
    (decision 0049) reads where a cap ends from them. Residual inserts are left out.

    Raises
    ------
    ValueError
        The cut has no section host to build the constructive polygons from.
    """
    if getattr(cut, "host", None) is None:
        raise ValueError("solid_regions needs a cut with its section host (BladeGeometry.section_at)")
    return {k: _to_blade(cut, v) for k, v in _chord_polygons(cut).items()}


def _chord_polygons(cut: Any) -> dict[str, Any]:
    from implicit_geometry_kernel.section.boundary.cores import emit_constructive_polygons

    return {str(k): v for k, v in emit_constructive_polygons(cut.host, chord_frame=True).items()
            if not is_residual_label(str(k))}


#: How far the regions' areas may be from tiling the section, as a fraction of the
#: section's material: each region may drop parts below the coincidence tolerance times
#: the wall's area (round-off slivers of the overlays), so the sum over the regions holds
#: to a few hundred of those, and no further.
REGION_TILING_RTOL: float = 1.0e3 * DEFAULT_TOLERANCES.coincident


def _box(geom: Any) -> tuple[float, float, float, float]:
    xy = np.vstack([np.asarray(p.exterior.coords, float)[:, :2] for p in _parts(geom)])
    return float(xy[:, 0].min()), float(xy[:, 1].min()), float(xy[:, 0].max()), float(xy[:, 1].max())


def _tiling(regions: Any, chord: dict[str, Any], scale: float) -> tuple[float, list[tuple[str, str, float]], float]:
    """The regions' summed area, the area each pair of them shares, and the source polygons' area.

    The union's area is the sum less the shared areas. They are taken pair by pair with
    the checked intersection of ``geos.lib``, not from one union of all the regions: GEOS
    has returned a union short of a web that shares one edge with a core (BG-225), and a
    union has no identity to check it by.
    """
    total = float(sum(_area(r.polygon) for r in regions))
    boxes = [_box(r.polygon) for r in regions]
    shared = []
    for i, a in enumerate(regions):
        for j in range(i + 1, len(regions)):
            p, q = boxes[i], boxes[j]
            if p[0] > q[2] or q[0] > p[2] or p[1] > q[3] or q[1] > p[3]:
                continue
            both = _area(OPS.intersection(a.polygon, regions[j].polygon))
            if both > 0.0:
                shared.append((a.name, regions[j].name, both))
    # the ring formula on the chord-frame polygons, before the move to the blade frame
    # and the split among the walls: no overlay of this module stands between
    source = float(sum(_area(p) for p in chord.values())) / (scale * scale)
    return total, shared, source


def _check_tiling(cut: Any, regions: Any, chord: dict[str, Any]) -> None:
    total, shared, source = _tiling(regions, chord, float(getattr(cut, "scale", 1.0) or 1.0))
    slack = REGION_TILING_RTOL * max(total, source)
    twice = float(sum(both for _a, _b, both in shared))
    if twice > slack:
        a_name, b_name, both = max(shared, key=lambda q: q[2])
        raise ValueError(
            f"the section's solid regions overlap: their areas sum to {total:.6e} m2 and their union has "
            f"{total - twice:.6e} m2; {a_name!r} and {b_name!r} share {both:.3e} m2. Report it with the GEOS "
            "version (implicit_geometry_kernel.geos.lib.geos_version())")
    if abs(total - source) > slack:
        raise ValueError(
            f"the section's solid regions do not hold the section's material: their areas sum to {total:.6e} m2 "
            f"and the constructive polygons they are cut from have {source:.6e} m2. Report it with the GEOS "
            "version (implicit_geometry_kernel.geos.lib.geos_version())")


def solid_regions(cut: Any) -> tuple[SolidRegion, ...]:
    """The cut's exact solid as regions keyed by shell-graph partition.

    The skin and cap material is split among the loop partitions and the
    trailing-edge bond by bands square to each partition's mid-line, so a boundary
    between two partitions runs through the wall; material a band does not reach
    (a wedge at a corner) goes to the nearest partition. Webs, cores and inserts
    are the constructive polygons of the same name.

    Raises
    ------
    ValueError
        The cut has no section host to build the constructive polygons from, or a wall
        of the shell graph longer than the bands' reach ends up without a region (BG-225).
    """
    polys = constructive_polygons(cut)
    graph = cut.shell_graph()
    runs = {r.name: r for r in (*graph.loop, *graph.webs, *graph.solids, *graph.branches)}

    wall = [v for k, v in polys.items() if k.startswith(("skin_", "spar_cap_"))]
    shell_material = unary_union(wall) if wall else Polygon()
    carriers = [r for r in graph.loop if len(r.points) >= 2]
    carriers += [r for r in graph.branches if r.kind == "trailing_edge_bond" and len(r.points) >= 2]
    reach = 2.0 * max([float(sum(r.layer_thicknesses_m) or r.thickness) for r in carriers] + [0.0])
    reach = max(reach, 1e-9)

    out: list[SolidRegion] = []
    taken: Any = Polygon()
    pieces: dict[str, Any] = {}
    lines = {r.name: LineString([(float(x), float(y)) for x, y in np.asarray(r.points, float)[:, :2]])
             for r in carriers}
    stretches: dict[str, list[Any]] = {}
    blunt: set[frozenset[str]] = set()
    sharp: dict[frozenset[str], np.ndarray] = {}
    ends = _end_columns(graph, reach, stretches, blunt, sharp)
    loop_runs = [r for r in carriers if r.name in ends]
    ring = np.vstack([np.asarray(r.points, float)[:-1, :2] for r in sorted(
        loop_runs, key=lambda r: graph.arc_intervals()[r.name][0])]) if loop_runs else np.zeros((0, 2))
    ccw = bool(len(ring)) and float(np.sum(ring[:, 0] * np.roll(ring[:, 1], -1)
                                           - np.roll(ring[:, 0], -1) * ring[:, 1])) > 0.0
    # a loop partition ends on the column through each of its run ends: the mitre of
    # the two runs' normals, or the run's own normal where a trailing-edge bond starts
    # (decision 0050 rule 2; the solid mesh's columns)
    seam = DEFAULT_TOLERANCES.coincident_at(float(np.ptp(ring, axis=0).max())) if len(ring) else 0.0
    # the tail of a sharp edge can run on past the joint by more than the reach: both walls'
    # bands take it whole, and the outline parts it (BG-269)
    tails = {pair: max(reach, _tail_length(shell_material, P, [r for r in loop_runs if r.name in pair]))
             for pair, P in sharp.items()}
    for r in loop_runs:
        band = OPS.buffer(lines[r.name], reach)
        for pair, length in tails.items():
            if r.name in pair and length > reach:
                x, y = (float(v) for v in sharp[pair])
                tail = OPS.buffer(LineString([(x, y), (x + seam, y)]), length * (1.0 + _TAIL_ROOM))
                band = unary_union([band, tail])
        for q, box in enumerate(ends[r.name]):
            if q < len(stretches.get(r.name, ())):
                # the column parts this wall from the next at the joint only. Material beyond
                # it that is joined to the joint through another wall (the wall across a narrow
                # hollow) is not the next wall's, and stays (BG-246)
                beyond = _parts(ensure_polygon(OPS.intersection(shell_material, box), allow_empty=True))
                joined = [g for g in beyond if OPS.distance(g, stretches[r.name][q]) <= seam]
                if joined and len(joined) < len(beyond):
                    band = OPS.difference(band, unary_union(joined))
                    continue
            band = OPS.difference(band, box)
        pieces[r.name] = ensure_polygon(OPS.intersection(shell_material, band), allow_empty=True)
    # where two loop partitions' bands share material (the trailing-edge wedge, where
    # the two skins close on each other) the medial axis of their outer mould lines
    # splits it, as the solid mesh pairs its columns there
    floor = DEFAULT_TOLERANCES.coincident * _area(shell_material)
    for i, a in enumerate(loop_runs):
        for b in loop_runs[i + 1:]:
            both = ensure_polygon(OPS.intersection(pieces[a.name], pieces[b.name]), allow_empty=True)
            if _area(both) <= floor:
                continue
            pair = frozenset((a.name, b.name))
            a_side = _nearer_side(a, b, shell_material, tails.get(pair, reach), both) if pair in blunt or pair in tails \
                else _medial_side(a, b, ccw, reach, both)
            a_side = _through_corners(a_side, both, _AT_CORNER * reach) if _area(a_side) else a_side
            to_a = ensure_polygon(OPS.intersection(both, a_side), allow_empty=True) if _area(a_side) else Polygon()
            to_b = ensure_polygon(OPS.difference(both, to_a), allow_empty=True) if _area(to_a) else both
            if _area(to_b):
                pieces[a.name] = ensure_polygon(OPS.difference(pieces[a.name], to_b), allow_empty=True)
            if _area(to_a):
                pieces[b.name] = ensure_polygon(OPS.difference(pieces[b.name], to_a), allow_empty=True)
    # a cap belongs to the loop partitions whose stacks hold it: cap material a band gave
    # to a partition without the cap goes to the holder with most of that part, so the
    # cap's end face is the partition boundary inside the cap (decision 0050 rule 2),
    # even where the face leans past the column through the run end. Each holder
    # records its share of the cap as a partial layer under its own layer key.
    partials: dict[str, list[tuple[str, Any]]] = {r.name: [] for r in loop_runs}
    for label, poly in polys.items():
        if not label.startswith("spar_cap_"):
            continue
        keys = {r.name: next((key for key in r.layers if key == label or re.sub(r"_\d+$", "", key) == label), None)
                for r in loop_runs}
        holders = [r for r in loop_runs if keys[r.name] is not None]
        for part in _parts(poly):
            if not holders or _area(part) <= 0.0:
                continue
            owner = max(holders, key=lambda r: _area(OPS.intersection(pieces[r.name], part)))
            for r in loop_runs:
                if keys[r.name] is None and _area(OPS.intersection(pieces[r.name], part)) > 0.0:
                    pieces[r.name] = ensure_polygon(OPS.difference(pieces[r.name], part), allow_empty=True)
            others = [OPS.intersection(pieces[r.name], part) for r in holders if r is not owner]
            mine = OPS.difference(part, unary_union(others)) if any(_area(o) for o in others) else part
            pieces[owner.name] = ensure_polygon(unary_union([pieces[owner.name], mine]), allow_empty=True)
            for r in holders:
                share = ensure_polygon(OPS.intersection(pieces[r.name], part), allow_empty=True)
                if _area(share) > floor:
                    partials[r.name].append((str(keys[r.name]), share))
    taken = unary_union([p for p in pieces.values() if _area(p)]) if any(_area(p) for p in pieces.values()) \
        else Polygon()
    for r in carriers:
        if r.name in pieces:
            continue
        # the trailing-edge bond takes the wedge between the two runs' end columns out to
        # the tip of the outer mould line, past its own end (the solid mesh's tip column)
        band = OPS.buffer(lines[r.name], reach)
        piece = OPS.difference(OPS.intersection(shell_material, band), taken) if _area(taken) else \
            OPS.intersection(shell_material, band)
        piece = ensure_polygon(piece, allow_empty=True)
        pieces[r.name] = piece
        taken = unary_union([taken, piece]) if _area(taken) else piece
    rest = ensure_polygon(OPS.difference(shell_material, taken) if _area(taken) else shell_material,
                          allow_empty=True)
    for part in _parts(rest):
        if _area(part) <= 0.0:
            continue
        c = part.centroid
        near = min(carriers, key=lambda r: OPS.distance(lines[r.name], c))
        pieces[near.name] = ensure_polygon(unary_union([pieces[near.name], part]), allow_empty=True)
    for r in carriers:
        # a part below the floor is an overlay's round-off sliver: drop it (the tiling
        # holds to the floor: the coincidence tolerance times the wall's area)
        parts = _rejoined([q for q in _parts(pieces[r.name]) if _area(q) > floor], seam)
        if not parts and r.name in ends and float(sum(r.layer_thicknesses_m) or r.thickness) > 0.0 \
                and float(np.linalg.norm(np.diff(np.asarray(r.points, float)[:, :2], axis=0), axis=1).sum()) > reach:
            # a wall of the graph without its material: an overlay went wrong, and the
            # material has gone to a neighbour, so the areas still add up (BG-225)
            raise ValueError(
                f"the section's solid regions leave the wall {r.name!r} of the shell graph without a region: "
                "its material was given to another wall. Report it with the GEOS version "
                "(implicit_geometry_kernel.geos.lib.geos_version())")
        if parts:
            out.append(SolidRegion(r.name, r.kind, tuple(r.layers),
                                   _despike(parts[0] if len(parts) == 1 else MultiPolygon(parts)),
                                   tuple((key, _despike(share)) for key, share in partials.get(r.name, ()))))

    for label, poly in polys.items():
        if label.startswith(("skin_", "spar_cap_")) or _area(poly) <= 0.0:
            continue
        run = runs.get(label)
        kind = run.kind if run is not None else label.rstrip("0123456789").rstrip("_")
        layers = tuple(run.layers) if run is not None else (label,)
        out.append(SolidRegion(label, kind, layers, _despike(poly)))
    _check_tiling(cut, tuple(out), _chord_polygons(cut))
    return tuple(out)


def _mapped_regions(regions: Any, fn: Any) -> tuple[SolidRegion, ...]:
    """``regions`` with every polygon's coordinates passed through ``fn`` (``(n, 2)`` to ``(n, 2)``)."""
    from implicit_geometry_kernel.section.boundary.polygons import _map_xy

    return tuple(SolidRegion(r.name, r.kind, tuple(r.layers), _map_xy(r.polygon, fn),
                             tuple((key, _map_xy(part, fn)) for key, part in r.partials))
                 for r in regions)


__all__ = ["SolidRegion", "constructive_polygons", "solid_regions"]
