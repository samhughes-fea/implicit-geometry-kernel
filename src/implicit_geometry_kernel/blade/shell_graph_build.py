"""Build mid-surface runs, rib faces and solid runs for ShellGraph."""
from __future__ import annotations

from dataclasses import replace
from typing import TYPE_CHECKING, Dict, Tuple

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL
from implicit_geometry_kernel.blade.cut import SectionWall
from implicit_geometry_kernel._numeric import feet_where_it_stops, only_past_the_foot

if TYPE_CHECKING:
    from implicit_geometry_kernel.blade.cut import SectionCut

from implicit_geometry_kernel.blade.shell_graph import (
    MidSegment,
    MidSurface,
    ShellGraph,
    ShellRun,
    _chain,
    _side_from_name,
)

def _mid_surface(cut: SectionCut) -> MidSurface:
    tol = 1e-9 * max(1.0, max(float(np.abs(w.xy).max()) for w in cut.walls))
    pts = []  # type: ignore
    lookup: Dict[Tuple[int, int], list] = {}

    def index(p):
        key = (int(round(p[0] / (100 * tol))), int(round(p[1] / (100 * tol))))
        for dk in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1), (1, -1), (-1, 1)):
            for k in lookup.get((key[0] + dk[0], key[1] + dk[1]), ()):
                if np.linalg.norm(pts[k] - p) <= tol:
                    return k
        pts.append(np.array(p, float))
        lookup.setdefault(key, []).append(len(pts) - 1)
        return len(pts) - 1

    skins, webs, caps = cut.walls_of("skin"), cut.walls_of("web"), cut.walls_of("cap")
    # G9: cores / TE inserts are not SectionWalls; CoreWall.to_midline is not implemented.
    # skins: orient every skin so that z x s points out of the section
    flip = {w.label: False for w in skins}
    loop = _chain([(w.label, w.xy) for w in skins], tol)
    if loop is not None:
        ring = np.vstack([xy[::-1] if rev else xy for _, xy, rev in loop])
        area = 0.5 * np.sum(ring[:, 0] * np.roll(ring[:, 1], -1) - np.roll(ring[:, 0], -1) * ring[:, 1])
        for label, _, rev in loop:
            flip[label] = rev != (area > 0.0)  # counter-clockwise: z x s points in
    # caps: which skin vertices carry a stacked footprint (xy stays the skin mid)
    capped: Dict[Tuple[str, int], str] = {}
    skin_of = {w.label: w for w in skins}
    web_lines = [(w.xy, float(w.thickness)) for w in webs]
    for cap in caps:
        for host_label, (ic, ih) in cap.bonds.items():
            host = skin_of.get(host_label)
            if host is None:
                continue
            if len(ih) < 2:
                continue
            bonded_len = float(np.sum(np.linalg.norm(np.diff(host.xy[ih], axis=0), axis=1)))
            host_len = float(host.length) if host.length else 0.0
            # Spill onto the next panel past a web: skip a sliver shorter than
            # t_cap. Do not skip the primary host (most of the wall is the
            # footprint), or cap colour (and the run name) flickers along span.
            if bonded_len < cap.thickness and bonded_len < 0.5 * host_len:
                continue
            order = np.argsort(ih, kind="stable")
            pairs = host.xy[np.asarray(ih, int)[order]]
            feet = feet_where_it_stops(cap.xy, cap.xy[np.asarray(ic, int)[order]], pairs, web_lines)
            if only_past_the_foot(pairs, feet):
                continue
            for _a, b in zip(ic, ih):
                capped[(host_label, int(b))] = cap.label
            arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(host.xy, axis=0), axis=1))])
            lo, hi = int(np.min(ih)), int(np.max(ih))
            for rest, gap, end, foot in ((range(0, lo), arc[lo], host.xy[0], feet[0]),
                                         (range(hi + 1, len(host.xy)), arc[-1] - arc[hi], host.xy[-1], feet[1])):
                # a cap that stops in the web at this end of the panel covers it to the web's foot (BG-317)
                to_foot = foot is not None and np.linalg.norm(end - foot) <= _TOL.gap
                if len(rest) and (gap < cap.thickness or to_foot):
                    for v in rest:
                        capped[(host_label, v)] = cap.label
    segments = []  # type: ignore
    skin_order = [lab for lab, _, _ in loop] if loop is not None else [w.label for w in skins]
    for label in skin_order:
        w = skin_of[label]
        ids = [index(p) for p in w.xy]
        run = []
        for v in range(len(ids) - 1):
            i, j = ids[v], ids[v + 1]
            if i == j:
                continue
            ca, cb = capped.get((w.label, v)), capped.get((w.label, v + 1))
            if ca is not None and ca == cb:
                seg = (i, j, ca, (ca, w.label))
            else:
                seg = (i, j, w.label, (w.label,))  # type: ignore
            run.append(seg)
        if flip[w.label]:
            run = [(j, i, name, layers) for i, j, name, layers in reversed(run)]
        segments.extend(MidSegment(i, j, name, "skin", layers) for i, j, name, layers in run)
    t = np.radians(cut.twist)
    chord_dir = np.array([np.cos(t), -np.sin(t)])
    for w in webs:
        ids = [index(p) for p in w.xy]
        run = [(i, j) for i, j in zip(ids[:-1], ids[1:]) if i != j]  # type: ignore
        if run:
            d = pts[run[-1][1]] - pts[run[0][0]]
            if np.array([-d[1], d[0]]) @ chord_dir < 0.0:
                run = [(j, i) for i, j in reversed(run)]  # type: ignore
        segments.extend(MidSegment(i, j, w.label, "web", (w.label,)) for i, j in run)  # type: ignore
    P = np.array(pts)
    return MidSurface(P, tuple(segments), cut.z)


def _host_panel_suffix(layers: Tuple[str, ...]) -> str | None:
    """Web-bounded host panel (``bay_0``, ``leading_edge``, …) from run layers."""
    for lb in layers:
        if ":" in lb and not str(lb).startswith("spar_cap"):
            return str(lb).split(":", 1)[-1]
    return None


def _offset_to_outer_surface(points: np.ndarray, distance: float) -> np.ndarray:
    """Move a skin run from its mid-surface onto the outer mould line.

    The run is oriented so ``z × tangent`` points out of the section. Tangents
    are read from the unmoved mid-line, never from points already offset
    (SG-037).
    """
    src = np.asarray(points, float)
    pts = np.array(src, copy=True)
    for i in range(len(pts)):
        if i == 0:
            direction = src[1, :2] - src[0, :2]
        elif i == len(pts) - 1:
            direction = src[-1, :2] - src[-2, :2]
        else:
            direction = src[i + 1, :2] - src[i - 1, :2]
        length = float(np.linalg.norm(direction))
        if length <= 1e-15:
            continue
        outward = np.array([-direction[1], direction[0]]) / length
        pts[i, 0] += outward[0] * distance
        pts[i, 1] += outward[1] * distance
    return pts


def _cross2(a: np.ndarray, b: np.ndarray) -> float:
    return float(a[0] * b[1] - a[1] * b[0])


def _line_hits_polyline(origin: np.ndarray, direction: np.ndarray, poly: np.ndarray):
    """``(point, segment index)`` where the line ``origin + s * direction`` crosses ``poly``."""
    hits = []
    for seg_index, (a, b) in enumerate(zip(poly[:-1], poly[1:])):
        seg = b - a
        denom = _cross2(direction, seg)
        if abs(denom) <= 1e-15 * max(1.0, float(np.linalg.norm(seg))):
            continue
        rel = a - origin
        t = _cross2(rel, direction) / denom
        if -_TOL.parameter <= t <= 1.0 + _TOL.parameter:
            hits.append((a + t * seg, seg_index))
    return hits


def outer_surface_loop(loop, webs, z: float):
    """Move skin runs onto the outer mould line, keeping every junction shared.

    Each run steps out by half its own thickness. Where runs meet, their offset
    ends are replaced by one point: at a web foot, where the web's own line
    crosses the offset skin, so the web is extended along itself rather than
    slid to a nearby skin vertex; elsewhere, the mean of the offset ends.
    Returns ``(loop, webs)`` with the same names and order (SG-035).
    """
    loop = tuple(loop)
    webs = tuple(webs)
    if not loop:
        return loop, webs
    scale = max(1.0, max(float(np.max(np.abs(r.points[:, :2]))) for r in loop))
    tol = 1e-9 * scale
    mid = [np.asarray(r.points, float) for r in loop]
    off = [
        _offset_to_outer_surface(p, 0.5 * float(r.thickness))
        if float(r.thickness) > 0.0 and len(p) >= 2 else np.array(p, copy=True)
        for r, p in zip(loop, mid)
    ]
    web_pts = [np.array(w.points, float, copy=True) for w in webs]

    groups: list[list[tuple[int, int]]] = []
    for i, p in enumerate(mid):
        if len(p) < 2:
            continue
        for k in (0, -1):
            for g in groups:
                gi, gk = g[0]
                if float(np.linalg.norm(mid[gi][gk, :2] - p[k, :2])) <= tol:
                    g.append((i, k))
                    break
            else:
                groups.append([(i, k)])

    for g in groups:
        if len(g) < 2:
            continue
        foot_mid = mid[g[0][0]][g[0][1], :2]
        joint = np.mean([off[i][k, :2] for i, k in g], axis=0)
        # The outer chain either side of the joint, ending at the joint.
        sides = []
        for i, k in g:
            chain = np.array(off[i][:, :2], copy=True)
            chain[k] = joint
            sides.append(chain)
        feet = [
            (w, e) for w, pts in enumerate(web_pts) if len(pts) >= 2
            for e in (0, -1)
            if float(np.linalg.norm(pts[e, :2] - foot_mid)) <= tol
        ]
        point = joint
        trim: tuple[int, int, int] | None = None
        if feet:
            w, e = feet[0]
            pts = web_pts[w]
            direction = pts[e, :2] - pts[1 if e == 0 else -2, :2]
            if float(np.linalg.norm(direction)) > 0.0:
                hits = []
                for (i, k), chain in zip(g, sides):
                    hits += [(h, i, k, seg) for h, seg in
                             _line_hits_polyline(foot_mid, direction, chain)]
                if hits:
                    best = min(hits, key=lambda h: float(np.linalg.norm(h[0] - joint)))
                    point = best[0]
                    trim = best[1:]
        for i, k in g:
            off[i][k, :2] = point
        if trim is not None:
            # The run the web line crosses keeps only its vertices on its own
            # side of the foot, so the outer chain does not fold back.
            i, k, seg = trim
            if k == -1:
                off[i] = np.vstack([off[i][:seg + 1], off[i][-1:]])
            else:
                off[i] = np.vstack([off[i][:1], off[i][seg + 1:]])
            nb = -2 if k == -1 else 1
            if len(off[i]) > 2 and float(np.linalg.norm(off[i][nb, :2] - point)) <= tol:
                off[i] = np.delete(off[i], nb if nb > 0 else len(off[i]) - 2, axis=0)
        for w, e in feet:
            web_pts[w][e, :2] = point

    new_loop = tuple(replace(r, points=p) for r, p in zip(loop, off))
    new_webs = tuple(replace(wb, points=p) for wb, p in zip(webs, web_pts))
    return new_loop, new_webs


def _endpoint_gap(a: np.ndarray, b: np.ndarray) -> float:
    pa = np.asarray(a, float).reshape(-1, a.shape[-1])[:, :2]
    pb = np.asarray(b, float).reshape(-1, b.shape[-1])[:, :2]
    return float(min(
        np.linalg.norm(pa[-1] - pb[0]),
        np.linalg.norm(pa[-1] - pb[-1]),
        np.linalg.norm(pa[0] - pb[0]),
        np.linalg.norm(pa[0] - pb[-1]),
    ))


def _join_polylines(a: np.ndarray, b: np.ndarray, tol: float) -> np.ndarray:
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    variants = ((a, b), (a, b[::-1]), (a[::-1], b), (a[::-1], b[::-1]))
    dist = [float(np.linalg.norm(x[-1, :2] - y[0, :2])) for x, y in variants]
    x, y = variants[int(np.argmin(dist))]
    if dist[int(np.argmin(dist))] <= tol:
        return np.vstack([x, y[1:]])
    return np.vstack([x, y])


def _colour_kind(surface: str, layers: Tuple[str, ...], walls: Dict[str, SectionWall]) -> str:
    if surface == "web":
        return "web"
    for label in layers:
        w = walls.get(label)
        if w is not None and w.kind == "cap":
            return "cap"
    return "skin"


def _runs_of(ms: MidSurface, segs, cut: SectionCut, surface: str) -> Tuple[ShellRun, ...]:
    if not segs:
        return ()
    by_label = {w.label: w for w in cut.walls}
    z = float(cut.z)

    def xyz(i: int) -> np.ndarray:
        p = ms.points[int(i)]
        return np.array([p[0], p[1], z], dtype=float)

    def pack(name, layers, pts) -> ShellRun:
        layer_t = tuple(float(by_label[lb].thickness) for lb in layers if lb in by_label)
        t_cap = 0.0
        t_skin = 0.0
        for lb in layers:
            wall = by_label.get(lb)
            if wall is None:
                continue
            if wall.kind == "cap":
                t_cap = float(wall.thickness)
            elif wall.kind == "skin":
                t_skin = float(wall.thickness)
        if surface == "skin":
            mesh_t = t_skin if t_skin else (layer_t[-1] if layer_t else 0.0)
        else:
            mesh_t = float(sum(layer_t))
        ecc = 0.5 * t_cap if t_cap else 0.0
        points = np.vstack(pts)
        # ``wall_reference="oml"`` is applied to the whole loop afterwards
        # (``outer_surface_loop``) so partition ends stay shared (SG-035).
        return ShellRun(
            name, surface, _colour_kind(surface, layers, by_label), layers,
            points, float(mesh_t),
            requires_eccentricity=t_cap > 0.0 and surface == "skin",
            eccentricity_m=ecc,
            layer_thicknesses_m=layer_t,
            skin_side=_side_from_name(name),
        )

    runs = []
    name, layers = segs[0].name, segs[0].layers
    pts = [xyz(segs[0].start), xyz(segs[0].end)]
    for s in segs[1:]:
        # Same partition name is one loft run even when a cap footprint
        # spans two host skin walls (layers differ). Duplicate names
        # cannot be lofted.
        if s.name == name:
            nxt = xyz(s.start)
            if np.linalg.norm(np.asarray(pts[-1][:2], float) - nxt[:2]) <= 1e-6 * max(
                1.0, float(np.max(np.abs(nxt[:2])))
            ):
                pts.append(xyz(s.end))
                continue
        runs.append(pack(name, layers, pts))
        name, layers = s.name, s.layers
        pts = [xyz(s.start), xyz(s.end)]
    runs.append(pack(name, layers, pts))
    if surface != "skin":
        return tuple(runs)
    # Join same-name fragments only when endpoints meet (one contiguous
    # arc). A cap that paints two web-bounded panels stays two runs.
    scale = 1.0
    for run in runs:
        scale = max(scale, float(np.max(np.abs(run.points[:, :2]))))
    tol = 1e-6 * scale
    contiguous: list[ShellRun] = []
    for run in runs:
        if contiguous and run.name == contiguous[-1].name:
            prev = contiguous[-1]
            if _endpoint_gap(prev.points, run.points) <= tol:
                joined = _join_polylines(prev.points, run.points, tol)
                contiguous[-1] = replace(prev, points=joined)
                continue
        contiguous.append(run)
    counts: Dict[str, int] = {}
    for run in contiguous:
        counts[run.name] = counts.get(run.name, 0) + 1
    used: set[str] = set()
    unique: list[ShellRun] = []
    for run in contiguous:
        name = run.name
        if counts.get(name, 1) > 1:
            suffix = _host_panel_suffix(run.layers)
            name = f"{run.name}:{suffix}" if suffix else name
            base = name
            i = 0
            while name in used:
                i += 1
                name = f"{base}_{i}"
        used.add(name)
        unique.append(run if name == run.name else replace(run, name=name))
    return tuple(unique)


def _closed_polyline(points: np.ndarray) -> np.ndarray:
    pts = np.asarray(points, float)
    if len(pts) == 0:
        return pts.reshape(0, pts.shape[1] if pts.ndim == 2 else 3)
    if not np.allclose(pts[0], pts[-1]):
        pts = np.vstack([pts, pts[0]])
    return pts


def _skin_loop_polyline(graph: ShellGraph) -> np.ndarray:
    if not graph.loop:
        return np.zeros((0, 3))
    chunks = [np.asarray(graph.loop[0].points, float)]
    for run in graph.loop[1:]:
        pts = np.asarray(run.points, float)
        if np.allclose(chunks[-1][-1], pts[0]):
            chunks.append(pts[1:])
        else:
            chunks.append(pts)
    return _closed_polyline(np.vstack(chunks))


def _rib_faces(cut: SectionCut, graph: ShellGraph) -> Tuple[ShellRun, ...]:
    """Rib faces at this station, then the tip closure on the tip station.

    Each fills the cut's cells (or the skin loop when there are none), so a face
    meets every web that reaches the station. Rib faces are ``surface="rib"``. The
    tip closure is part of the skin: ``surface="skin"``, ``kind="tip_closure"`` and
    the skin partition in ``layers``.
    """
    members = tuple(getattr(cut, "transverse", ()) or ())
    tip = getattr(cut, "tip_closure", None)
    if not members and tip is None:
        return ()
    loops: list[tuple[str | None, np.ndarray]] = []
    if cut.cells:
        for cell in cut.cells:
            loops.append((str(cell.id), _closed_polyline(cell.points)))
    else:
        pts = _skin_loop_polyline(graph)
        if len(pts):
            loops.append((None, pts))
    faces = []
    for member in members:
        for cell_id, pts in loops:
            name = member.name if len(loops) == 1 else f"{member.name}:cell_{cell_id}"
            faces.append(ShellRun(name, "rib", member.name, (name,), pts, float(member.thickness)))
    if tip is not None:
        for cell_id, pts in loops:
            name = tip.name if len(loops) == 1 else f"{tip.name}:cell_{cell_id}"
            faces.append(ShellRun(name, "skin", "tip_closure", (tip.partition,), pts, float(tip.thickness)))
    return tuple(faces)


def _chord_fractions(cut: SectionCut, xy: np.ndarray) -> np.ndarray:
    t = np.radians(float(cut.twist))
    c, s = np.cos(t), np.sin(t)
    x = xy[:, 0] - float(cut.offset[0])
    y = xy[:, 1] - float(cut.offset[1])
    local_x = c * x - s * y
    return (local_x + float(cut.pitch_axis) * float(cut.chord)) / float(cut.chord)


def _stringer_branches(cut: SectionCut) -> Tuple[ShellRun, ...]:
    members = tuple(getattr(cut, "stringers", ()) or ())
    if not members:
        return ()
    out = []
    for member in members:
        walls = [w for w in cut.walls if w.kind == "skin" and (w.side == member.side or w.side is None)]
        if not walls:
            continue
        pts = np.vstack([w.points for w in walls])
        frac = _chord_fractions(cut, pts[:, :2])
        i = int(np.argmin(np.abs(frac - member.position)))
        foot = np.asarray(pts[i], float)
        if member.free_end:
            j0, j1 = max(0, i - 1), min(len(pts) - 1, i + 1)
            tangent = pts[j1, :2] - pts[j0, :2]
            nrm = float(np.linalg.norm(tangent))
            if nrm < 1e-15:
                continue
            tangent = tangent / nrm
            normal = np.array([-tangent[1], tangent[0]])
            if cut.cells:
                centroid = np.mean(np.vstack([c.points[:, :2] for c in cut.cells]), axis=0)
                if float(np.dot(centroid - foot[:2], normal)) < 0.0:
                    normal = -normal
            tip_xy = foot[:2] + normal * float(member.depth)
            tip = np.array([tip_xy[0], tip_xy[1], foot[2]])
        else:
            opp = [w for w in cut.walls if w.kind == "skin" and w.side and w.side != member.side]
            if not opp:
                continue
            opts = np.vstack([w.points for w in opp])
            k = int(np.argmin(np.abs(_chord_fractions(cut, opts[:, :2]) - member.position)))
            tip = np.asarray(opts[k], float)
        out.append(ShellRun(member.name, "stringer", member.name, (member.name,),
                            np.vstack([foot, tip]), float(member.thickness)))
    return tuple(out)


def _exterior_xy(geom) -> np.ndarray:
    if geom is None or getattr(geom, "is_empty", True):
        return np.zeros((0, 2))
    poly = geom
    if getattr(geom, "geom_type", "") == "MultiPolygon":
        geoms = [g for g in geom.geoms if not g.is_empty]
        if not geoms:
            return np.zeros((0, 2))
        poly = max(geoms, key=lambda g: g.area)
    return np.asarray(poly.exterior.coords, float)


def _solid_runs(cut: SectionCut) -> Tuple[ShellRun, ...]:
    """Core and insert loops from constructive polygons, never a fake midline."""
    host = getattr(cut, "host", None)
    if host is None:
        return ()
    from implicit_geometry_kernel.section.boundary.labels import is_core_label, is_insert_label
    from implicit_geometry_kernel.section.boundary.walls import (
        _component_map,
        _insert_poly_via_recipe,
        _label_key,
    )

    from implicit_geometry_kernel.blade.solid_regions import constructive_polygons

    def at_z(xy: np.ndarray) -> np.ndarray:
        return np.column_stack([xy[:, :2], np.full(len(xy), cut.z)])

    # The constructive polygons in blade (x, y), as solid_regions reads them (BG-119): the
    # chord-frame polygons placed by the cut. They used to go through place_host_xy, which
    # expects B coordinates and put the cores along the wrong axis, outside the skin.
    placed = constructive_polygons(cut)
    place = getattr(cut, "place_host_xy", None)
    out: list[ShellRun] = []
    for key, geom in placed.items():
        if not is_core_label(key):
            continue
        xy = _exterior_xy(geom)
        if len(xy) < 3:
            continue
        out.append(ShellRun(str(key), "core", "core", (str(key),), at_z(xy), 0.0))
    comps = _component_map(host)
    for label, comp in comps.items():
        key = _label_key(label)
        if not is_insert_label(key):
            continue
        if str(key) in placed:
            xy = _exterior_xy(placed[str(key)])
            pts = at_z(xy)
        else:  # an insert on the residual path has no constructive polygon
            xy = _exterior_xy(_insert_poly_via_recipe(host, key, comp))
            pts = place(xy) if callable(place) else at_z(xy)
        if len(xy) < 3:
            continue
        out.append(ShellRun(str(key), "insert", "insert", (str(key),), pts, 0.0))
    return tuple(out)

