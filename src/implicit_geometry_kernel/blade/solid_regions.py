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

from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.geos.geom import LineString, MultiPolygon, Polygon
from implicit_geometry_kernel.section.boundary import OPS, ensure_polygon, unary_union
from implicit_geometry_kernel.section.boundary.labels import is_residual_label
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

#: GEOS end-cap style of a band: flat, square to the run at each end.
_FLAT = 2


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
    """

    name: str
    kind: str
    layers: tuple[str, ...]
    polygon: Any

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


def _despike_ring(coords: Any, tol: float) -> list[tuple[float, float]]:
    """A closed ring without repeated vertices or zero-width spikes (BG-104).

    GEOS overlays can return a ring that runs out to a vertex and straight back
    (``p, q, p``): no area, valid to GEOS, but another kernel (OpenCascade) reads
    the antenna as an edge and integrates the face wrongly. Drop a vertex equal to
    the one before it, and a vertex whose two neighbours coincide, until none is left.
    """
    pts = [np.asarray(c, float)[:2] for c in coords]
    if len(pts) > 1 and np.linalg.norm(pts[0] - pts[-1]) <= tol:
        pts = pts[:-1]
    changed = True
    while changed and len(pts) > 3:
        changed = False
        n = len(pts)
        for k in range(n):
            if np.linalg.norm(pts[k] - pts[k - 1]) <= tol or np.linalg.norm(pts[k - 1] - pts[(k + 1) % n]) <= tol:
                del pts[k]
                changed = True
                break
    out = [(float(x), float(y)) for x, y in pts]
    return out + out[:1]


def _despike(geom: Any, tol: float = DEFAULT_TOLERANCES.coincident) -> Any:
    """``geom`` with every ring through :func:`_despike_ring`; area unchanged."""
    parts = _parts(geom)
    if not parts:
        return geom
    polys = [Polygon(_despike_ring(p.exterior.coords, tol), [_despike_ring(h.coords, tol) for h in p.interiors])
             for p in parts]
    return polys[0] if len(polys) == 1 else MultiPolygon(polys)


def _area(geom: Any) -> float:
    return float(getattr(geom, "area", 0.0) or 0.0) if geom is not None else 0.0


def constructive_polygons(cut: Any) -> dict[str, Any]:
    """The cut's constructive polygons (skins, caps, webs, cores) in blade ``(x, y)``, by label.

    The polygons :func:`solid_regions` splits among the partitions; the solid mesher
    (decision 0049) reads where a cap ends from them. Residual inserts are left out.

    Raises
    ------
    ValueError
        The cut has no section host to build the constructive polygons from.
    """
    from implicit_geometry_kernel.section.boundary.cores import emit_constructive_polygons

    host = getattr(cut, "host", None)
    if host is None:
        raise ValueError("solid_regions needs a cut with its section host (BladeGeometry.section_at)")
    return {str(k): _to_blade(cut, v) for k, v in emit_constructive_polygons(host, chord_frame=True).items()
            if not is_residual_label(str(k))}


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
        The cut has no section host to build the constructive polygons from.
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
    for r in carriers:
        band = OPS.buffer(lines[r.name], reach, cap_style=_FLAT)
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
        if _area(pieces[r.name]) > 0.0:
            out.append(SolidRegion(r.name, r.kind, tuple(r.layers), _despike(pieces[r.name])))

    for label, poly in polys.items():
        if label.startswith(("skin_", "spar_cap_")) or _area(poly) <= 0.0:
            continue
        run = runs.get(label)
        kind = run.kind if run is not None else label.rstrip("0123456789").rstrip("_")
        layers = tuple(run.layers) if run is not None else (label,)
        out.append(SolidRegion(label, kind, layers, _despike(poly)))
    return tuple(out)


__all__ = ["SolidRegion", "constructive_polygons", "solid_regions"]
