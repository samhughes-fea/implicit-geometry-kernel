"""windIO arc positions placed on the blade's own sections.

windIO gives layer edges and web attachments as ``nd_arc``: the normalised arc length
along the outer mould line, 0 at the trailing edge, round the suction side to the leading
edge and back along the pressure side to 1. The helpers in :mod:`windio_nd` map that to a
chord fraction with a fixed formula, ``x/c = 1 - 2 min(s, 1 - s)``, which treats arc
length as chord position and puts the leading edge at ``s = 0.5``; on a thick section the
two differ by several percent of chord.

Here each arc is measured on the section the blade actually has at that span (its
interpolated airfoil, unit chord), so a point at ``nd_arc = s`` is the OML point at that
arc length and its chord fraction is that point's ``x``.

Files measure the arc in one of two ways on a blunt trailing edge
(``ARC_CONVENTIONS``, decision 0033): ``"surface"`` runs along the two
surfaces only, so the base is not part of the arc (the older WISDEM files);
``"with_base"`` is windIO 2's own definition, where the arc "starts and ends at
the mid-point of the trailing edge" of an open trailing edge, so each half of
the base is part of it. Every function here takes ``arc_convention`` and
defaults to ``"surface"``; :func:`detect_arc_convention` reads which one a file
uses from the widths it gives in metres.

Webs become two-foot webs (the line through the OML
points at their two arcs) and each side's spar cap keeps its own chord window, which
``BladeGeometry`` takes as ``web_positions`` pairs and ``cap_windows`` per side.

The blade passed in only has to carry the outer shape (stations and span tables); its
layout is not used.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.blade.loft import side_curves

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL
from implicit_geometry_kernel.blade.windio_nd import (
    _anchors_by_name,
    _grid_to_z,
    _nd_table,
    _web_start_end,
    _z_of_grid,
    resolve_nd_arc_table,
    web_span_extent,
)

ArcMap = Callable[[float, float], tuple[float, str]]

#: The two ways a file measures ``nd_arc`` on a blunt trailing edge (decision 0033).
ARC_CONVENTIONS = ("surface", "with_base")


def _check_convention(arc_convention: str) -> str:
    if arc_convention not in ARC_CONVENTIONS:
        raise ValueError(f"arc_convention must be one of {ARC_CONVENTIONS}, not {arc_convention!r}")
    return arc_convention


#: A base's corner is where the outline turns by more than this many degrees, seen over ``_CORNER_REACH`` on either side.
#: The two shapes to tell apart are far from it: a semicircle turns by 6 degrees over that length, and a surface that
#: meets an upright base at up to 25 degrees to the chord turns by 65 or more. 20 is their geometric mean.
_CORNER_DEG = 20.0
#: The length the turn at a corner is seen over, as a share of the half base's own length. A round end of radius ``r``
#: turns by ``reach / r`` in radians, so it has to be well under radians(20) = 0.35 of a semicircle's radius. It need
#: only be longer than pieces that share one corner's turn between them: a longer piece shows the turn at its other end.
_CORNER_REACH = 0.1
#: The most of the half base that may lie beyond its last piece, in short pieces beside the corner: the last piece is
#: at least as long as the rest. A tail that draws more of its height in sloping pieces is read as a surface that closes.
_CORNER_SLACK = 0.5
#: A window of the outline (nd arc) this narrow covers nothing.
_NO_ARC = 1e-6


def _toward(pts: np.ndarray, reach: float) -> np.ndarray:
    """The step from ``pts[0]`` to the point ``reach`` further along the polyline (its end, if that is nearer)."""
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))])
    return np.array([np.interp(reach, s, pts[:, k]) for k in (0, 1)]) - pts[0]


def _base_pieces(pts: np.ndarray) -> int:
    """How many of the first pieces of ``pts`` are half a blunt base rather than surface; 0 without a base.

    ``pts`` runs from the trailing-edge end point (the base's middle) onto one surface. The base is among the
    pieces next to the end that are steeper than 45 degrees, its last piece is at least ``_CORNER_SLACK`` of it, and
    it starts at the corner: the point where the outline turns most, if by more than ``_CORNER_DEG``. The turn is seen over a length (``_CORNER_REACH``), not between two
    neighbouring pieces, so that a very short piece beside the corner does not hide it (BG-298). A round end is as
    steep but turns little over that length; a sharp trailing edge is not steep.
    """
    step = np.abs(np.diff(pts[:, :2], axis=0))
    gentle = np.flatnonzero((step[:, 1] <= step[:, 0]) & (step[:, 0] > 0.0))
    steep = int(gentle[0]) if gentle.size else 0
    if steep == 0:
        return 0
    reach, turns = _CORNER_REACH * float(np.linalg.norm(pts[steep] - pts[0])), []
    for i in range(1, steep + 1):
        if float(np.linalg.norm(pts[i] - pts[1])) > _CORNER_SLACK * float(np.linalg.norm(pts[i] - pts[0])):
            break
        out, back = _toward(pts[i::-1], reach), _toward(pts[i:], reach)
        turns.append(np.pi - abs(np.arctan2(out[0] * back[1] - out[1] * back[0], float(out @ back))))
    k = int(np.argmax(turns))
    return k + 1 if turns[k] > np.radians(_CORNER_DEG) else 0


def section_arc_loop(x: np.ndarray, upper: np.ndarray, lower: np.ndarray, *,
                     arc_convention: str = "surface", x_lower: np.ndarray | None = None,
                     ) -> tuple[np.ndarray, np.ndarray, int]:
    """The unit-chord OML as an open polyline TE (suction) -> LE -> TE (pressure).

    Returns ``(points, arc, i_le)``: the points, their arc fractions (0 at the suction
    trailing edge, 1 at the pressure one) and the leading-edge index.

    The arc runs along the two surfaces only, never along a blunt base. Where the base
    is open (the surfaces end apart) it is not among the points. Where the section
    lists it (each surface runs on down the base to a common end point, from a
    corner before it) those segments have no arc length: the arc is 0 all
    along the suction half of the base and 1 all along the pressure half.

    With ``arc_convention="with_base"`` (windIO 2) the base is part of the arc: an
    open base gets the mid-point of its two ends as the first and last point, so
    the arc starts and ends there, and a listed base keeps its segments' length.
    On a closed sharp trailing edge the two conventions agree.

    ``x`` is the upper side's x; ``x_lower`` (default ``x``) the lower side's, for
    sides that each follow their own curve (``side_curves``, BG-184).
    """
    with_base = _check_convention(arc_convention) == "with_base"
    x = np.asarray(x, float)
    xl = x if x_lower is None else np.asarray(x_lower, float)
    su = np.column_stack([x[::-1], np.asarray(upper, float)[::-1]])
    pr = np.column_stack([xl[1:], np.asarray(lower, float)[1:]])
    pts = np.vstack([su, pr])
    i_le = len(x) - 1
    if with_base and np.linalg.norm(pts[0] - pts[-1]) > 1e-9:
        mid = 0.5 * (pts[0] + pts[-1])
        pts = np.vstack([mid, pts, mid])
        i_le += 1
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    if not with_base and len(pts) >= 7 and np.linalg.norm(pts[0] - pts[-1]) <= 1e-9:
        seg[:_base_pieces(pts[: i_le + 1])] = 0.0
        seg[len(seg) - _base_pieces(pts[i_le:][::-1]):] = 0.0
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    return pts, cum / cum[-1], i_le


def _arc_lengths(x: np.ndarray, upper: np.ndarray, lower: np.ndarray,
                 x_lower: np.ndarray | None = None) -> tuple[float, float]:
    """Unit-chord arc length of the section under each convention: ``(surface, with_base)``."""
    lengths = []
    for convention in ARC_CONVENTIONS:
        pts, _arc, i_le = section_arc_loop(x, upper, lower, arc_convention=convention, x_lower=x_lower)
        seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        if convention == "surface" and len(pts) >= 7 and np.linalg.norm(pts[0] - pts[-1]) <= 1e-9:
            seg[:_base_pieces(pts[: i_le + 1])] = 0.0
            seg[len(seg) - _base_pieces(pts[i_le:][::-1]):] = 0.0
        lengths.append(float(seg.sum()))
    return lengths[0], lengths[1]


def widest_base(geo) -> tuple[float, float, float]:
    """``(z, base in metres, share of the arc)`` of the open trailing edge that is the largest share
    of its section's arc, among the blade's own stations."""
    found = (0.0, 0.0, 0.0)
    for station in geo.stations:
        chord, _tw, _pa, _off, surfaces = geo.interpolate(round(float(station.z), 9))
        x, upper, x_lo, lower = side_curves(surfaces)
        surface, with_base = _arc_lengths(np.asarray(x, float), np.asarray(upper, float),
                                          np.asarray(lower, float), np.asarray(x_lo, float))
        share = (with_base - surface) / surface
        if share > found[2]:
            found = (float(station.z), (with_base - surface) * float(chord), share)
    return found


def _te_corner_arcs(x: np.ndarray, upper: np.ndarray, lower: np.ndarray,
                    x_lower: np.ndarray | None = None) -> tuple[float, float]:
    """Arc fractions of the suction and pressure trailing-edge corners under ``"with_base"``.

    The corners are where the two surfaces end and the base begins: ``(0, 1)`` on a sharp
    trailing edge, the two ends of an open base (whose middle is arc 0), and the corners
    of a base the section lists, whose halves need not be equal (BG-226).
    """
    pts, arc, i_le = section_arc_loop(x, upper, lower, arc_convention="with_base", x_lower=x_lower)
    if len(pts) >= 7 and np.linalg.norm(pts[0] - pts[-1]) <= _TOL.coincident:
        return float(arc[_base_pieces(pts[: i_le + 1])]), float(arc[-1 - _base_pieces(pts[i_le:][::-1])])
    return float(arc[1]), float(arc[-2])


@dataclass(frozen=True)
class ArcConventionEvidence:
    """Which arc convention a windIO ``structure`` uses, and the evidence for it.

    ``convention`` is one of ``ARC_CONVENTIONS``. ``detected`` is ``True``
    when the file's metric widths decided it, ``False`` when there was no
    evidence or it was ambiguous and ``convention`` is the default
    (``"surface"``). ``samples`` holds one row per anchor and grid point used:
    ``(anchor, z, width in metres, relative misfit under "surface", relative
    misfit under "with_base")``, the misfit being how far the width over the
    anchor's arc span is from the section's arc length in metres. ``reason`` says
    in words what decided it.
    """

    convention: str
    detected: bool
    samples: tuple[tuple[str, float, float, float, float], ...]
    reason: str


def detect_arc_convention(structure: Mapping[str, Any], geo,
                          z_of_s: np.ndarray | Sequence | None = None, *,
                          min_base_share: float = 0.01,
                          ratio: float = 3.0) -> ArcConventionEvidence:
    """Which arc convention a windIO ``structure`` measures its arcs in (decision 0033).

    Anchors that give a ``width`` in metres that defines both arc tables are the
    evidence (a width that defines one arc from another is not, BG-226): at each of their grid points, the width over the arc span
    (``end - start``) should equal the section's arc length in metres. Only
    sections whose trailing-edge base is at least ``min_base_share`` of the
    arc length count; elsewhere the two conventions agree. The convention whose
    median misfit is at least ``ratio`` times smaller wins; with no evidence, or
    none decisive, the answer is ``"surface"`` with ``detected=False``.

    Parameters
    ----------
    structure:
        The blade's windIO ``structure`` block.
    geo:
        A blade carrying the file's outer shape (``z`` in metres).
    z_of_s:
        The file's span grid to ``z`` table (``WindIOOuterShape.z_of_s``).
    min_base_share : float, optional
        Smallest TE base, as a share of the arc length, for a section to count (default
        0.01).
    ratio : float, optional
        Factor by which one convention's median misfit must beat the other's (default
        3).

    Returns
    -------
    ArcConventionEvidence
        The convention, whether it was detected, and the misfits.
    """
    anchors = _anchors_by_name(structure)
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    rows: list[tuple[str, float, float, float, float]] = []
    for name, anchor in anchors.items():
        width = anchor.get("width")
        if width is None:
            continue
        if isinstance(width, Mapping) and len({h for h in (width.get("defines") or _HANDLES)
                                               if h in _HANDLES}) < 2:
            # a width that defines one arc from another is surface from a corner, and its
            # other table may be a placeholder: no measure of the arc length (BG-226)
            continue
        start = resolve_nd_arc_table(anchor.get("start_nd_arc"), anchors)
        end = resolve_nd_arc_table(anchor.get("end_nd_arc"), anchors)
        if start is None or end is None:
            continue
        w_table = None if isinstance(width, (int, float)) else _nd_table(width)
        if w_table is None and not isinstance(width, (int, float)):
            continue
        for g in np.unique(np.concatenate([start[0], end[0]])):
            w = float(width) if w_table is None else float(np.interp(g, *w_table))
            span = (float(np.interp(g, *end)) - float(np.interp(g, *start))) % 1.0
            if w <= 0.0 or span <= _NO_ARC:
                continue
            z = _clip_z(float(_grid_to_z(np.asarray([g]), z_table)[0]), geo)
            chord, _tw, _pa, _off, surfaces = geo.interpolate(round(z, 9))
            x, upper, x_lo, lower = side_curves(surfaces)
            surface, with_base = _arc_lengths(np.asarray(x, float), np.asarray(upper, float),
                                              np.asarray(lower, float), np.asarray(x_lo, float))
            if with_base - surface < min_base_share * surface:
                continue
            implied = w / span / float(chord)
            rows.append((str(name), float(z), w, abs(implied - surface) / surface,
                         abs(implied - with_base) / with_base))
    if not rows:
        return ArcConventionEvidence(
            "surface", False, (),
            "no anchor gives a width in metres at a section with a trailing-edge base; "
            "the two conventions agree there or cannot be told apart")
    misfit_surface = float(np.median([r[3] for r in rows]))
    misfit_base = float(np.median([r[4] for r in rows]))
    numbers = (f"median misfit {misfit_surface:.2%} along the surfaces, "
               f"{misfit_base:.2%} with the base, over {len(rows)} samples")
    if misfit_base * ratio <= misfit_surface:
        return ArcConventionEvidence("with_base", True, tuple(rows), numbers)
    if misfit_surface * ratio <= misfit_base:
        return ArcConventionEvidence("surface", True, tuple(rows), numbers)
    return ArcConventionEvidence("surface", False, tuple(rows), "not decisive: " + numbers)


_HANDLES = ("start_nd_arc", "end_nd_arc")


def resolve_arc_widths(structure: Mapping[str, Any], geo, z_of_s: np.ndarray | None = None, *,
                       arc_convention: str = "surface") -> dict[str, Any]:
    """``structure`` with each anchor arc that a width in metres defines, as an arc table.

    A windIO anchor may give one of its arcs as ``width`` (metres along the outer mould
    line) from the other: ``width.defines`` names the arc it defines, and the file's own
    table for that arc is then only a placeholder (a trailing-edge band from arc 0 with
    an end of 1, say). Where ``defines`` names one arc, it becomes the other arc plus the
    width (an end) or minus it (a start), as a fraction of the arc length at each span
    sample of the width and the other arc, at each of the blade's stations (BG-139) and
    at the rows of its chord and relative thickness (BG-286). The width is metres of the
    two surfaces. Under ``"with_base"`` arc 0 and arc 1 are the middle of a blunt
    trailing edge, so a width from there starts at the corner, half a base further on
    (BG-226). Where ``defines`` names both arcs, the
    file's two tables stand. The anchors are copied; ``structure`` is unchanged.

    Parameters
    ----------
    structure:
        The blade's windIO ``structure`` block.
    geo:
        A blade carrying the file's outer shape (``z`` in metres).
    z_of_s:
        The file's span grid to ``z`` table (``WindIOOuterShape.z_of_s``).
    arc_convention:
        How the file measures ``nd_arc`` (:func:`detect_arc_convention`).
    """
    conv = _check_convention(arc_convention)
    anchors = _anchors_by_name(structure)
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    # The width is in metres and the arc length changes along the span, so the arc is
    # also given at the blade's stations, where its shape is known.
    zs = np.asarray([float(st.z) for st in geo.stations], float)
    # and at the rows of the laws that shape it between the stations (BG-286)
    for law in (geo.inputs.get("chord"), geo.inputs.get("relative_thickness")):
        if isinstance(law, tuple):
            zs = np.concatenate([zs, np.asarray(law[0], float)])
    zs = np.unique(np.clip(zs, float(geo.stations[0].z), float(geo.stations[-1].z)))
    stations = zs if z_table is None else np.interp(zs, z_table[:, 1], z_table[:, 0])
    out_anchors = []
    for row in structure.get("anchors") or ():
        width = row.get("width") if isinstance(row, Mapping) else None
        defines = [h for h in (width.get("defines") or ()) if h in _HANDLES] \
            if isinstance(width, Mapping) else []
        w_table = _nd_table(width) if isinstance(width, Mapping) else None
        if len(defines) != 1 or w_table is None:
            out_anchors.append(row)
            continue
        handle = defines[0]
        other = _HANDLES[1 - _HANDLES.index(handle)]
        base = resolve_nd_arc_table(row.get(other), anchors)
        if base is None:
            out_anchors.append(row)
            continue
        grid = np.unique(np.concatenate([w_table[0], base[0], stations]))
        grid = grid[(grid >= min(w_table[0][0], base[0][0])) & (grid <= max(w_table[0][-1], base[0][-1]))]
        values = []
        for g in grid:
            z = _clip_z(float(_grid_to_z(np.asarray([g]), z_table)[0]), geo)
            chord, _tw, _pa, _off, surfaces = geo.interpolate(round(z, 9))
            x, upper, x_lo, lower = side_curves(surfaces)
            curves = (np.asarray(x, float), np.asarray(upper, float), np.asarray(lower, float),
                      np.asarray(x_lo, float))
            length = _arc_lengths(*curves)[ARC_CONVENTIONS.index(conv)]
            # the trailing-edge corners: the ends of the base's halves; 0 and 1 along the surfaces
            su, pr = _te_corner_arcs(*curves) if conv == "with_base" else (0.0, 1.0)
            share = float(np.interp(g, *w_table)) / (length * float(chord))
            arc = float(np.interp(g, *base))
            if share > 0.0:  # no width is no band, on the base either
                arc = min(max(arc, su), pr) + (share if handle == "end_nd_arc" else -share)
            values.append(min(max(arc, 0.0), 1.0))
        out_anchors.append({**row, handle: {"grid": grid.tolist(), "values": values}})
    return {**structure, "anchors": out_anchors}


def arc_point(x: np.ndarray, upper: np.ndarray, lower: np.ndarray, s: float, *,
              arc_convention: str = "surface", x_lower: np.ndarray | None = None,
              ) -> tuple[float, float, str]:
    """``(x, y, side)`` of the unit-chord OML point at arc fraction ``s``."""
    pts, arc, i_le = section_arc_loop(x, upper, lower, arc_convention=arc_convention, x_lower=x_lower)
    u = float(np.clip(s, 0.0, 1.0))
    px = float(np.interp(u, arc, pts[:, 0]))
    py = float(np.interp(u, arc, pts[:, 1]))
    return px, py, "suction" if u <= arc[i_le] else "pressure"


def section_arc_map(geo, *, arc_convention: str = "surface") -> ArcMap:
    """``f(z, s) -> (chord fraction, side)`` of arc fraction ``s`` on ``geo``'s section."""
    _check_convention(arc_convention)
    cache: dict[float, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}

    def at(z: float, s: float) -> tuple[float, str]:
        key = round(float(z), 9)
        if key not in cache:
            *_, surfaces = geo.interpolate(key)
            xu, upper, xl, lower = side_curves(surfaces)
            cache[key] = (np.asarray(xu, float), np.asarray(upper, float),
                          np.asarray(lower, float), np.asarray(xl, float))
        xu, upper, lower, xl = cache[key]
        px, _py, side = arc_point(xu, upper, lower, s, arc_convention=arc_convention, x_lower=xl)
        return px, side

    return at


def _clip_z(z: float, geo) -> float:
    z0, z1 = float(geo.stations[0].z), float(geo.stations[-1].z)
    return float(np.clip(z, z0, z1))


def _grid_of_z(z: float, z_table: np.ndarray | None) -> float:
    """The file's span grid value at z (the inverse of ``z_of_s``)."""
    if z_table is None:
        return float(z)
    return float(np.interp(float(z), z_table[:, 1], z_table[:, 0]))


WebSeries = tuple[str, np.ndarray, np.ndarray, "tuple[float, float] | None"]


def web_feet_series_from_windio_structure(structure: Mapping[str, Any], geo,
                                          z_of_s: np.ndarray | Sequence | None = None,
                                          *, arc_convention: str = "surface",
                                          ) -> list[WebSeries] | None:
    """Per web, in file order: ``(name, z, feet, window)``.

    ``feet`` has shape ``(n, 2)``: the ``(suction, pressure)`` chord fractions of the
    web's ``start_nd_arc`` and ``end_nd_arc`` placed on ``geo``'s section at each grid
    point inside the web's span window ``window`` (z, or ``None`` for the whole blade;
    ``windio_nd.web_span_extent``). ``None`` when a web has no arc tables.
    """
    webs = [w for w in (structure.get("webs") or ()) if isinstance(w, Mapping)]
    if not webs:
        return None
    anchors = _anchors_by_name(structure)
    arc = section_arc_map(geo, arc_convention=arc_convention)
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    series: list[WebSeries] = []
    for j, web in enumerate(webs):
        start, end = _web_start_end(web, anchors)
        if start is None or end is None:
            return None
        extent = web_span_extent(web, anchors)
        grid = np.unique(np.concatenate([start[0], end[0]]))
        if extent is not None:  # table points outside the span window are placeholders
            inside = grid[(grid >= extent[0] - _TOL.parameter) & (grid <= extent[1] + _TOL.parameter)]
            grid = inside if inside.size else grid
        zs = _grid_to_z(grid, z_table)
        feet = []
        for g, z in zip(grid, zs):
            a = arc(_clip_z(z, geo), float(np.interp(g, *start)))
            b = arc(_clip_z(z, geo), float(np.interp(g, *end)))
            su, pr = (a, b) if a[1] == "suction" else (b, a)
            feet.append((su[0], pr[0]))
        window = None if extent is None else (_z_of_grid(extent[0], z_table),
                                              _z_of_grid(extent[1], z_table))
        series.append((str(web.get("name", f"web_{j}")), zs, np.asarray(feet, float), window))
    return series


def _placed_feet(arc: ArcMap, geo, z_table, z: float, start, end) -> tuple[float, float]:
    """``(suction, pressure)`` chord fractions of one web's arcs at ``z``.

    The file's arc is interpolated to ``z`` and measured on the section at ``z``.
    A chord fraction stored at the file's grid and then interpolated in ``z`` stops
    at the last sample, while this placement keeps moving until the web's span
    window ends; the two disagree by centimetres near that end (BG-037).
    """
    g = _grid_of_z(float(z), z_table)
    zc = _clip_z(float(z), geo)
    a = arc(zc, float(np.interp(g, *start)))
    b = arc(zc, float(np.interp(g, *end)))
    su, pr = (a, b) if a[1] == "suction" else (b, a)
    return float(su[0]), float(pr[0])


def _web_midpoint(arc, geo, z_table, start, end) -> Callable[[float], float]:
    """Chord-fraction midpoint of one web, with the feet bound for this web."""
    def midpoint(z: float) -> float:
        su, pr = _placed_feet(arc, geo, z_table, z, start, end)
        return 0.5 * (su + pr)
    return midpoint


def web_midpoint_laws_from_windio_structure(structure: Mapping[str, Any], geo,
                                            z_of_s: np.ndarray | Sequence | None = None,
                                          *, arc_convention: str = "surface",
                                            ) -> list[tuple[str, Callable[[float], float], "tuple[float, float] | None"]] | None:
    """One ``(name, f(z) -> chord fraction, window)`` per web, file order.

    ``f(z)`` is the mid-point of the two feet placed as
    :func:`web_feet_fn_from_windio_structure`, so a wall-region anchor follows the
    same point as the section's web for the whole span window.
    """
    webs = [w for w in (structure.get("webs") or ()) if isinstance(w, Mapping)]
    if not webs:
        return None
    anchors = _anchors_by_name(structure)
    arc = section_arc_map(geo, arc_convention=arc_convention)
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    laws = []
    for j, web in enumerate(webs):
        start, end = _web_start_end(web, anchors)
        if start is None or end is None:
            return None
        extent = web_span_extent(web, anchors)
        window = None if extent is None else (_z_of_grid(extent[0], z_table),
                                              _z_of_grid(extent[1], z_table))

        laws.append((
            str(web.get("name", f"web_{j}")),
            _web_midpoint(arc, geo, z_table, start, end),
            window,
        ))
    return laws


def web_feet_fn_from_windio_structure(structure: Mapping[str, Any], geo,
                                      z_of_s: np.ndarray | Sequence | None = None,
                                          *, arc_convention: str = "surface",
                                      ) -> Callable[[float], tuple[tuple[float, float], ...]] | None:
    """``f(z) ->`` the ``(suction, pressure)`` chord fractions of each web live at z,
    LE to TE (``BladeGeometry(web_positions=...)``).

    The file's arcs are interpolated to z (linear on its span grid, as windIO defines
    them) and placed on the section at z, so the feet are the outer-surface points at
    those arcs at every z, not only at the grid points: a chord fraction interpolated
    between grid points is off by millimetres where the section changes between them."""
    laws = web_midpoint_laws_from_windio_structure(structure, geo, z_of_s,
                                                   arc_convention=arc_convention)
    if laws is None:
        return None
    # recover the two feet, not only the midpoint, with the same placement
    anchors = _anchors_by_name(structure)
    arc = section_arc_map(geo, arc_convention=arc_convention)
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    webs = [w for w in (structure.get("webs") or ()) if isinstance(w, Mapping)]
    rows = []
    for web, (_name, _law, window) in zip(webs, laws):
        start, end = _web_start_end(web, anchors)
        rows.append((start, end, window))

    def at(z: float) -> tuple[tuple[float, float], ...]:
        out = []
        for start, end, window in rows:
            if window is not None and not window[0] - 1e-9 <= float(z) <= window[1] + 1e-9:
                continue
            su, pr = _placed_feet(arc, geo, z_table, z, start, end)
            if 0.0 < su < 1.0 and 0.0 < pr < 1.0:
                out.append((su, pr))
        out.sort(key=lambda p: p[0] + p[1])
        return tuple(out)

    return at


def _cap_decision(layer: Mapping[str, Any], cap_id) -> str:
    """``yes``, ``band`` or ``no``.

    The default (``cap_id is None``) is the name rule: a non-web layer whose
    name contains ``spar`` or ``cap``. A sequence of names is an explicit list.
    ``"between_webs"`` also considers the other non-web layers (``band``), which
    :func:`_spar_box_caps` keeps or leaves by the spar-box rule (BG-208), so a
    keypoint-named file (no ``cap`` in the name) still yields caps.
    """
    if layer.get("web") not in (None, ""):
        return "no"
    name = str(layer.get("name", ""))
    if isinstance(cap_id, (list, tuple, set, frozenset)):
        return "yes" if name in {str(item) for item in cap_id} else "no"
    if any(tag in name.lower() for tag in ("spar", "cap")):
        return "yes"
    if cap_id == "between_webs":
        return "band"
    return "no"


#: a material is unidirectional when its fibre-direction modulus is at least this many
#: times its transverse modulus: a uniaxial ply is about 3, a triaxial one 1.5 (BG-208)
_UNIDIRECTIONAL_RATIO = 2.0


def _unidirectional_materials(structure: Mapping[str, Any]) -> set[str] | None:
    """Names of the orthotropic materials with ``E1 >= 2 E2``, or ``None`` with no list."""
    materials = structure.get("materials")
    if not materials:
        return None
    out = set()
    for m in materials:
        if not isinstance(m, Mapping):
            continue
        e = m.get("E")
        if int(m.get("orth", 0) or 0) == 1 and isinstance(e, (list, tuple)) and len(e) >= 2:
            if float(e[0]) >= _UNIDIRECTIONAL_RATIO * float(e[1]):
                out.add(str(m.get("name", "")))
    return out


def _layer_thickness_at(layer: Mapping[str, Any], g: float) -> float:
    t = layer.get("thickness")
    if isinstance(t, Mapping) and t.get("grid"):
        grid = np.asarray(t["grid"], float)
        if not grid[0] - _TOL.parameter <= g <= grid[-1] + _TOL.parameter:
            return 0.0
        return float(np.interp(g, grid, np.asarray(t["values"], float)))
    return float(t) if isinstance(t, (int, float)) else 0.0


def _spar_box_caps(structure: Mapping[str, Any], geo, z_of_s, *, arc_convention: str) -> set[str]:
    """The layers not named as caps that ``cap_id="between_webs"`` keeps as spar caps (BG-208).

    Only for a file with no layer named as a cap: one that names its caps keeps them,
    and no other layer is added by position.

    At each grid station with two or more webs, a candidate is a one-sided layer of
    unidirectional material (orthotropic, ``E1 >= 2 E2``) with thickness there whose
    band overlaps the box between two adjacent web feet by at least half the narrower of
    the two (a cap wider than its box, or narrower and inside it). On each side the spar box is the box with the most unidirectional thickness;
    both sides must name the same box, and the caps there are its candidates. A layer
    is a cap if it is one at every station where it is a candidate: where it tapers to
    nothing or the webs have not begun it is not a candidate, but a cap layer that is a
    candidate on another box at some station is a switch of box, and the file does not
    say which layer is the cap.

    Raises
    ------
    ValueError
        If the file gives no material list, if the two sides choose different boxes,
        or if a layer is the cap at one station and not at another; the message lists
        what was found and how to name the caps with ``cap_id``.
    """
    unidirectional = _unidirectional_materials(structure)
    layers = [
        layer for layer in (structure.get("layers") or ())
        if isinstance(layer, Mapping) and _cap_decision(layer, "between_webs") == "band"
    ]
    named = any(
        isinstance(layer, Mapping) and _cap_decision(layer, "between_webs") == "yes"
        for layer in (structure.get("layers") or ())
    )
    if not layers or named:
        # a file that names its caps keeps them; position never adds a layer to them
        return set()
    if unidirectional is None:
        raise ValueError(
            'cap_id="between_webs" needs the file\'s materials to tell a spar cap from '
            "other layers; name the cap layers instead, for example "
            'cap_id=["<suction cap layer>", "<pressure cap layer>"] (BG-208)'
        )
    layers = [layer for layer in layers if str(layer.get("material", "")) in unidirectional]
    feet_fn = web_feet_fn_from_windio_structure(structure, geo, z_of_s, arc_convention=arc_convention)
    if feet_fn is None or not layers:
        return set()
    anchors = _anchors_by_name(structure)
    arc = section_arc_map(geo, arc_convention=arc_convention)
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    placed = []
    for layer in layers:
        start = resolve_nd_arc_table(layer.get("start_nd_arc"), anchors)
        end = resolve_nd_arc_table(layer.get("end_nd_arc"), anchors)
        if start is not None and end is not None:
            placed.append((str(layer.get("name", "")), layer, start, end))
    grid = np.unique(np.concatenate([np.concatenate([a[0], b[0]]) for *_x, a, b in placed])) if placed else ()
    chosen: dict[str, list[float]] = {}
    lost: dict[str, list[tuple[float, str]]] = {}
    for g, z in zip(grid, _grid_to_z(np.asarray(grid, float), z_table)):
        feet = feet_fn(float(z))
        if not feet or len(feet) < 2:
            continue
        zc = _clip_z(float(z), geo)
        boxes = {side: [(feet[i][k], feet[i + 1][k]) for i in range(len(feet) - 1)]
                 for k, side in enumerate(("suction", "pressure"))}
        found: dict[str, dict[int, list[tuple[str, float]]]] = {"suction": {}, "pressure": {}}
        for name, layer, start, end in placed:
            t = _layer_thickness_at(layer, float(g))
            if t <= 0.0:
                continue
            p = arc(zc, float(np.interp(g, *start)))
            q = arc(zc, float(np.interp(g, *end)))
            if p[1] != q[1] or p[1] not in found:
                continue
            lo, hi = min(p[0], q[0]), max(p[0], q[0])
            for i, (a, b) in enumerate(boxes[p[1]]):
                a, b = min(a, b), max(a, b)
                if min(hi, b) - max(lo, a) >= 0.5 * min(b - a, hi - lo):
                    found[p[1]].setdefault(i, []).append((name, t))
        best = {side: max(by_box, key=lambda i: sum(t for _n, t in by_box[i]))
                for side, by_box in found.items() if by_box}
        if not best:
            continue
        if len(set(best.values())) > 1:
            raise ValueError(_spar_box_message(
                f"at span grid {float(g):.4g} the two sides' unidirectional layers lie in "
                f"different web boxes", found))
        box = next(iter(best.values()))
        for side, by_box in found.items():
            for i, entries in by_box.items():
                for name, _t in entries:
                    if i == box:
                        chosen.setdefault(name, []).append(float(g))
                    else:
                        lost.setdefault(name, []).append((float(g), f"box {i}"))
    switched = sorted(n for n in chosen if n in lost)
    if switched:
        n = switched[0]
        raise ValueError(_spar_box_message(
            f"layer {n!r} is a spar cap at span grid {chosen[n][0]:.4g} but lies in another "
            f"web box at {lost[n][0][0]:.4g}", None))
    return set(chosen)


def _spar_box_message(what: str, found) -> str:
    detail = ""
    if found:
        parts = []
        for side, by_box in found.items():
            boxes = "; ".join(
                f"box {i}: " + ", ".join(f"{n} ({t * 1e3:.3g} mm)" for n, t in entries)
                for i, entries in sorted(by_box.items())
            )
            parts.append(f"{side}: {boxes or 'none'}")
        detail = " Found " + " | ".join(parts) + "."
    return (
        f'cap_id="between_webs" cannot tell the spar caps from the file: {what}.{detail} '
        "Name the cap layers instead, for example "
        'cap_id=["<suction cap layer>", "<pressure cap layer>"] (BG-208).'
    )


CapSeries = tuple[str, np.ndarray, np.ndarray]


def cap_side_series_from_windio_structure(structure: Mapping[str, Any], geo,
                                          z_of_s: np.ndarray | Sequence | None = None,
                                          *,
                                          cap_id=None,
                                          arc_convention: str = "surface",
                                          ) -> list[CapSeries]:
    """Per spar-cap layer (by name, as ``windio.cap_window_table_from_windio_structure``):
    ``(side, z, rows)`` with ``rows`` the ``(lo, hi)`` chord fractions of the layer's arcs
    placed on ``geo``'s section at each grid point. A band that wraps the leading edge
    is not a spar cap and is left out."""
    return [entry[1:] for entry in _named_cap_series(structure, geo, z_of_s, cap_id=cap_id,
                                                     arc_convention=arc_convention)]


def cap_layer_sides_from_windio_structure(structure: Mapping[str, Any], geo,
                                          z_of_s: np.ndarray | Sequence | None = None,
                                          *,
                                          cap_id=None,
                                          arc_convention: str = "surface",
                                          ) -> dict[str, str]:
    """``{layer name: "suction" | "pressure"}`` for the layers ``cap_id`` keeps as spar
    caps, as :func:`cap_side_series_from_windio_structure` chooses them. A consumer
    uses it to treat the same layers as caps everywhere (gauges, stacks)."""
    return {name: side for name, side, *_ in _named_cap_series(
        structure, geo, z_of_s, cap_id=cap_id, arc_convention=arc_convention)}


def _named_cap_series(structure: Mapping[str, Any], geo, z_of_s, *, cap_id,
                      arc_convention: str) -> list[tuple[str, str, np.ndarray, np.ndarray]]:
    anchors = _anchors_by_name(structure)
    arc = section_arc_map(geo, arc_convention=arc_convention)
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    box_caps = (_spar_box_caps(structure, geo, z_of_s, arc_convention=arc_convention)
                if cap_id == "between_webs" else set())
    out: list[tuple[str, str, np.ndarray, np.ndarray]] = []
    for layer in structure.get("layers") or ():
        if not isinstance(layer, Mapping):
            continue
        decision = _cap_decision(layer, cap_id)
        if decision == "no" or (decision == "band" and str(layer.get("name", "")) not in box_caps):
            continue
        start = resolve_nd_arc_table(layer.get("start_nd_arc"), anchors)
        end = resolve_nd_arc_table(layer.get("end_nd_arc"), anchors)
        if start is None or end is None:
            continue
        grid = np.unique(np.concatenate([start[0], end[0]]))
        zs = _grid_to_z(grid, z_table)
        rows: list[tuple[float, float]] = []
        sides: set[str] = set()
        for g, z in zip(grid, zs):
            zc = _clip_z(z, geo)
            p = arc(zc, float(np.interp(g, *start)))
            q = arc(zc, float(np.interp(g, *end)))
            rows.append((min(p[0], q[0]), max(p[0], q[0])))
            sides.update((p[1], q[1]))
        if len(sides) != 1:
            continue
        out.append((str(layer.get("name", "")), sides.pop(), zs, np.asarray(rows, float)))
    return out


def _side_windows_at(series: Sequence[CapSeries], z: float) -> dict[str, tuple[float, float]]:
    out: dict[str, tuple[float, float]] = {}
    for side, zs, rows in series:
        if not zs[0] - _TOL.coincident <= z <= zs[-1] + _TOL.coincident:
            continue
        lo = float(np.interp(z, zs, rows[:, 0]))
        hi = float(np.interp(z, zs, rows[:, 1]))
        if hi - lo <= _NO_ARC:
            continue
        if side in out:
            lo, hi = min(lo, out[side][0]), max(hi, out[side][1])
        out[side] = (lo, hi)
    return out


def cap_side_windows_fn_from_windio_structure(
    structure: Mapping[str, Any], geo, z_of_s: np.ndarray | Sequence | None = None,
    *,
    cap_id=None,
    arc_convention: str = "surface",
) -> Callable[[float], dict[str, tuple[float, float]] | None] | None:
    """``f(z) -> {"suction": (lo, hi), "pressure": (lo, hi)}`` (``BladeGeometry
    (cap_windows=...)``): each side's cap window, the union of that side's cap layers
    live at z, their arcs interpolated to z and placed on the section at z (as
    :func:`web_feet_fn_from_windio_structure`); an empty mapping where neither side
    has a cap of width at z (below a cap's first station, or where the file gives it
    no width), ``None`` where only one side has one, and ``None`` overall when the
    file has no caps on both sides."""
    series = cap_side_series_from_windio_structure(structure, geo, z_of_s, cap_id=cap_id,
                                                   arc_convention=arc_convention)
    if not {s for s, *_ in series} >= {"suction", "pressure"}:
        return None
    anchors = _anchors_by_name(structure)
    arc = section_arc_map(geo, arc_convention=arc_convention)
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    rows = []
    box_caps = (_spar_box_caps(structure, geo, z_of_s, arc_convention=arc_convention)
                if cap_id == "between_webs" else set())
    for layer in structure.get("layers") or ():
        if not isinstance(layer, Mapping):
            continue
        decision = _cap_decision(layer, cap_id)
        if decision == "no" or (decision == "band" and str(layer.get("name", "")) not in box_caps):
            continue
        start = resolve_nd_arc_table(layer.get("start_nd_arc"), anchors)
        end = resolve_nd_arc_table(layer.get("end_nd_arc"), anchors)
        if start is None or end is None:
            continue
        grid = np.unique(np.concatenate([start[0], end[0]]))
        placed = [arc(_clip_z(zg, geo), float(np.interp(g, *t)))
                  for g, zg in zip(grid, _grid_to_z(grid, z_table)) for t in (start, end)]
        sides = {p[1] for p in placed}
        if len(sides) != 1:  # a band round the leading edge is not a cap
            continue
        g0, g1 = float(grid[0]), float(grid[-1])
        thickness = layer.get("thickness")
        if isinstance(thickness, Mapping) and thickness.get("grid"):
            # a layer exists only over its own grid, whatever span its arcs cover
            g0 = max(g0, float(np.min(thickness["grid"])))
            g1 = min(g1, float(np.max(thickness["grid"])))
        rows.append((start, end, g0, g1))

    def at(z: float) -> dict[str, tuple[float, float]] | None:
        g = _grid_of_z(float(z), z_table)
        zc = _clip_z(float(z), geo)
        out: dict[str, tuple[float, float]] = {}
        for start, end, g0, g1 in rows:
            if not g0 - _TOL.parameter <= g <= g1 + _TOL.parameter:
                continue
            p = arc(zc, float(np.interp(g, *start)))
            q = arc(zc, float(np.interp(g, *end)))
            if p[1] != q[1]:
                continue
            lo, hi = min(p[0], q[0]), max(p[0], q[0])
            if hi - lo <= _NO_ARC:
                continue
            if p[1] in out:
                lo, hi = min(lo, out[p[1]][0]), max(hi, out[p[1]][1])
            out[p[1]] = (lo, hi)
        if not out and rows:
            return {}  # the file's caps are not live here: no caps, not the base layout's
        return out if set(out) == {"suction", "pressure"} else None

    return at


def cap_union_table_from_windio_structure(
    structure: Mapping[str, Any], geo, z_of_s: np.ndarray | Sequence | None = None,
    *,
    cap_id=None,
    arc_convention: str = "surface",
) -> tuple[np.ndarray, np.ndarray] | None:
    """``(z, values)``, values ``(n, 2)``: the union of both sides' cap windows at each
    cap grid point where both sides have a cap (the wall-region graph's cap anchors)."""
    series = cap_side_series_from_windio_structure(structure, geo, z_of_s, cap_id=cap_id,
                                                   arc_convention=arc_convention)
    if not series:
        return None
    zs = np.unique(np.concatenate([z for _s, z, _r in series]))
    keep, vals = [], []
    for z in zs:
        w = _side_windows_at(series, float(z))
        if set(w) == {"suction", "pressure"}:
            keep.append(float(z))
            vals.append((min(w["suction"][0], w["pressure"][0]),
                         max(w["suction"][1], w["pressure"][1])))
    if not keep:
        return None
    if len(keep) == 1:
        keep.append(keep[0] + 1e-9)
        vals.append(vals[0])
    return np.asarray(keep), np.asarray(vals, float)


__all__ = [
    "ARC_CONVENTIONS",
    "ArcConventionEvidence",
    "arc_point",
    "detect_arc_convention",
    "cap_layer_sides_from_windio_structure",
    "cap_side_series_from_windio_structure",
    "cap_side_windows_fn_from_windio_structure",
    "cap_union_table_from_windio_structure",
    "section_arc_loop",
    "section_arc_map",
    "web_feet_fn_from_windio_structure",
    "web_feet_series_from_windio_structure",
    "web_midpoint_laws_from_windio_structure",
]
