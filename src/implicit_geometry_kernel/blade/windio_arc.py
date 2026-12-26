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
import weakref
from dataclasses import dataclass
from typing import Any

import numpy as np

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


def _is_base_segment(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> bool:
    """Whether ``b -> c`` (``c`` the trailing-edge end point) is a blunt base listed as
    points rather than the last piece of a surface: it is steeper than 45 degrees and
    turns more than 20 degrees from ``a -> b``. A round end is as steep but turns
    little at each point; a sharp trailing edge is not steep."""
    before, last = b - a, c - b
    n0, n1 = float(np.linalg.norm(before)), float(np.linalg.norm(last))
    if n0 <= 0.0 or n1 <= 0.0:
        return False
    turn = float(np.arccos(np.clip(float(before @ last) / (n0 * n1), -1.0, 1.0)))
    return bool(turn > np.radians(20.0) and abs(last[1]) > abs(last[0]))


def section_arc_loop(x: np.ndarray, upper: np.ndarray, lower: np.ndarray, *,
                     arc_convention: str = "surface",
                     ) -> tuple[np.ndarray, np.ndarray, int]:
    """The unit-chord OML as an open polyline TE (suction) -> LE -> TE (pressure).

    Returns ``(points, arc, i_le)``: the points, their arc fractions (0 at the suction
    trailing edge, 1 at the pressure one) and the leading-edge index.

    The arc runs along the two surfaces only, never along a blunt base. Where the base
    is open (the surfaces end apart) it is not among the points. Where the section
    lists it (each surface runs on down the base to a common end point, a corner
    before the last segment) those two segments have no arc length: the arc is 0 all
    along the suction half of the base and 1 all along the pressure half.

    With ``arc_convention="with_base"`` (windIO 2) the base is part of the arc: an
    open base gets the mid-point of its two ends as the first and last point, so
    the arc starts and ends there, and a listed base keeps its two segments' length.
    On a closed sharp trailing edge the two conventions agree.
    """
    with_base = _check_convention(arc_convention) == "with_base"
    x = np.asarray(x, float)
    su = np.column_stack([x[::-1], np.asarray(upper, float)[::-1]])
    pr = np.column_stack([x[1:], np.asarray(lower, float)[1:]])
    pts = np.vstack([su, pr])
    i_le = len(x) - 1
    if with_base and np.linalg.norm(pts[0] - pts[-1]) > 1e-9:
        mid = 0.5 * (pts[0] + pts[-1])
        pts = np.vstack([mid, pts, mid])
        i_le += 1
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    if not with_base and len(pts) >= 7 and np.linalg.norm(pts[0] - pts[-1]) <= 1e-9:
        if _is_base_segment(pts[2], pts[1], pts[0]):
            seg[0] = 0.0
        if _is_base_segment(pts[-3], pts[-2], pts[-1]):
            seg[-1] = 0.0
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    return pts, cum / cum[-1], i_le


def _arc_lengths(x: np.ndarray, upper: np.ndarray, lower: np.ndarray) -> tuple[float, float]:
    """Unit-chord arc length of the section under each convention: ``(surface, with_base)``."""
    lengths = []
    for convention in ARC_CONVENTIONS:
        pts, _arc, _ = section_arc_loop(x, upper, lower, arc_convention=convention)
        seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        if convention == "surface" and len(pts) >= 7 and np.linalg.norm(pts[0] - pts[-1]) <= 1e-9:
            if _is_base_segment(pts[2], pts[1], pts[0]):
                seg[0] = 0.0
            if _is_base_segment(pts[-3], pts[-2], pts[-1]):
                seg[-1] = 0.0
        lengths.append(float(seg.sum()))
    return lengths[0], lengths[1]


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

    Anchors that give a ``width`` in metres and both arc tables are the
    evidence: at each of their grid points, the width over the arc span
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
            if w <= 0.0 or span <= 1e-6:
                continue
            z = _clip_z(float(_grid_to_z(np.asarray([g]), z_table)[0]), geo)
            chord, _tw, _pa, _off, (x, upper, lower) = geo.interpolate(round(z, 9))
            surface, with_base = _arc_lengths(np.asarray(x, float), np.asarray(upper, float),
                                              np.asarray(lower, float))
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
    sample of the width and the other arc and at each of the blade's stations
    (BG-139). Where it names both, the file's two tables stand. The anchors are
    copied; ``structure`` is unchanged.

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
            chord, _tw, _pa, _off, (x, upper, lower) = geo.interpolate(round(z, 9))
            length = _arc_lengths(np.asarray(x, float), np.asarray(upper, float),
                                  np.asarray(lower, float))[ARC_CONVENTIONS.index(conv)]
            share = float(np.interp(g, *w_table)) / (length * float(chord))
            arc = float(np.interp(g, *base)) + (share if handle == "end_nd_arc" else -share)
            values.append(min(max(arc, 0.0), 1.0))
        out_anchors.append({**row, handle: {"grid": grid.tolist(), "values": values}})
    return {**structure, "anchors": out_anchors}


def arc_point(x: np.ndarray, upper: np.ndarray, lower: np.ndarray, s: float, *,
              arc_convention: str = "surface") -> tuple[float, float, str]:
    """``(x, y, side)`` of the unit-chord OML point at arc fraction ``s``."""
    pts, arc, i_le = section_arc_loop(x, upper, lower, arc_convention=arc_convention)
    u = float(np.clip(s, 0.0, 1.0))
    px = float(np.interp(u, arc, pts[:, 0]))
    py = float(np.interp(u, arc, pts[:, 1]))
    return px, py, "suction" if u <= arc[i_le] else "pressure"


def section_arc_map(geo, *, arc_convention: str = "surface") -> ArcMap:
    """``f(z, s) -> (chord fraction, side)`` of arc fraction ``s`` on ``geo``'s section."""
    _check_convention(arc_convention)
    cache: dict[float, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}

    def at(z: float, s: float) -> tuple[float, str]:
        key = round(float(z), 9)
        if key not in cache:
            *_, (x, upper, lower) = geo.interpolate(key)
            cache[key] = (np.asarray(x, float), np.asarray(upper, float),
                          np.asarray(lower, float))
        px, _py, side = arc_point(*cache[key], s, arc_convention=arc_convention)
        return px, side

    return at


# ----------------------------------------------------------------------------- laws as data
# A blade read from a file keeps its span laws as records, not closures, so its
# definition is plain data the archive can store (decision 0054, rule 5). Each law
# below holds the arcs it places and a `SectionArcs`: the outer shape they are
# measured on, as a definition record, built once per process when first evaluated.
_BUILT: "weakref.WeakKeyDictionary[SectionArcs, Any]" = weakref.WeakKeyDictionary()


@dataclass(eq=False)
class SectionArcs:
    """Arc fractions placed on the sections of an outer shape (the shape as a record).

    ``outline`` is the :class:`~implicit_geometry_kernel.blade.BladeDefinition` of the
    outer shape the arcs are measured on; ``arc_convention`` as
    :func:`section_arc_map`. The geometry and its arc map are built on first use and
    are not part of the record.
    """

    outline: Any
    arc_convention: str = "surface"

    @classmethod
    def on(cls, geo, arc_convention: str = "surface") -> "SectionArcs":
        """The arcs on ``geo``'s sections, keeping ``geo`` as the built shape."""
        out = cls(geo.definition, arc_convention)
        _BUILT[out] = (geo, section_arc_map(geo, arc_convention=arc_convention))
        return out

    def _built(self):
        hit = _BUILT.get(self)
        if hit is None:
            from implicit_geometry_kernel.blade.loft import BladeGeometry

            geo = BladeGeometry(self.outline)
            hit = _BUILT[self] = (geo, section_arc_map(geo, arc_convention=self.arc_convention))
        return hit

    @property
    def geo(self):
        """The outer shape, built."""
        return self._built()[0]

    def arc(self, z: float, s: float) -> tuple[float, str]:
        """``(chord fraction, side)`` of arc fraction ``s`` on the section at ``z``."""
        return self._built()[1](z, s)


@dataclass(eq=False)
class WebFeetLaw:
    """``f(z) ->`` the ``(suction, pressure)`` chord fractions of each web live at ``z``."""

    arcs: SectionArcs
    z_table: Any
    rows: tuple

    def __call__(self, z: float) -> tuple[tuple[float, float], ...]:
        out = []
        for start, end, window in self.rows:
            if window is not None and not window[0] - 1e-9 <= float(z) <= window[1] + 1e-9:
                continue
            su, pr = _placed_feet(self.arcs.arc, self.arcs.geo, self.z_table, z, start, end)
            if 0.0 < su < 1.0 and 0.0 < pr < 1.0:
                out.append((su, pr))
        out.sort(key=lambda p: p[0] + p[1])
        return tuple(out)


@dataclass(eq=False)
class WebMidpointLaw:
    """``f(z) ->`` the chord fraction mid-way between one web's two feet."""

    arcs: SectionArcs
    z_table: Any
    start: Any
    end: Any

    def __call__(self, z: float) -> float:
        su, pr = _placed_feet(self.arcs.arc, self.arcs.geo, self.z_table, z, self.start, self.end)
        return 0.5 * (su + pr)


@dataclass(eq=False)
class CapWindowsLaw:
    """``f(z) -> {"suction": (lo, hi), "pressure": (lo, hi)}`` or ``None`` (see
    :func:`cap_side_windows_fn_from_windio_structure`)."""

    arcs: SectionArcs
    z_table: Any
    rows: tuple

    def __call__(self, z: float) -> dict[str, tuple[float, float]] | None:
        g = _grid_of_z(float(z), self.z_table)
        zc = _clip_z(float(z), self.arcs.geo)
        out: dict[str, tuple[float, float]] = {}
        for start, end, g0, g1 in self.rows:
            if not g0 - _TOL.parameter <= g <= g1 + _TOL.parameter:
                continue
            p = self.arcs.arc(zc, float(np.interp(g, *start)))
            q = self.arcs.arc(zc, float(np.interp(g, *end)))
            if p[1] != q[1]:
                continue
            lo, hi = min(p[0], q[0]), max(p[0], q[0])
            if hi - lo <= 1e-6:
                continue
            if p[1] in out:
                lo, hi = min(lo, out[p[1]][0]), max(hi, out[p[1]][1])
            out[p[1]] = (lo, hi)
        return out if set(out) == {"suction", "pressure"} else None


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


def _web_midpoint(arcs: SectionArcs, z_table, start, end) -> Callable[[float], float]:
    """Chord-fraction midpoint of one web, with the feet bound for this web."""
    return WebMidpointLaw(arcs, z_table, start, end)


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
    arcs = SectionArcs.on(geo, arc_convention)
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
            _web_midpoint(arcs, z_table, start, end),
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
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    webs = [w for w in (structure.get("webs") or ()) if isinstance(w, Mapping)]
    rows = []
    for web, (_name, _law, window) in zip(webs, laws):
        start, end = _web_start_end(web, anchors)
        rows.append((start, end, window))
    return WebFeetLaw(SectionArcs.on(geo, arc_convention), z_table, tuple(rows))


def _cap_decision(layer: Mapping[str, Any], cap_id) -> str:
    """``yes``, ``band`` or ``no``.

    The default (``cap_id is None``) is the name rule: a non-web layer whose
    name contains ``spar`` or ``cap``. A sequence of names is an explicit list.
    ``"between_webs"`` also keeps a non-web layer whose placed band sits
    between the outermost web feet, which is how a keypoint-named file (no
    ``cap`` in the name) still yields caps.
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


def _band_between_webs(lo: float, hi: float, feet) -> bool:
    if not feet or len(feet) < 2:
        return False
    left = min(min(a, b) for a, b in feet)
    right = max(max(a, b) for a, b in feet)
    return left - 1e-4 <= float(lo) and float(hi) <= right + 1e-4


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
    feet_fn = web_feet_fn_from_windio_structure(structure, geo, z_of_s, arc_convention=arc_convention) if cap_id == "between_webs" else None
    out: list[tuple[str, str, np.ndarray, np.ndarray]] = []
    for layer in structure.get("layers") or ():
        if not isinstance(layer, Mapping):
            continue
        decision = _cap_decision(layer, cap_id)
        if decision == "no":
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
        if decision == "band":
            if feet_fn is None or not any(
                _band_between_webs(lo, hi, feet_fn(float(z))) for z, (lo, hi) in zip(zs, rows)
            ):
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
        if hi - lo <= 1e-6:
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
    :func:`web_feet_fn_from_windio_structure`); ``None`` where a side has none, and
    ``None`` overall when the file has no caps on both sides."""
    series = cap_side_series_from_windio_structure(structure, geo, z_of_s, cap_id=cap_id,
                                                   arc_convention=arc_convention)
    if not {s for s, *_ in series} >= {"suction", "pressure"}:
        return None
    anchors = _anchors_by_name(structure)
    arc = section_arc_map(geo, arc_convention=arc_convention)
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    rows = []
    feet_fn = web_feet_fn_from_windio_structure(structure, geo, z_of_s, arc_convention=arc_convention) if cap_id == "between_webs" else None
    for layer in structure.get("layers") or ():
        if not isinstance(layer, Mapping):
            continue
        decision = _cap_decision(layer, cap_id)
        if decision == "no":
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
        if decision == "band":
            samples = []
            for g, zg in zip(grid, _grid_to_z(grid, z_table)):
                p = arc(_clip_z(zg, geo), float(np.interp(g, *start)))
                q = arc(_clip_z(zg, geo), float(np.interp(g, *end)))
                samples.append((float(zg), min(p[0], q[0]), max(p[0], q[0])))
            if feet_fn is None or not any(
                _band_between_webs(lo, hi, feet_fn(z)) for z, lo, hi in samples
            ):
                continue
        rows.append((start, end, float(grid[0]), float(grid[-1])))

    return CapWindowsLaw(SectionArcs.on(geo, arc_convention), z_table, tuple(rows))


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
