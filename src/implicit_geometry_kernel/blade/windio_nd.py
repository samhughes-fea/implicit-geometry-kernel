"""Read windIO ``structure`` anchors into kernel chord fractions.

windIO ``nd_arc`` is normalized airfoil arc length: 0 and 1 at the trailing
edge, ~0.5 at the leading edge. A flapwise web's two feet share

``x/c = 1 - 2 min(s, 1-s)``

(LE = 0, TE = 1).

Span tables interpolate that map at each ``z``. The median helpers stay for
G8 and for span-constant layouts. ``nd_arc`` is never rewritten as
root-anchored metres.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any, Callable

import numpy as np
from scipy.integrate import trapezoid

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL


def nd_arc_to_chord_frac(s: float) -> float:
    """Map windIO ``nd_arc`` to chord fraction from the leading edge."""
    u = float(np.clip(s, 0.0, 1.0))
    return float(1.0 - 2.0 * min(u, 1.0 - u))


#: Arc fraction: a layer this close to both ends of its web, or of the outline, covers the whole of it.
_WHOLE_ARC = 1e-6

#: Span fraction between the two rows of a span position given twice (:func:`_apart`): more than the
#: coincidence tolerance on a blade of any length, so a section is never on both sides of the step.
_STEP = 10.0 * _TOL.parameter


def _apart(grid: np.ndarray) -> np.ndarray:
    """``grid`` with the first of two equal neighbours moved inboard by ``_STEP``.

    A span position given twice is a step: the first value holds up to it and the second from it on.
    Interpolation at one position returns one of the two, and the other's side was lost (BG-273).
    """
    same = np.flatnonzero(np.diff(grid) == 0.0)
    if not same.size:
        return grid
    out = np.array(grid, float)
    out[same] -= _STEP
    return out


def _gaps(block: Any) -> list[str]:
    """The rows of a ``grid``/``values`` table with no value or no position (``null`` or not a finite number)."""
    if not isinstance(block, Mapping):
        return []
    try:
        values, grid = (None if block.get(k) is None else np.asarray(block[k], float) for k in ("values", "grid"))
    except (TypeError, ValueError):
        return []  # not a table of numbers: refused where it is read
    out = []
    if values is not None and values.size and values.ndim:
        for i in np.flatnonzero(~np.isfinite(values.reshape(len(values), -1)).all(axis=1)):
            at = "" if grid is None or not i < grid.size else f" (grid {grid.reshape(-1)[i]:g})"
            out.append(f"no value in row {i + 1}{at}")
    if grid is not None and grid.ndim:
        out += [f"no grid position in row {i + 1}" for i in np.flatnonzero(~np.isfinite(grid.reshape(-1)))]
    return out


def _raise_gaps(gaps: Sequence[str]) -> None:
    """Refuse a file whose tables have the ``gaps`` listed, each naming its table and row (BG-306)."""
    if gaps:
        raise ValueError(
            "a windIO table must have a value in every row, and these do not: " + "; ".join(gaps)
            + ". windIO gives no rule for a missing value, so fill it in or take the row out (BG-306)")


#: The tables the reader takes from a row of ``structure``.
_ROW_TABLES = ("thickness", "thickness_table", "start_nd_arc", "end_nd_arc", "width")


def _refuse_missing_values(structure: Mapping[str, Any]) -> None:
    """Refuse a ``structure`` with a missing value in any table the reader takes (BG-306).

    Those are the thickness, arcs and widths of the layers, webs, anchors (the webs' own too) and
    ribs, and the offsets of the web planes.

    Raises
    ------
    ValueError
        Naming every such table and its rows.
    """
    gaps: list[str] = []

    def look(rows: Any, kind: str) -> None:
        for i, row in enumerate(rows if isinstance(rows, Sequence) else (rows,)):
            if not isinstance(row, Mapping):
                continue
            who = f"{kind} {str(row.get('name', i + 1))!r}"
            plane = row.get("plane_intersection")
            tables = [(key, row.get(key)) for key in _ROW_TABLES]
            tables.append(("plane_intersection offset", plane.get("offset") if isinstance(plane, Mapping) else None))
            gaps.extend(f"{who}, {key}: {gap}" for key, block in tables for gap in _gaps(block))
            look(row.get("anchors") or (), f"{who}, anchor")

    for key, kind in (("layers", "layer"), ("webs", "web"), ("anchors", "anchor"),
                      ("ribs", "rib"), ("bulkheads", "bulkhead"), ("transverse", "transverse member")):
        look(structure.get(key) or (), kind)
    _raise_gaps(gaps)


def _nd_table(block: Any) -> tuple[np.ndarray, np.ndarray] | None:
    if not isinstance(block, Mapping):
        return None
    if "values" not in block:
        return None
    _raise_gaps(_gaps(block))  # for a caller that did not check the whole structure
    values = np.asarray(block["values"], float).reshape(-1)
    if values.size == 0:
        return None
    grid = block.get("grid")
    if grid is None:
        grid = np.linspace(0.0, 1.0, values.size)
    return _apart(np.asarray(grid, float).reshape(-1)), values


def resolve_nd_arc_table(block: Any, anchors: Mapping[str, Any]) -> tuple[np.ndarray, np.ndarray] | None:
    """Inline ``grid``/``values``, or ``anchor.name`` + ``handle`` into ``anchors``."""
    direct = _nd_table(block)
    if direct is not None:
        return direct
    if not isinstance(block, Mapping):
        return None
    ref = block.get("anchor")
    if not isinstance(ref, Mapping):
        return None
    host = anchors.get(str(ref.get("name", "")))
    if not isinstance(host, Mapping):
        return None
    handle = str(ref.get("handle", "start_nd_arc"))
    return _nd_table(host.get(handle))


def _frac_along(start: tuple[np.ndarray, np.ndarray],
                end: tuple[np.ndarray, np.ndarray] | None) -> tuple[np.ndarray, np.ndarray]:
    """The chord fraction half way between two arc tables, at the rows of both (BG-286)."""
    g = start[0] if end is None else np.unique(np.concatenate([start[0], end[0]]))
    arcs = np.column_stack([np.interp(g, *table) for table in (start, end) if table is not None])
    fracs = np.array([np.mean([nd_arc_to_chord_frac(float(s)) for s in row]) for row in arcs])
    return g, fracs


def _median_of_fracs(fracs: np.ndarray) -> float | None:
    arr = np.asarray(fracs, float)
    interior = arr[(arr > 0.02) & (arr < 0.98)]
    if interior.size == 0:
        interior = arr
    if interior.size == 0:
        return None
    return round(float(np.median(interior)), 6)


def _median_chord_frac(start: tuple[np.ndarray, np.ndarray],
                       end: tuple[np.ndarray, np.ndarray] | None) -> float | None:
    _, fracs = _frac_along(start, end)
    return _median_of_fracs(fracs)


def _anchors_by_name(structure: Mapping[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for row in structure.get("anchors") or ():
        if isinstance(row, Mapping) and row.get("name"):
            out[str(row["name"])] = row
    return out


#: Key under which :func:`end_webs_with_their_layers` writes the first and last rows,
#: in grid units, where a web's layers have thickness. A web with no plane has its arc tables
#: read only on those rows (BG-314): a row where it has no layer may hold a placeholder.
ARC_ROWS_KEY = "arc_rows_nd_span"


def _web_start_end(web: Mapping[str, Any], anchors: Mapping[str, Any], *, rows: bool = True):
    name = str(web.get("name", ""))
    host = anchors.get(name, web)
    start = resolve_nd_arc_table(host.get("start_nd_arc") if isinstance(host, Mapping) else None, anchors)
    if start is None:
        start = resolve_nd_arc_table(web.get("start_nd_arc"), anchors)
    end = resolve_nd_arc_table(host.get("end_nd_arc") if isinstance(host, Mapping) else None, anchors)
    if end is None:
        end = resolve_nd_arc_table(web.get("end_nd_arc"), anchors)
    if rows:
        held = _good_rows(web, anchors)
        if held is not None and held[1] >= held[0]:
            start = _rows_within(start, held)
            end = _rows_within(end, held)
    return start, end


def _refuse_part_web_layers(structure: Mapping[str, Any]) -> None:
    """Refuse a layer that covers only part of its web (BG-290).

    A layer on a web gives its ends on the web's own arc, 0 to 1 from foot to foot, through an
    anchor in the web's ``anchors``. The reader places it on the whole web, so any other arcs
    would give it material the file does not. Ends that name no anchor of the web are not read.

    Raises
    ------
    ValueError
        Naming the layers and the part of the web each covers.
    """
    webs = {str(web.get("name", "")): _anchors_by_name(web)
            for web in structure.get("webs") or () if isinstance(web, Mapping)}
    partial = []
    for layer in structure.get("layers") or ():
        anchors = webs.get(str(layer.get("web"))) if isinstance(layer, Mapping) and layer.get("web") else None
        if not anchors:
            continue
        start, end = (resolve_nd_arc_table(layer.get(h), anchors) for h in ("start_nd_arc", "end_nd_arc"))
        if start is None or end is None:
            continue
        a, b = (start[1], end[1]) if start[1].mean() <= end[1].mean() else (end[1], start[1])
        if a.max() > _WHOLE_ARC or b.min() < 1.0 - _WHOLE_ARC:
            partial.append(f"{layer.get('name', '')!r} on {layer['web']!r} (arc {a.max():g} to {b.min():g} at its narrowest)")
    if partial:
        raise ValueError(
            "the reader places a web's layer on the whole web, and these cover only part of theirs: "
            + ", ".join(partial) + "; give each the whole web, with the thickness that keeps its material, "
            "or leave it out (BG-290)")


def _good_rows(web: Mapping[str, Any], anchors: Mapping[str, Any]) -> tuple[float, float] | None:
    """The span, in grid units, over which a web's arc rows are positions, not placeholders (BG-314).

    Where the web has a plane, the rows its plane covers: a file that lists every web on every
    row puts a placeholder outside it. Without a plane, the rows where the web has layers (and
    inside its span). Past the last good row the web holds that row's position."""
    host = anchors.get(str(web.get("name", "")), web)
    for block in (host, web):
        plane = _offset_grid_range(block)
        if plane is not None:
            return plane
    held = web_span_extent(web, anchors)
    layered = web.get(ARC_ROWS_KEY)
    if layered is not None:
        held = layered if held is None else (max(held[0], layered[0]), min(held[1], layered[1]))
    return held


def _rows_within(table, rows) -> tuple[np.ndarray, np.ndarray] | None:
    """``table`` with only its rows in ``rows`` (grid units); unchanged where none is."""
    if table is None:
        return None
    grid, values = np.asarray(table[0], float), np.asarray(table[1], float)
    keep = (grid >= float(rows[0]) - _TOL.parameter) & (grid <= float(rows[1]) + _TOL.parameter)
    if not keep.any():
        return table
    return grid[keep], values[keep]


def _span_extent(block: Mapping[str, Any]) -> tuple[float, float] | None:
    """Optional ``start_nd_span`` / ``end_nd_span`` as a closed interval in grid units."""
    lo = block.get("start_nd_span", block.get("span_start"))
    hi = block.get("end_nd_span", block.get("span_end"))
    if lo is None or hi is None:
        return None
    a, b = float(lo), float(hi)
    return (min(a, b), max(a, b))


def _grid_range(table: tuple[np.ndarray, np.ndarray] | None) -> tuple[float, float] | None:
    if table is None or len(table[0]) == 0:
        return None
    return float(np.min(table[0])), float(np.max(table[0]))


def _offset_grid_range(block: Any) -> tuple[float, float] | None:
    if not isinstance(block, Mapping):
        return None
    plane = block.get("plane_intersection")
    offset = plane.get("offset") if isinstance(plane, Mapping) else None
    grid = offset.get("grid") if isinstance(offset, Mapping) else None
    if grid is None or len(grid) == 0:
        return None
    g = np.asarray(grid, float)
    return float(g.min()), float(g.max())


def web_span_extent(web: Mapping[str, Any], anchors: Mapping[str, Any]) -> tuple[float, float] | None:
    """Span window of a web in windIO grid units, or ``None`` for the whole blade.

    An explicit ``start_nd_span`` / ``end_nd_span`` wins. Otherwise the web exists
    where it is defined: the grid of its ``nd_arc`` tables, narrowed to the grid of
    its ``plane_intersection`` offset when it has one. Outside the offset grid a
    precomputed ``nd_arc`` table only holds placeholders (in IEA-10-198 every web
    reads 0.217 / 0.717 at the root), so those points are not web positions.
    """
    host = anchors.get(str(web.get("name", "")), web)
    for block in (host, web):
        if isinstance(block, Mapping):
            explicit = _span_extent(block)
            if explicit is not None:
                return explicit
    # the span the file's tables give, not the rows a web's position is read on
    start, end = _web_start_end(web, anchors, rows=False)
    ranges = [r for r in (_grid_range(start), _grid_range(end)) if r is not None]
    for block in (host, web):
        off = _offset_grid_range(block)
        if off is not None:
            ranges.append(off)
            break
    if not ranges:
        return None
    lo = max(r[0] for r in ranges)
    hi = min(r[1] for r in ranges)
    if hi < lo:
        return None
    return lo, hi


def _positive_range(table: tuple[np.ndarray, np.ndarray] | None) -> tuple[float, float] | None:
    """First and last grid points of a thickness table where it is positive."""
    if table is None:
        return None
    grid, values = table
    live = np.flatnonzero(np.asarray(values, float) > 0.0)
    if live.size == 0:
        return None
    return float(grid[live[0]]), float(grid[live[-1]])


#: Total thickness of its layers at which a web whose layers taper to nothing starts and
#: ends (BG-279), for a web whose thickest stack is at least ``WEB_END_GAUGE / WEB_END_SHARE``.
#: A wall cannot reach zero: the section is built at a scale set by its thinnest wall, so
#: the sliver of taper below it is left out, with a ``clamp`` event.
WEB_END_GAUGE = 1.0e-3
#: A thinner web starts and ends where its layers reach this share of its thickest stack,
#: so a web of any size keeps the same share of its taper and always reaches its end gauge.
WEB_END_SHARE = 0.05


def _crossing(grid: np.ndarray, total: np.ndarray, level: float, first: bool) -> float | None:
    """The first (or last) position where the piecewise-linear ``total`` reaches ``level``."""
    above = np.flatnonzero(total >= level)
    if above.size == 0:
        return None
    i = int(above[0] if first else above[-1])
    j = i - 1 if first else i + 1
    if j < 0 or j >= grid.size or total[j] >= level or grid[j] == grid[i]:
        return float(grid[i])
    w = (level - total[j]) / (total[i] - total[j])
    return float(grid[j] + w * (grid[i] - grid[j]))


def _stack_range(tables: list[tuple[np.ndarray, np.ndarray]], end_gauge: float):
    """``(lo, hi, lost)``: where a web's layers together are at least ``end_gauge`` thick,
    and the share of their thickness integral left outside; ``None`` where that is no span."""
    grid = np.unique(np.concatenate([g for g, _ in tables]))
    total = sum(np.interp(grid, g, v, left=0.0, right=0.0) for g, v in tables)
    lo = _crossing(grid, total, end_gauge, True)
    hi = _crossing(grid, total, end_gauge, False)
    if lo is None or hi is None or hi <= lo:
        return None
    whole = float(trapezoid(total, grid))
    cut = np.concatenate(([lo], grid[(grid > lo) & (grid < hi)], [hi]))
    kept = float(trapezoid(np.interp(cut, grid, total), cut))
    return lo, hi, (1.0 - kept / whole) if whole > 0.0 else 0.0


def end_webs_with_their_layers(structure: Mapping[str, Any], *,
                               end_gauge: float | None = None) -> dict[str, Any]:
    """``structure`` with each web's span narrowed to where its layers have thickness.

    A web with no layer carries nothing, so where the file gives a web layers, the web
    starts where the first of them begins and ends where the last ends (BG-142). Where
    they grow from nothing or fade to nothing, the web starts and ends where their
    total reaches an end gauge, found between the table's rows, so the taper above it
    is kept; the sliver below is left out with a ``clamp`` event that gives its share
    of the web's layers (BG-279). The end gauge is ``end_gauge`` where given (an error
    if the layers never reach it), else the smaller of ``WEB_END_GAUGE`` and
    ``WEB_END_SHARE`` of the web's thickest stack. A web the file gives no
    layer keeps its span. The narrowed span is written as the web's
    ``start_nd_span`` / ``end_nd_span`` (on its anchor too when the anchor carries
    one); ``structure`` is unchanged.
    """
    from implicit_geometry_kernel.provenance import emit_event

    webs = [w for w in (structure.get("webs") or ()) if isinstance(w, Mapping)]
    if not webs:
        return dict(structure)
    anchors = _anchors_by_name(structure)
    tables: dict[str, list[tuple[np.ndarray, np.ndarray]]] = {}
    for layer in structure.get("layers") or ():
        if not isinstance(layer, Mapping) or layer.get("web") in (None, ""):
            continue
        table = _nd_table(layer.get("thickness"))
        if table is not None and _positive_range(table) is not None:
            tables.setdefault(str(layer["web"]), []).append(
                (np.asarray(table[0], float), np.asarray(table[1], float)))
    lived: dict[str, list[tuple[float, float]]] = {}
    rows: dict[str, tuple[float, float]] = {}
    for name, tabs in tables.items():
        ranges = [r for t in tabs if (r := _positive_range(t)) is not None]
        rows[name] = (min(r[0] for r in ranges), max(r[1] for r in ranges))
        if end_gauge is None:
            grid = np.unique(np.concatenate([g for g, _ in tabs]))
            peak = float(np.max(sum(np.interp(grid, g, v, left=0.0, right=0.0) for g, v in tabs)))
            gauge = min(WEB_END_GAUGE, WEB_END_SHARE * peak)
        else:
            gauge = float(end_gauge)
        stack = _stack_range(tabs, gauge)
        if stack is None:
            raise ValueError(
                f"web {name!r}: its layers are never {gauge * 1e3:.3g} mm thick together over a span, "
                "so it has no start and end; give its layers thickness over a span, or a smaller end gauge")
        lo, hi, lost = stack
        lived[name] = [(lo, hi)]
        # a step is read as a taper over a coincident distance (BG-273): no taper is lost there
        if lost > _TOL.coincident:
            emit_event("clamp", "blade.windio_nd",
                       "a web starts or ends where its layers reach the end gauge; the taper below is left out",
                       web=name, end_gauge=gauge, start=lo, end=hi, lost_share=lost)
    for web in webs:
        name = str(web.get("name", ""))
        if name not in lived:
            continue
        lo, hi = lived[name][0]
        good = _good_rows({**web, ARC_ROWS_KEY: rows[name]}, anchors)
        start, _end = _web_start_end(web, anchors, rows=False)
        if good is None or start is None:
            continue
        # the rows left out that the web's own span would have read: those inside it, and the
        # row beyond each end of the good rows that the span reaches past
        grid = np.asarray(start[0], float)
        below, above = grid[grid < good[0] - _TOL.parameter], grid[grid > good[1] + _TOL.parameter]
        dropped = [g for g in below if g > lo or (lo < good[0] and g == below.max())]
        dropped += [g for g in above if g < hi or (hi > good[1] and g == above.min())]
        if dropped:
            emit_event("fallback", "blade.windio_nd",
                       "a web's arc rows where it has no layer are not read: it holds its last good row's position",
                       web=name, rows=[float(g) for g in dropped], held=good)
    spans: dict[str, tuple[float, float]] = {}
    for web in webs:
        name = str(web.get("name", ""))
        extent = web_span_extent(web, anchors)
        if name in lived and extent is not None:
            lo, hi = lived[name][0]
            if lo < extent[0] - _TOL.parameter or hi > extent[1] + _TOL.parameter:
                emit_event("clamp", "blade.windio_nd",
                           "a web's layers run past the span its file gives it; the web ends there",
                           web=name, layers=(lo, hi), web_span=extent)
    for web in webs:
        name = str(web.get("name", ""))
        if name not in lived:
            continue
        lo = min(r[0] for r in lived[name])
        hi = max(r[1] for r in lived[name])
        extent = web_span_extent(web, anchors)
        if extent is not None:
            lo, hi = max(lo, extent[0]), min(hi, extent[1])
        if hi > lo and (extent is None or lo > extent[0] or hi < extent[1]):
            spans[name] = (lo, hi)
    if not spans and not rows:
        return dict(structure)

    def narrowed(block: Mapping[str, Any]) -> Mapping[str, Any]:
        lo, hi = spans[str(block.get("name", ""))]
        out = {k: v for k, v in block.items() if k not in ("span_start", "span_end")}
        return {**out, "start_nd_span": lo, "end_nd_span": hi}

    def with_rows(block: Mapping[str, Any]) -> Mapping[str, Any]:
        name = str(block.get("name", ""))
        out = narrowed(block) if name in spans else block
        return {**out, ARC_ROWS_KEY: rows[name]} if name in rows else out

    out_webs = [with_rows(w) if isinstance(w, Mapping) else w for w in structure.get("webs") or ()]
    out_anchors = [narrowed(a) if isinstance(a, Mapping) and str(a.get("name", "")) in spans
                   and _span_extent(a) is not None else a for a in structure.get("anchors") or ()]
    out = {**structure, "webs": out_webs}
    if "anchors" in structure:
        out["anchors"] = out_anchors
    return out


def _crop_to(grid: np.ndarray, fr: np.ndarray, extent: tuple[float, float] | None) -> tuple[np.ndarray, np.ndarray]:
    """Table points inside the web's span window (placeholders outside it dropped)."""
    if extent is None:
        return grid, fr
    keep = (grid >= extent[0] - _TOL.parameter) & (grid <= extent[1] + _TOL.parameter)
    if int(keep.sum()) < 1:
        return grid, fr
    return grid[keep], fr[keep]


def _grid_to_z(grid: np.ndarray, z_of_s: np.ndarray | None) -> np.ndarray:
    g = np.asarray(grid, float).reshape(-1)
    if z_of_s is None:
        return g
    table = np.asarray(z_of_s, float)
    if table.ndim != 2 or table.shape[1] < 2:
        return g
    return np.interp(g, table[:, 0], table[:, 1])


def _z_of_grid(grid_s: float, z_of_s: np.ndarray | None) -> float:
    if z_of_s is None:
        return float(grid_s)
    table = np.asarray(z_of_s, float)
    return float(np.interp(float(grid_s), table[:, 0], table[:, 1]))


def web_positions_from_windio_structure(structure: Mapping[str, Any]) -> tuple[float, ...] | None:
    """LE→TE span-median chord fractions for ``structure.webs``, or ``None`` if unusable."""
    webs = [w for w in (structure.get("webs") or ()) if isinstance(w, Mapping)]
    if not webs:
        return None
    anchors = _anchors_by_name(structure)
    fracs: list[float] = []
    for web in webs:
        start, end = _web_start_end(web, anchors)
        if start is None:
            return None
        frac = _median_chord_frac(start, end)
        if frac is None:
            return None
        fracs.append(frac)
    ordered = tuple(sorted(fracs))
    if len(ordered) != len(set(np.round(ordered, 6))) or any(not 0.0 < f < 1.0 for f in ordered):
        return None
    if any(b - a <= 0.0 for a, b in zip(ordered, ordered[1:])):
        return None
    return ordered


def web_position_table_from_windio_structure(
    structure: Mapping[str, Any],
    z_of_s: np.ndarray | Sequence | None = None,
) -> tuple[np.ndarray, np.ndarray] | None:
    """Span table ``(z, values)`` with ``values`` shape ``(n, n_webs)``, LE→TE columns.

    Grid on each nd_arc table is windIO spanwise position; ``z_of_s`` is
    ``(s, z)`` as in example 08. Webs outside an optional span window are
    still present in the table (clamped); the callable interpolator drops them.
    """
    webs = [w for w in (structure.get("webs") or ()) if isinstance(w, Mapping)]
    if not webs:
        return None
    anchors = _anchors_by_name(structure)
    series: list[tuple[np.ndarray, np.ndarray]] = []
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    for web in webs:
        start, end = _web_start_end(web, anchors)
        if start is None:
            return None
        g, fr = _crop_to(*_frac_along(start, end), web_span_extent(web, anchors))
        series.append((_grid_to_z(g, z_table), fr))
    z_all = np.unique(np.concatenate([z for z, _ in series]))
    if z_all.size < 1:
        return None
    if z_all.size == 1:
        z_all = np.array([z_all[0], z_all[0] + 1e-9], float)
        cols = np.column_stack([np.full(2, float(np.interp(z_all[0], z, fr))) for z, fr in series])
    else:
        cols = np.column_stack([np.interp(z_all, z, fr) for z, fr in series])
    order = np.argsort(np.median(cols, axis=0))
    cols = cols[:, order]
    if np.any(~np.isfinite(cols)):
        return None
    return z_all, cols


def web_positions_fn_from_windio_structure(
    structure: Mapping[str, Any],
    z_of_s: np.ndarray | Sequence | None = None,
) -> Callable[[float], tuple[float, ...]] | None:
    """``f(z) →`` increasing chord fractions of webs whose span window covers ``z``."""
    table = web_position_table_from_windio_structure(structure, z_of_s)
    if table is None:
        return None
    z_grid, cols = table
    webs = [w for w in (structure.get("webs") or ()) if isinstance(w, Mapping)]
    anchors = _anchors_by_name(structure)
    extents: list[tuple[float, float] | None] = []
    medians = np.median(cols, axis=0)
    web_order = np.argsort(medians)
    z_table = None if z_of_s is None else np.asarray(z_of_s, float)
    ordered_webs = [webs[int(i)] for i in web_order]
    for web in ordered_webs:
        extent = web_span_extent(web, anchors)
        if extent is None:
            extents.append(None)
        else:
            extents.append((_z_of_grid(extent[0], z_table), _z_of_grid(extent[1], z_table)))

    def at_z(z: float) -> tuple[float, ...]:
        row = tuple(float(np.interp(float(z), z_grid, cols[:, j])) for j in range(cols.shape[1]))
        kept = []
        for j, frac in enumerate(row):
            window = extents[j]
            if window is not None and not (window[0] - _TOL.coincident <= float(z) <= window[1] + _TOL.coincident):
                continue
            if not 0.0 < frac < 1.0:
                continue
            kept.append(frac)
        kept.sort()
        return tuple(kept)

    return at_z
