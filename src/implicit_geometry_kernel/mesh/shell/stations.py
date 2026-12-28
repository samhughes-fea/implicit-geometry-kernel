"""Span stations of the shell mesh: target edge length, anchor and drop stations, grading.

Part of :mod:`implicit_geometry_kernel.mesh.shell.shell_mesh`, split out of it in 0.9.4.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np

from implicit_geometry_kernel.blade.topology.crossings import (
    ShellEvent,
    anchor_stations as _anchor_stations,
    closure_events as _closure_events,
    key_crossing_stations,
    shell_events as _shell_events,
    unique_z as _unique_z,
    web_events as _web_events,
)
from implicit_geometry_kernel.provenance import emit_event
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES


TIP_H_OVER_C = 0.05
"""Default shell edge as a fraction of the local chord. ``h`` or ``n_span`` leaves it off."""


def _chord_at(geo, z: float) -> float:
    return float(geo._span_scalar(getattr(geo, "_chord", None),
                                  [s.chord for s in geo.stations], float(z)))


def _target_edge(geo, z: float, h: float | None, h_over_c: float | None) -> float:
    """Local quad edge: ``h`` in metres, ``h_over_c`` times the local chord, or the smaller of the two."""
    s = None
    if h_over_c is not None:
        if float(h_over_c) <= 0.0:
            raise ValueError("h_over_c must be positive")
        s = float(h_over_c) * _chord_at(geo, z)
    if h is not None:
        if float(h) <= 0.0:
            raise ValueError("element size h must be positive")
        s = float(h) if s is None else min(float(h), s)
    if s is None or s <= 0.0:
        raise ValueError("element size must be positive")
    return s


def _n_bays(distance: float, s: float) -> int:
    """Equal bays whose step is closest to ``s`` and still inside ``[s/2, s]``.

    A gap of at most ``s`` is one bay, including a short gap between two anchors.
    """
    if s <= 0.0 or distance <= s * (1.0 + 1e-9):
        return 1
    lo = max(int(np.ceil(distance / s - 1e-9)), 1)
    hi = int(np.floor(2.0 * distance / s + 1e-9))
    if hi < lo:
        return lo
    target = distance / s
    return min(range(lo, hi + 1), key=lambda n: (abs(n - target), n))


#: The most one bay may be longer than the bay beside it (decision 0052, rule 4).
_PITCH_GROWTH = 2.0


def _graded_rows(a: float, b: float, s: float, before: float | None, after: float | None) -> list[float]:
    """Rows inside ``(a, b)`` whose pitch grows away from a short bay at either end.

    ``before`` and ``after`` are the lengths of the bays that end at ``a`` and
    start at ``b`` (``None`` where that bay is not short). The pitch follows
    the size function ``min(s, before * g**n, after * g**m)`` with ``g`` the
    growth :data:`_PITCH_GROWTH` and ``n``, ``m`` counted in bays from each
    end: rows stand at equal steps of its measure (equidistribution), so two
    neighbouring bays differ by at most ``g`` and none is longer than ``s``.
    """
    rate = float(np.log(_PITCH_GROWTH))
    z = np.linspace(a, b, 2001)
    size = np.full_like(z, float(s))
    if before is not None:
        size = np.minimum(size, before * np.exp(rate * _bays_from(z - a, before, rate)))
    if after is not None:
        size = np.minimum(size, after * np.exp(rate * _bays_from(b - z, after, rate)))
    measure = np.concatenate([[0.0], np.cumsum(0.5 * (1.0 / size[1:] + 1.0 / size[:-1]) * np.diff(z))])
    n = max(int(np.ceil(measure[-1] - 1e-9)), 1)
    return [float(v) for v in np.interp(np.arange(1, n) * measure[-1] / n, measure, z)]


def _bays_from(distance: np.ndarray, first: float, rate: float) -> np.ndarray:
    """How many bays from a short bay of length ``first`` a point at ``distance`` is, the pitch growing at ``rate``."""
    return np.log1p(rate * distance / first) / rate


def _level_rows(zs: Sequence[float]) -> list[float]:
    """``zs`` with bays halved until none is more than :data:`_PITCH_GROWTH` times as long as one beside it.

    A bay is halved only beside one shorter than its half, so no bay is made
    shorter than the shortest already there.
    """
    out = list(zs)
    most = _PITCH_GROWTH * (1.0 + DEFAULT_TOLERANCES.solve)
    i = 0
    while i < len(out) - 1:
        pitch = out[i + 1] - out[i]
        beside = [out[k + 1] - out[k] for k in (i - 1, i + 1) if 0 <= k < len(out) - 1]
        if beside and pitch > most * min(beside):
            out.insert(i + 1, 0.5 * (out[i] + out[i + 1]))
            i = max(i - 1, 0)  # the bay before now has a shorter one beside it
        else:
            i += 1
    return out


def _fill_gaps(stations: Sequence[float], s_at) -> tuple[float, ...]:
    """Fit regular stations into the gaps. ``s_at(z)`` is the local target edge.

    A gap beside a bay shorter than half the target edge (an event close to
    another row) is filled with rows whose pitch grows from that bay's
    (:func:`_graded_rows`); every other gap with equal bays. Where two bays side
    by side still differ by more than :data:`_PITCH_GROWTH` (events so close that
    both bays lie between two of them), the longer is halved (:func:`_level_rows`).
    """
    zs = sorted(float(z) for z in stations)
    if len(zs) < 2:
        return tuple(zs)
    size = [min(s_at(a), s_at(b)) for a, b in zip(zs, zs[1:])]
    short = [b - a < 0.5 * s for a, b, s in zip(zs, zs[1:], size)]
    out = [zs[0]]
    for i, z in enumerate(zs[1:]):
        start, s = zs[i], size[i]
        before = zs[i] - zs[i - 1] if i > 0 and short[i - 1] else None
        after = zs[i + 2] - zs[i + 1] if i + 1 < len(short) and short[i + 1] else None
        if not short[i] and (before is not None or after is not None):
            out.extend(_graded_rows(start, z, s, before, after))
        else:
            n = _n_bays(z - start, s)
            if n > 1:
                step = (z - start) / n
                out.extend(start + step * k for k in range(1, n))
        out.append(z)
    return _unique_z(_level_rows(out))


def _drop_stations(geo) -> tuple[float, ...]:
    """Span rows at the geometric entries and exits of the webs."""
    return _unique_z(event.z for event in _web_events(geo))


def _closure_contacts(geo, events) -> tuple[float, ...]:
    """Span rows at contact on either side of the finite closure."""
    return _unique_z(event.z for event in _closure_events(geo, events))


def _band_events(sub_partitions) -> tuple[ShellEvent, ...]:
    """Property boundaries with their owning bands when they specify a span window."""
    return tuple(ShellEvent(float(z), "band_window", band.name, change)
                 for band in sub_partitions if band.z_range is not None
                 for z, change in zip(band.z_range, ("seed", "termination")))


OBSERVED_EVENTS = ("web_intersection", "cap_closure_contact")
"""Event kinds located by bisection on the geometry that may share a row. Every other
kind is a row exactly: an authored ``z`` (a station, a rib), or a key crossing, whose
two lines must meet on a row until lines closer than ``e h`` are one line (decision
0052, rule 1). The end of a band's span window is authored too, and is a row exactly
unless it is closer than ``e h`` to another row (:func:`_window_rows`)."""


def _share_rows(events: Sequence[ShellEvent], rows: Sequence[float], s_at) -> tuple[float, ...]:
    """``rows`` with observed events closer than ``e h`` on one row (decision 0052, rule 3).

    ``rows`` holds a row at every event. An observed event within
    ``Tolerances.mesh_line`` times the local target edge ``s_at(z)`` of another row
    gives up its own and takes that one: the nearest row that is not an observed
    event's, else the first observed event of its cluster. Each event that moves is
    reported as a ``clamp`` event with its distance, at most that fraction of the edge.
    """
    e = DEFAULT_TOLERANCES.mesh_line
    observed = sorted((ev for ev in events if ev.kind in OBSERVED_EVENTS), key=lambda ev: ev.z)
    own = {float(ev.z) for ev in observed}
    kept = [float(z) for z in rows if float(z) not in own]
    for ev in observed:
        z = float(ev.z)
        reach = e * float(s_at(z))
        near = [r for r in kept if abs(r - z) <= reach]
        if not near:
            kept.append(z)
            continue
        row = min(near, key=lambda r: abs(r - z))
        emit_event("clamp", "mesh.shell.stations",
                   f"the {ev.change or ev.kind} of {ev.feature} at z = {z:.9g} m shares the mesh row at z = {row:.9g} m",
                   feature=ev.feature, event=ev.kind, event_z=z, row_z=row, distance=abs(row - z), reach=reach)
    return _unique_z(kept)

def _cut_row(z: float) -> float:
    """The span position of the section cut at or just outboard of ``z``.

    A section is cut at ``z`` rounded to nine decimals (``LoftGeometry._cut_key``).
    Where the wall steps at ``z`` and ``z`` rounds down, that cut is the wall
    inboard of the step, and the bay that starts on a row at ``z`` would take it
    (BG-245). The row stands on the next cut instead, less than a nanometre
    outboard, where the wall is the one the bay has.
    """
    cut = round(float(z), 9)
    return cut if cut >= float(z) else round(cut + DEFAULT_TOLERANCES.coincident, 9)


def _window_rows(rows: Sequence[float], sub_partitions, s_at,
                 report: bool = True) -> tuple[list[float], list[tuple[float, float] | None]]:
    """``rows`` with a row for each end of a band's span window, and each band's window in rows.

    The second value has one entry per band, in order: the two rows its window's
    ends stand on, or ``None`` for a band with no span window.

    An end takes the nearest row within ``Tolerances.mesh_line`` times the local
    target edge ``s_at(z)``: a row already there (a station, a rib), else an end
    placed before it, root to tip (decision 0052, rule 3; BG-216). Any other end
    inside the rows' span is a row of its own, on the section cut at or just
    outboard of it (:func:`_cut_row`). Each end that moves is reported as
    a ``clamp`` event with its distance, at most that fraction of the edge. An end
    at or beyond the first or last row stands on that row and is not reported:
    the window covers the mesh's whole span there.
    """
    e = DEFAULT_TOLERANCES.mesh_line
    kept = sorted(float(z) for z in rows)
    lo, hi = kept[0], kept[-1]
    on: dict[tuple[int, int], float] = {}
    ends = sorted((float(z), i, k) for i, band in enumerate(sub_partitions)
                  if band.z_range is not None for k, z in enumerate(band.z_range))
    for z, i, k in ends:
        if not lo < z < hi:
            on[i, k] = lo if z <= lo else hi
            continue
        reach = e * float(s_at(z))
        row = min(kept, key=lambda r: abs(r - z))
        if abs(row - z) > reach:
            own = min(_cut_row(z), hi)
            kept.append(own)
            on[i, k] = own
            continue
        on[i, k] = row
        if report and abs(row - z) > DEFAULT_TOLERANCES.coincident:
            band, change = sub_partitions[i], ("seed", "termination")[k]
            emit_event("clamp", "mesh.shell.stations",
                       f"the {change} of {band.name}'s span window at z = {z:.9g} m shares the mesh row at z = {row:.9g} m",
                       feature=band.name, event="band_window", event_z=z, row_z=row,
                       distance=abs(row - z), reach=reach)
    windows = [(on[i, 0], on[i, 1]) if band.z_range is not None else None
               for i, band in enumerate(sub_partitions)]
    return sorted(kept), windows


def _refine_stations(zs: Sequence[float], z0: float, z1: float,
                     refine: Sequence[tuple[float, float, float]]) -> tuple[float, ...]:
    out = set(zs)
    for a, b, dz in refine:
        a, b = max(float(min(a, b)), z0), min(float(max(a, b)), z1)
        if float(dz) <= 0.0:
            raise ValueError("refinement spacing dz must be positive")
        if b > a:
            count = int(np.ceil((b - a) / float(dz) - 1e-9)) + 1
            out.update(float(z) for z in np.linspace(a, b, count))
    return _unique_z(out)


def mesh_stations(geo, n_span: int | None = None, *, h: float | None = None,
                  h_over_c: float | None = None,
                  refine: Sequence[tuple[float, float, float]] = ()) -> tuple[float, ...]:
    """Span stations of the mesh.

    With ``h`` (metres) or ``h_over_c`` (a fraction of the local chord), the
    anchors are the root, the tip and the topology events (not every
    defining station, BG-069), and regular stations fill the gaps so each bay is in ``[s/2, s]``
    of the local target edge.
    With ``n_span`` and no size, the stations are that count, plus the same
    anchors. ``refine`` holds ``(z0, z1, dz)`` windows. A key crossing found
    between stations is kept, and that bay is filled again.

    Parameters
    ----------
    geo : BladeGeometry
        The blade.
    n_span : int, optional
        Station count when no size is given.
    h : float, optional
        Target edge length in metres.
    h_over_c : float, optional
        Target edge length as a fraction of the local chord.
    refine : collections.abc.Sequence of tuple of float, optional
        ``(z0, z1, dz)`` windows with a finer spacing.

    Returns
    -------
    tuple of float
        Stations in metres, root to tip.
    """
    z0, z1 = float(geo.stations[0].z), float(geo.stations[-1].z)
    if h is not None and float(h) <= 0.0:
        raise ValueError("element size h must be positive")
    if h_over_c is not None and float(h_over_c) <= 0.0:
        raise ValueError("h_over_c must be positive")
    anchors = _anchor_stations(geo, defining=False)
    if h is None and h_over_c is None:
        if n_span is None:
            raise ValueError("give n_span, h, or h_over_c")
        zs = _unique_z(list(np.linspace(z0, z1, int(n_span))) + list(anchors))
        zs = _refine_stations(zs, z0, z1, refine)
        base = [z for z in zs if z0 - 1e-9 <= z <= z1 + 1e-9]
        return _unique_z(list(base) + list(key_crossing_stations(geo, base)))
    s_at = lambda z, _h=h, _f=h_over_c: _target_edge(geo, z, _h, _f)
    return _graded_stations(geo, anchors, s_at, z0, z1, refine)


def _graded_stations(geo, anchors: Sequence[float], s_at, z0: float, z1: float,
                     refine: Sequence[tuple[float, float, float]] = (), bands: Sequence = ()) -> tuple[float, ...]:
    """Rows from the anchors: events that share a row, the ends of ``bands``' span windows, then graded fill.

    The end of a band's span window is a row before the regular rows are placed
    (decision 0052, rule 3), so the rows beside it are graded like those beside
    any other event (rule 4; BG-224).
    """
    anchors = _share_rows(_shell_events(geo), anchors, s_at)
    if bands:
        anchors = tuple(_window_rows(anchors, bands, s_at, report=False)[0])
    filled = _fill_gaps(anchors, s_at)
    filled = _refine_stations(filled, z0, z1, refine)
    crossings = _crossings_off_rows(key_crossing_stations(geo, filled), filled, s_at)
    if crossings:
        filled = _fill_gaps(tuple(filled) + tuple(crossings), s_at)
    return filled


def _crossings_off_rows(crossings: Sequence[float], rows: Sequence[float], s_at) -> tuple[float, ...]:
    """The key crossings that need a row of their own (decision 0052, rules 1 and 3).

    A crossing within ``Tolerances.mesh_line`` times the local target edge of a
    row shares that row: there the two keys are closer than ``e h``, so they
    are one mesh line (rule 1), and two events that close share one row
    (rule 3). Each one that shares is reported as a ``clamp`` event with its
    distance. A row of its own that close would be a bay of any length down to
    the bisection's resolution, and the pitch grading from it (rule 4) would
    fill the span with rows.
    """
    e = DEFAULT_TOLERANCES.mesh_line
    rows = sorted(float(r) for r in rows)
    own = []
    for z in crossings:
        z = float(z)
        reach = e * float(s_at(z))
        row = min(rows, key=lambda r: abs(r - z)) if rows else None
        if row is None or abs(row - z) > reach:
            own.append(z)
            continue
        emit_event("clamp", "mesh.shell.stations",
                   f"the key crossing at z = {z:.9g} m shares the mesh row at z = {row:.9g} m",
                   feature="key_crossing", event="key_crossing", event_z=z, row_z=row,
                   distance=abs(row - z), reach=reach)
    return tuple(own)


def _rows_with_windows(geo, h: float, bands: Sequence) -> tuple[float, ...]:
    """:func:`mesh_stations` at target edge ``h`` with the ends of ``bands``' span windows placed before the regular rows."""
    z0, z1 = float(geo.stations[0].z), float(geo.stations[-1].z)
    return _graded_stations(geo, _anchor_stations(geo, defining=False), lambda z: _target_edge(geo, z, h, None), z0, z1, (), bands)
