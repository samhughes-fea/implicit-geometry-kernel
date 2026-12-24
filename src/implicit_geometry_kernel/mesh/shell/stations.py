"""Span stations of the shell mesh: target edge length, anchor and drop stations, grading.

Part of :mod:`implicit_geometry_kernel.mesh.shell.shell_mesh`, split out of it in 0.9.4.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np

from implicit_geometry_kernel.blade.trailing_edge import CLOSURE_NAME
from implicit_geometry_kernel.blade.topology.crossings import _key_crossings, key_crossing_stations
from implicit_geometry_kernel.contract import InfeasibleSectionGeometry
from implicit_geometry_kernel.provenance import emit_event
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES


_Z_TOL = DEFAULT_TOLERANCES.coincident
"""Two span positions in metres are the same row."""
_EVENT_TOL = DEFAULT_TOLERANCES.solve * 0.1
"""Width of an event's bisection bracket, as a fraction of the span searched."""

TIP_H_OVER_C = 0.05
"""Default shell edge as a fraction of the local chord. ``h`` or ``n_span`` leaves it off."""


@dataclass(frozen=True)
class ShellEvent:
    """A span constraint with feature identity and, when sampled, its bracket."""

    z: float
    kind: str
    feature: str
    change: str = ""
    side: str = ""
    bracket: tuple[float, float] | None = None


def _unique_z(zs: Iterable[float], *, abs_tol: float = DEFAULT_TOLERANCES.coincident) -> tuple[float, ...]:
    """Sorted stations merged when closer than ``abs_tol`` (metres).

    Only numerically coincident cuts share a row. Distinct geometry events
    may delimit a short live interval.
    """
    ordered = sorted(float(z) for z in zs)
    if not ordered:
        return ()
    out = [ordered[0]]
    for z in ordered[1:]:
        if abs(z - out[-1]) > abs_tol:
            out.append(z)
    return tuple(out)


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


def _fill_gaps(stations: Sequence[float], s_at) -> tuple[float, ...]:
    """Fit regular stations into the gaps. ``s_at(z)`` is the local target edge.

    A gap beside a bay shorter than half the target edge (an event close to
    another row) is filled with rows whose pitch grows from that bay's
    (:func:`_graded_rows`); every other gap with equal bays.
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
    return _unique_z(out)


def _event_probes(geo, extra=()) -> tuple[float, ...]:
    """Probe the section geometry at authored knots and within each interval."""
    root, tip = float(geo.stations[0].z), float(geo.stations[-1].z)
    graph = geo.region_graph
    members = (*graph.webs, *getattr(graph, "anchors", ()))
    knots = {float(s.z) for s in geo.stations}
    knots.update(extra)
    knots.update(z for member in members for z in (member.z0, member.z1) if z is not None)
    laws = [getattr(member, "frac", None) for member in members]
    laws.extend(getattr(geo, name, None) for name in (
        "_chord", "_pitch", "_twist", "_offset", "_skin", "_cap", "_web",
        "_web_positions_fn", "_web_x_from_pitch_fn", "_web_tilt_fn",
        "_cap_windows_fn", "_cap_x_from_pitch_fn", "trailing_edge_depth",
    ))
    for law in laws:
        if isinstance(law, (tuple, list)) and len(law) == 2 and np.ndim(law[0]) == 1:
            knots.update(law[0])
        for table in (law, *getattr(law, "span_laws", ())):
            knots.update(np.atleast_1d(getattr(table, "z", ())))
    probe_knots = _unique_z(z for z in knots if root <= z <= tip)
    # A bounded stencil can only bracket changes separated by a probe.
    return _unique_z(
        [float(z) for a, b in zip(probe_knots, probe_knots[1:]) for z in np.linspace(a, b, 5)[:-1]]
        + [probe_knots[-1]]
    )


def _event_cut(geo, z):
    """An exact cut, with no substitution across a possible topology event."""
    try:
        return geo.section_at(z)
    except InfeasibleSectionGeometry:
        return None


def _bracket_change(a, b, left, state_at, tol, feature):
    """Narrow a bracket while both observed states remain verifiable."""
    while b - a > tol:
        mid = (a + b) / 2
        state = state_at(mid)
        if state is None:
            emit_event("fallback", "mesh.shell.stations", "unresolved topology event bracket",
                       feature=feature, lower=a, upper=b)
            return None
        if state == left:
            a = mid
        else:
            b = mid
    return a, b


def _web_events(geo) -> tuple[ShellEvent, ...]:
    """Locate geometric web entries and exits between the blade's defining cuts.

    A web can miss both end sections and still occupy several bays around
    maximum chord. Bracket each change independently. On exit use the
    outboard cut and retain the last verified live cut for the end projection.
    """
    webs = tuple(geo.region_graph.webs)
    if not webs:
        return ()
    cached = geo.__dict__.get("_mesh_web_events")
    if cached is not None:
        return cached
    root, tip = float(geo.stations[0].z), float(geo.stations[-1].z)
    tol = _EVENT_TOL * max(tip - root, 1.0)

    def dropped(z):
        cut = _event_cut(geo, z)
        return None if cut is None else set(getattr(cut, "dropped_web_indices", ()))

    probes = _event_probes(geo)
    states = [dropped(z) for z in probes]
    found = []
    for a, b, left, right in zip(probes, probes[1:], states, states[1:]):
        if left is None or right is None:
            continue
        for web in webs:
            i = int(web.index)
            if i not in left ^ right:
                continue
            # The outside-span state changes at an authored end. Its exact
            # row is already an anchor. Search for further geometric events
            # inside the authored live window.
            if (web.z0 is not None and a < web.z0) or (web.z1 is not None and b > web.z1):
                continue
            entering = i in left

            def is_dropped(z, index=i):
                state = dropped(z)
                return None if state is None else index in state

            bracket = _bracket_change(a, b, entering, is_dropped, tol, f"web {i}")
            if bracket is None:
                continue
            lo, hi = bracket
            found.append(ShellEvent(hi, "web_intersection", f"shear_web_{i}",
                                    "seed" if entering else "termination", bracket=(lo, hi)))
    result = tuple(found)
    geo.__dict__["_mesh_web_events"] = result
    return result


def _drop_stations(geo) -> tuple[float, ...]:
    """Span rows at the geometric entries and exits of the webs."""
    return _unique_z(event.z for event in _web_events(geo))


def _closure_contact_events(samples, graph_at) -> tuple[ShellEvent, ...]:
    """Bracket the exposure of a skin strip between a cap and a finite closure."""
    if not any(graph is not None and graph._aft_face_clipped for _, graph in samples):
        return ()

    def contact(graph, side):
        loop = graph.loop
        if (len(loop) > 1 and graph._aft_face_vertex is not None and loop[0].name == CLOSURE_NAME):
            return loop[side].kind == "cap"
        return None

    tol = _EVENT_TOL * max(samples[-1][0] - samples[0][0], 1.0)
    found = []
    for (a, ga), (b, gb) in zip(samples, samples[1:]):
        if ga is None or gb is None:
            continue
        webs = {w.name for w in ga.webs}
        if webs != {w.name for w in gb.webs}:
            continue
        for side, label in ((1, "suction"), (-1, "pressure")):
            left, right = contact(ga, side), contact(gb, side)
            if left is None or right is None or left == right:
                continue

            def contact_at(z, side=side, webs=webs):
                graph = graph_at(z)
                if graph is None or {w.name for w in graph.webs} != webs:
                    return None
                return contact(graph, side)

            bracket = _bracket_change(a, b, left, contact_at, tol, f"{label} cap/closure")
            if bracket is not None:
                lo, hi = bracket
                # On the contact side, the web/cap and the closure share a node.
                found.append(ShellEvent(lo if left else hi, "cap_closure_contact", CLOSURE_NAME,
                                        "separation" if left else "contact", label, bracket))
    return tuple(found)


def _closure_events(geo, events) -> tuple[ShellEvent, ...]:
    """Find cap/closure contacts before regular meshing rows are chosen."""
    cached = geo.__dict__.get("_mesh_closure_contacts")
    if cached is not None:
        return cached
    if getattr(geo, "trailing_edge", None) == "pinch":
        return ()

    def graph_at(z):
        cut = _event_cut(geo, z)
        return None if cut is None else cut.shell_graph(include_solids=False)

    samples = [(z, graph_at(z)) for z in _event_probes(geo, events)]
    result = _closure_contact_events(samples, graph_at)
    geo.__dict__["_mesh_closure_contacts"] = result
    return result


def _closure_contacts(geo, events) -> tuple[float, ...]:
    """Span rows at contact on either side of the finite closure."""
    return _unique_z(event.z for event in _closure_events(geo, events))


def _band_events(sub_partitions) -> tuple[ShellEvent, ...]:
    """Property boundaries with their owning bands when they specify a span window."""
    return tuple(ShellEvent(float(z), "band_window", band.name, change)
                 for band in sub_partitions if band.z_range is not None
                 for z, change in zip(band.z_range, ("seed", "termination")))


def _shell_events(geo) -> tuple[ShellEvent, ...]:
    """Inventory of authored and observed shell constraints used to place rows."""
    root, tip = float(geo.stations[0].z), float(geo.stations[-1].z)
    events = [
        ShellEvent(root, "blade_boundary", "root"),
        ShellEvent(tip, "blade_boundary", "tip"),
        ShellEvent(float(geo.tip_closure_z), "transverse", "tip_closure"),
        *(ShellEvent(float(member.z), "transverse", member.name) for member in geo.transverse),
    ]

    def add_window(window, kind, name, side="", *, interior=False):
        for z, change in zip(window, ("seed", "termination")):
            if z is not None and (not interior or root < z < tip):
                events.append(ShellEvent(float(z), kind, name, change, side))

    for web in geo.region_graph.webs:
        add_window((web.z0, web.z1), "web_window", f"shear_web_{web.index}", interior=True)
    for anchor in geo.region_graph.anchors:
        add_window((anchor.z0, anchor.z1), "anchor_window", anchor.name, interior=True)
    for member in geo.stringers:
        if member.extent is not None:
            add_window(member.extent, "stringer_window", member.name, member.side)
    for drop in geo.ply_drops:
        add_window((drop.z0, drop.z1), "ply_drop_window", drop.name)
    known = {round(event.z, 9) for event in events}
    events.extend(ShellEvent(float(z), "forced_station", "geometry")
                  for z in geo.forced_stations() if round(float(z), 9) not in known)
    web_events = _web_events(geo)
    events.extend(web_events)
    events.extend(_closure_events(geo, _unique_z(event.z for event in web_events)))
    return tuple(sorted((event for event in events if root - _Z_TOL <= event.z <= tip + _Z_TOL),
                        key=lambda event: (event.z, event.kind, event.feature, event.side, event.change)))


def _crossing_events(geo, zs) -> tuple[ShellEvent, ...]:
    """Keep the identities and sides of keys that exchange order."""
    return tuple(ShellEvent(z, "key_crossing", f"{a}|{b}", "swap", side, bracket)
                 for z, side, a, b, bracket in _key_crossings(geo, zs, rel_tol=_Z_TOL))


OBSERVED_EVENTS = ("web_intersection", "cap_closure_contact")
"""Event kinds located by bisection on the geometry that may share a row. Every other
kind is a row exactly: an authored ``z`` (a station, a rib, the end of a window), or a
key crossing, whose two lines must meet on a row until lines closer than ``e h`` are
one line (decision 0052, rule 1)."""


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

def _anchor_stations(geo, *, defining: bool = True) -> tuple[float, ...]:
    """Spanwise stations the section sample (``defining=True``) or the mesh must contain.

    The root, the tip, the birth and death of each web (including a web that
    leaves the section with no authored end), every rib and other transverse
    member, the ends of stringers and ply drops, and a key crossing. With
    ``defining`` (the section sample) every defining station is added too.
    The mesh anchors only these topology events (``defining=False``): a
    defining station where nothing starts or stops is a sample of a smooth
    loft, and the span sagitta check (R9.15) adds a mesh station wherever the
    loft bows between two mesh stations (BG-069).
    """
    key = "_mesh_anchor_z" if defining else "_mesh_event_z"
    cached = geo.__dict__.get(key)
    if cached is not None:
        return cached
    z0, z1 = float(geo.stations[0].z), float(geo.stations[-1].z)
    zs = [float(station.z) for station in geo.stations] if defining else []
    zs.extend(event.z for event in _shell_events(geo))
    found = _unique_z(z for z in zs if z0 - 1e-9 <= z <= z1 + 1e-9)
    crossings = _crossing_events(geo, found)
    geo.__dict__[key + "_crossings"] = crossings
    found = _unique_z((*found, *(event.z for event in crossings)))
    geo.__dict__[key] = found
    return found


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
    anchors = _share_rows(_shell_events(geo), anchors, s_at)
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


