"""Span events: where the section's topology changes along the span.

The second half of this module is the inventory of those events
(:func:`shell_events`, :func:`anchor_stations`): the authored ones (stations,
ribs, the ends of windows) and the observed ones, located by bisection on the
cut (a web's entry and exit, a cap meeting the trailing-edge closure). The
shell mesher puts a row on each, and a reader of spanwise tables samples
beside each. The first half finds one kind, the key crossing:

Stations where two skin keys swap order along the span.

A cap edge can pass a web foot between two stations (the cap narrows past a
web, or the web runs at a different chord fraction from the cap). The region
between the two keys then shrinks to nothing and grows again reversed. A
ruled strip across such a band overlaps its neighbours, so the mesh needs a
station at the crossing itself: there the region has no length, and the loft
sees one region end and another begin, which it already meshes conformingly.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np

from implicit_geometry_kernel.blade.trailing_edge import CLOSURE_NAME
from implicit_geometry_kernel.contract import InfeasibleSectionGeometry
from implicit_geometry_kernel.provenance import emit_event
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

_SIDES = ("suction", "pressure")


def _cap_fraction_map(windows) -> dict[str, float]:
    """Chord fractions of one cap window, or of a sequence of windows."""
    if isinstance(windows, dict):
        return {}
    values = np.asarray(windows, float)
    if values.size == 0:
        return {}
    pairs = values.reshape(1, -1) if values.ndim == 1 else values.reshape(values.shape[0], -1)
    if pairs.shape[1] < 2:
        return {}
    out = {}
    one = len(pairs) == 1
    for i, pair in enumerate(pairs):
        lo = "cap_lo" if one else f"cap_{i}_lo"
        hi = "cap_hi" if one else f"cap_{i}_hi"
        out[lo] = float(pair[0])
        out[hi] = float(pair[1])
    return out


def _fractions(geo, z: float, side: str) -> dict[str, float]:
    """Authored chord fractions at ``z``. Both sides share a window unless the cap law says otherwise.

    These are the span laws the section is built from. Reading them does not
    execute a section.
    """
    graph = geo.region_graph
    fracs = {
        str(name): float(value)
        for name, value in graph.evaluate_anchors(float(z))
        if name not in ("le", "te")
    }
    for web in getattr(graph, "webs", ()) or ():
        if web.active(float(z)):
            fracs.setdefault(web.name or f"web_{web.index}", float(web.at(float(z))))
    positions = getattr(geo, "_web_positions_fn", None)
    if positions is not None:
        raw = np.atleast_1d(np.asarray(positions(float(z)), float)).ravel()
        for i, frac in enumerate(raw):
            fracs[f"web_{i}"] = float(frac)
    caps = getattr(geo, "_cap_windows_fn", None)
    if caps is None:
        return fracs
    windows = caps(float(z))
    if isinstance(windows, dict):
        windows = windows.get(side)
    if windows is None:
        return fracs
    for name in [key for key in fracs if str(key).startswith("cap_")]:
        del fracs[name]
    fracs.update(_cap_fraction_map(windows))
    return fracs


def _side_fracs_at(geo, z: float) -> dict[str, dict[str, float]] | None:
    return {side: _fractions(geo, float(z), side) for side in _SIDES}


def _swapped_pairs(a: dict[str, dict[str, float]], b: dict[str, dict[str, float]]
                   ) -> list[tuple[str, str, str]]:
    """``(side, key_1, key_2)`` for every key pair whose order differs between ``a`` and ``b``."""
    out = []
    for side in _SIDES:
        fa, fb = a.get(side, {}), b.get(side, {})
        names = sorted(n for n in fa if n in fb)
        for i, n1 in enumerate(names):
            for n2 in names[i + 1:]:
                if (fa[n1] - fa[n2]) * (fb[n1] - fb[n2]) < 0.0:
                    out.append((side, n1, n2))
    return out


def _crossing_z(geo, side: str, n1: str, n2: str, z0: float, z1: float, d0: float,
                tol: float) -> tuple[float, float] | None:
    """Bisect for the ``z`` where keys ``n1`` and ``n2`` meet on ``side``."""
    lo, hi, d_lo = float(z0), float(z1), float(d0)
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        fr = _side_fracs_at(geo, mid)
        if fr is None or n1 not in fr.get(side, {}) or n2 not in fr.get(side, {}):
            return None
        d = fr[side][n1] - fr[side][n2]
        if d == 0.0:
            return mid, mid
        if (d < 0.0) == (d_lo < 0.0):
            lo, d_lo = mid, d
        else:
            hi = mid
    return lo, hi


def _key_crossings(geo, zs: Sequence[float], *, rel_tol: float):
    """Detect swaps and retain the pair of keys, side and root bracket."""
    zs = sorted(float(z) for z in zs)
    if len(zs) < 2:
        return ()
    tol = float(rel_tol) * max(abs(zs[-1] - zs[0]), 1.0)
    fracs = [_side_fracs_at(geo, z) for z in zs]
    found = []
    for (za, fa), (zb, fb) in zip(zip(zs, fracs), zip(zs[1:], fracs[1:])):
        if fa is None or fb is None:
            continue
        for side, n1, n2 in _swapped_pairs(fa, fb):
            bracket = _crossing_z(geo, side, n1, n2, za, zb, fa[side][n1] - fa[side][n2], tol)
            if bracket is not None:
                z = sum(bracket) / 2
                if za < z < zb:
                    found.append((round(z, 12), side, n1, n2, bracket))
    return tuple(sorted(found))


def key_crossing_stations(geo, zs: Sequence[float], *, rel_tol: float = 1e-9) -> tuple[float, ...]:
    """Spans between consecutive ``zs`` where two skin keys swap order, to ``rel_tol`` of the span.

    Every swap found between two stations adds one station; a band holding
    several swaps is bisected for each pair. The result is sorted and does not
    repeat the input stations.
    """
    found_z = tuple(sorted({event[0] for event in _key_crossings(geo, zs, rel_tol=rel_tol)}))
    previous = tuple(getattr(geo, "_mesh_crossings", ()) or ())
    geo._mesh_crossings = tuple(sorted(set(previous) | set(found_z)))
    return found_z


__all__ = ["key_crossing_stations", "span_law_knots"]


Z_TOL = DEFAULT_TOLERANCES.coincident
"""Two span positions in metres are the same row."""
_EVENT_TOL = DEFAULT_TOLERANCES.solve * 0.1
"""Width of an event's bisection bracket, as a fraction of the span searched."""


@dataclass(frozen=True)
class ShellEvent:
    """A span constraint with feature identity and, when sampled, its bracket."""

    z: float
    kind: str
    feature: str
    change: str = ""
    side: str = ""
    bracket: tuple[float, float] | None = None


def unique_z(zs: Iterable[float], *, abs_tol: float = DEFAULT_TOLERANCES.coincident) -> tuple[float, ...]:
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


def span_law_knots(geo, extra=()) -> tuple[float, ...]:
    """The span positions, in metres, where the blade's authored laws have a knot.

    The defining stations, the ends of each web and anchor, the ``z`` of every
    tabulated span law (chord, pitch, twist, offsets, wall gauges, web and cap
    positions, trailing-edge depth) and ``extra``, within the blade's span. A law
    bends only at its knots, so a partition that is born and dies between two
    knots does so on a smooth stretch; one that a kink makes is alive at the
    kink's knot (BG-137). A law given as a callable has no knots to give.
    """
    root, tip = float(geo.stations[0].z), float(geo.stations[-1].z)
    graph = geo.region_graph
    members = (*graph.webs, *getattr(graph, "anchors", ()))
    knots = {float(s.z) for s in geo.stations}
    knots.update(float(z) for z in extra)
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
    return unique_z(z for z in knots if root <= z <= tip)


def _event_probes(geo, extra=()) -> tuple[float, ...]:
    """Probe the section geometry at authored knots and within each interval."""
    probe_knots = span_law_knots(geo, extra)
    # A bounded stencil can only bracket changes separated by a probe.
    return unique_z(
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


def web_events(geo) -> tuple[ShellEvent, ...]:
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


def closure_events(geo, events) -> tuple[ShellEvent, ...]:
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


def shell_events(geo) -> tuple[ShellEvent, ...]:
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
    found = web_events(geo)
    events.extend(found)
    events.extend(closure_events(geo, unique_z(event.z for event in found)))
    return tuple(sorted((event for event in events if root - Z_TOL <= event.z <= tip + Z_TOL),
                        key=lambda event: (event.z, event.kind, event.feature, event.side, event.change)))


def crossing_events(geo, zs) -> tuple[ShellEvent, ...]:
    """Keep the identities and sides of keys that exchange order."""
    return tuple(ShellEvent(z, "key_crossing", f"{a}|{b}", "swap", side, bracket)
                 for z, side, a, b, bracket in _key_crossings(geo, zs, rel_tol=Z_TOL))


def anchor_stations(geo, *, defining: bool = True) -> tuple[float, ...]:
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
    zs.extend(event.z for event in shell_events(geo))
    found = unique_z(z for z in zs if z0 - 1e-9 <= z <= z1 + 1e-9)
    crossings = crossing_events(geo, found)
    geo.__dict__[key + "_crossings"] = crossings
    found = unique_z((*found, *(event.z for event in crossings)))
    geo.__dict__[key] = found
    return found
