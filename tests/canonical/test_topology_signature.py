"""Closure checks for topology along the span (decision 0039, issue #282).

A blade's topology signature is a step function of span: the set of runs, faces and
branches its shell graph has at each station. Events are its jumps. Applying the events
from the root reproduces the signature at every station, so nothing appears or goes
without an event, and no event is reported where nothing changed.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import topology_diff, topology_events, topology_signature
from implicit_geometry_kernel.structure import LayerExtent, drop_stations


def _signature(graph):
    return frozenset(r.name for r in (*graph.runs(), *graph.faces, *graph.branches))


@pytest.fixture(scope="module")
def graphs():
    stations = [Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
                Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        web_offsets=(0.4, 1.2), pitch_axis=0.3, trailing_edge="pinch")
    return [geo.section_at(float(z)).shell_graph() for z in np.linspace(0.0, 10.0, 11)]


def test_the_blade_changes_topology(graphs):
    assert len({_signature(g) for g in graphs}) > 1


def test_events_from_the_root_rebuild_every_signature(graphs):
    current = set(_signature(graphs[0]))
    for a, b in zip(graphs, graphs[1:]):
        diff = topology_diff(a, b)
        lost = {e.name for e in diff.events if e.side == "lost"}
        gained = {e.name for e in diff.events if e.side == "gained"}
        assert lost <= current and not (gained & current)
        current = (current - lost) | gained
        assert current == set(_signature(b))


def test_no_event_where_nothing_changed(graphs):
    for a, b in zip(graphs, graphs[1:]):
        if _signature(a) == _signature(b):
            assert topology_diff(a, b).events == ()


def test_shared_runs_are_the_signature_intersection(graphs):
    for a, b in zip(graphs, graphs[1:]):
        shared = set(topology_diff(a, b).shared)
        assert shared == {r.name for r in a.runs()} & {r.name for r in b.runs()}


@pytest.fixture(scope="module")
def blade():
    stations = [Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
                Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         web_offsets=(0.4, 1.2), pitch_axis=0.3, trailing_edge="pinch")


def test_events_carry_their_span_position_and_rebuild_the_signature(blade):
    zs = np.linspace(0.0, 10.0, 11)
    events = topology_events(blade, zs, tol=1e-6)
    assert events and all(e.z is not None for e in events)
    assert [e.z for e in events] == sorted(e.z for e in events)
    current = set(topology_signature(blade.section_at(0.0).shell_graph()))
    k = 0
    for z in zs[1:]:
        while k < len(events) and events[k].z <= z:
            e = events[k]
            current = (current - {e.name}) if e.side == "lost" else (current | {e.name})
            k += 1
        assert current == set(topology_signature(blade.section_at(float(z)).shell_graph()))


def test_each_event_sits_at_the_change(blade):
    for e in topology_events(blade, np.linspace(0.0, 10.0, 11), tol=1e-6):
        before = topology_signature(blade.section_at(e.z - 2e-6).shell_graph())
        after = topology_signature(blade.section_at(e.z).shell_graph())
        if e.side == "lost":
            assert e.name in before and e.name not in after
        else:
            assert e.name not in before and e.name in after


def test_every_ply_drop_is_at_a_drop_station_with_its_key():
    """Ply drops are not topology events (decision 0039): ``drop_stations`` carries their keys."""
    cap = "spar_cap_suction_surface"
    plies = [LayerExtent(f"uc{k}", cap, (0.05 * k, 1.0 - 0.05 * k), 0.002, (0.0, 4.05 - 0.7 * k), position=k)
             for k in range(4)]
    plies.append(LayerExtent("mid", cap, (0.2, 0.8), 0.001, (2.25, 7.75), position=5))
    plies += [LayerExtent(f"shared_{h}", h, (0.0, 1.0), 0.001, (0.0, 5.55), layer="shared")
              for h in (cap, "spar_cap_pressure_surface")]
    stations = drop_stations(plies, 0.0, 10.0, keys=True)
    assert tuple(s.z for s in stations) == drop_stations(plies, 0.0, 10.0)
    stopped = {(k, s.z) for s in stations for k in s.stopped}
    started = {(k, s.z) for s in stations for k in s.started}
    assert stopped == {(p.layer, p.z_range[1]) for p in plies}
    assert started == {("mid", 2.25)}
