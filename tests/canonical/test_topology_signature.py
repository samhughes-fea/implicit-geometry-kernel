"""Closure checks for topology along the span (decision 0039, issue #282).

A blade's topology signature is a step function of span: the set of runs, faces and
branches its shell graph has at each station. Events are its jumps. Applying the events
from the root reproduces the signature at every station, so nothing appears or goes
without an event, and no event is reported where nothing changed.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import topology_diff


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
