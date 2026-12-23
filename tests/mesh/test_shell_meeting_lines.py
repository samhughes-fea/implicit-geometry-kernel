"""Lines that come close along part of the span meet there (decision 0052 rule 1, plan rows SS4b and SS4c)."""
from __future__ import annotations

from importlib import import_module

import numpy as np
import pytest

from implicit_geometry_kernel.blade.trailing_edge import CLOSURE_NAME
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell import check_shell_mesh
from implicit_geometry_kernel.provenance import capture_events
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES
from tests.test_shell_topology import _09_geo

mesher = import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")
H = 0.12
E = DEFAULT_TOLERANCES.mesh_line
FOOT = ("junction", "shear_web_0", 1)
EDGE = ("partition_boundary", (("skin", "cap"), FOOT), 0)
OTHER = ("junction", "shear_web_1", 1)
HELD = ("junction", "shear_web_2", 1)


class _Loop:
    """A ring of ten local edges with a uniform edge measure."""

    length = 1.2
    u = np.array([0.0, 1.0])
    w = np.array([0.0, 10.0])


def _breaks(*lines):
    return [(("end", 0), 0.0), *lines, (("end", 1), 1.0)]


def test_a_boundary_within_e_edges_of_a_foot_meets_it_at_that_station_only():
    rows = [_breaks((FOOT, 0.300), (EDGE, 0.350)),   # half an edge apart: both stay
            _breaks((FOOT, 0.300), (EDGE, 0.305))]   # a twentieth of an edge: they meet
    with capture_events() as record:
        mesher._meet_close_lines(rows, [frozenset()] * 2, [_Loop()] * 2, [frozenset()] * 2, [0.0, 1.0], E)
    assert dict(rows[0])[EDGE] == 0.350
    assert dict(rows[1])[EDGE] == dict(rows[1])[FOOT] == 0.300
    event, = [e for e in record if e.kind == "clamp"]
    assert event.data["line"] == repr(EDGE) and event.data["onto"] == repr(FOOT)
    assert event.data["stations"] == 1 and event.data["distance"] == pytest.approx(0.005 * 1.2)


def test_two_web_feet_never_meet_and_a_held_line_gives_way_first():
    rows = [_breaks((FOOT, 0.300), (OTHER, 0.305), (HELD, 0.309))]
    mesher._meet_close_lines(rows, [frozenset({HELD})], [_Loop()], [frozenset()], [0.0], E)
    at = dict(rows[0])
    assert (at[FOOT], at[OTHER]) == (0.300, 0.305)  # the feet of two webs keep their places
    assert at[HELD] == 0.305  # the line of an absent web marks nothing there


def test_the_lines_of_a_shut_closure_and_the_ring_ends_stay():
    rows = [_breaks((EDGE, 0.004), (FOOT, 0.300))]
    mesher._meet_close_lines(rows, [frozenset()], [_Loop()], [frozenset()], [0.0], E)
    assert dict(rows[0])[EDGE] == 0.0  # the boundary goes to the ring start, never the other way
    rows = [_breaks((FOOT, 0.300), (EDGE, 0.305), (OTHER, 0.6))]
    mesher._meet_close_lines(rows, [frozenset()], [_Loop()], [frozenset({1})], [0.0], E)
    assert dict(rows[0])[EDGE] == 0.305  # segment 1 is the shut closure here: its lines are placed already


@pytest.fixture(scope="module")
def four_webs():
    with capture_events() as record:
        mesh = shell_mesh(_09_geo("4D-F-PA-10R"), h=H)
    return mesh, list(record)


def test_a_closure_that_reaches_further_at_the_root_builds(four_webs):
    """Plan row SS4b: the closure covers one web more at the root than from the next row on."""
    mesh, _ = four_webs
    by_bay: dict = {}
    for name, bay in zip(mesh.partition, mesh.bay):
        if name == CLOSURE_NAME:
            by_bay[int(bay)] = by_bay.get(int(bay), 0) + 1
    assert by_bay and min(by_bay) == 0
    # The 26 mm first bay still holds one inverted quad (rule 4, plan row SS5); nothing else is reported.
    assert [p for p in check_shell_mesh(mesh) if "Jacobian" not in p] == []


def test_a_strip_between_meeting_lines_ends_in_triangles_at_the_meeting(four_webs):
    """Plan row SS4c: the aft web runs into the trailing edge; the strips beside it end where they are e edges wide."""
    mesh, events = four_webs
    met = [e for e in events if e.kind == "clamp" and e.data.get("meeting")]
    assert met and all(e.data["distance"] <= E * H * (1 + 1e-9) for e in met)
    triangles = [i for i, (e, s, p) in enumerate(zip(mesh.elements, mesh.surface, mesh.partition))
                 if s == "skin" and len(e) == 3 and p != CLOSURE_NAME]
    assert 0 < len(triangles) <= 4 * len(met)
    assert not [p for p in check_shell_mesh(mesh) if "triangle" in p]
