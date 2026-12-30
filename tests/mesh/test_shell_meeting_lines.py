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
    seam = None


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


def test_a_held_line_is_measured_in_the_edge_its_bay_is_asked_for():
    """BG-167: the edge asked for shrinks toward the tip, and a bay's elements are asked for its root row's."""
    class _Finer(_Loop):
        w = np.array([0.0, 12.0])

    def rows():
        return [_breaks((FOOT, 0.300), (HELD, 0.350)), _breaks((FOOT, 0.300), (HELD, 0.309))]

    near = rows()  # 0.108 of the station's own edge, 0.09 of the root row's
    mesher._meet_close_lines(near, [frozenset({HELD})] * 2, [_Loop(), _Finer()], [frozenset()] * 2, [0.0, 1.0], E)
    assert dict(near[1])[HELD] == 0.300
    level = rows()
    mesher._meet_close_lines(level, [frozenset({HELD})] * 2, [_Finer(), _Finer()], [frozenset()] * 2, [0.0, 1.0], E)
    assert dict(level[1])[HELD] == 0.309


def test_the_lines_of_a_shut_closure_and_the_ring_ends_stay():
    rows = [_breaks((EDGE, 0.004), (FOOT, 0.300))]
    mesher._meet_close_lines(rows, [frozenset()], [_Loop()], [frozenset()], [0.0], E)
    assert dict(rows[0])[EDGE] == 0.0  # the boundary goes to the ring start, never the other way
    rows = [_breaks((FOOT, 0.300), (EDGE, 0.305), (OTHER, 0.6))]
    mesher._meet_close_lines(rows, [frozenset()], [_Loop()], [frozenset({1})], [0.0], E)
    assert dict(rows[0])[EDGE] == 0.305  # segment 1 is the shut closure here: its lines are placed already


def test_lines_that_stand_on_one_another_meet_a_third_together():
    held = frozenset({HELD, EDGE})
    rows = [_breaks((FOOT, 0.300), (HELD, 0.9956), (EDGE, 0.9956))]  # two held lines a twentieth of an edge off the end
    mesher._meet_close_lines(rows, [held], [_Loop()], [frozenset()], [0.0], E)
    assert dict(rows[0])[HELD] == dict(rows[0])[EDGE] == 1.0
    rows = [_breaks((HELD, 0.300), (FOOT, 0.300), (OTHER, 0.305))]  # a held line on a foot stays with the foot
    mesher._meet_close_lines(rows, [frozenset({HELD})], [_Loop()], [frozenset()], [0.0], E)
    assert dict(rows[0])[HELD] == dict(rows[0])[FOOT] == 0.300


def test_a_closure_keeps_its_extent_and_is_one_strip_across_the_ring_start():
    face = ("partition_boundary", ((CLOSURE_NAME, "skin"), FOOT), 0)
    rows = [_breaks((FOOT, 0.300), (face, 0.996))]  # a closure a twenty-fifth of an edge long, real
    mesher._meet_close_lines(rows, [frozenset()], [_Loop()], [frozenset()], [0.0], E)
    assert dict(rows[0])[face] == 0.996  # decision 0030: it stands until the bond takes over

    class _Split(_Loop):
        seam = (0.5, CLOSURE_NAME)

    rows = [_breaks((EDGE, 0.006), (FOOT, 0.300), (OTHER, 0.994))]  # 0.06 edges either side of the start, 0.12 across
    mesher._meet_close_lines(rows, [frozenset()], [_Split()], [frozenset()], [0.0], E)
    assert dict(rows[0])[EDGE] == 0.006


def test_the_closures_segments_are_the_rings_first_its_last_or_both():
    assert mesher._ring_run(frozenset({0, 1, 2}), 9) == (3, 0)
    assert mesher._ring_run(frozenset({7, 8}), 9) == (0, 2)
    assert mesher._ring_run(frozenset({1, 2, 8}), 9, frozenset({0})) == (3, 1)  # segment 0 has no width
    assert mesher._ring_run(frozenset({0, 4}), 9) is None


def test_the_ring_starts_at_the_trailing_edge_vertex_through_a_web_start():
    """Where the aft web of a four-web layout starts its cap takes one side of the closure (plan row SS5)."""
    from implicit_geometry_kernel.blade.loft.parallel_cuts import shell_graph_at

    geo = _09_geo("4D-F-PA-10R")
    start = []
    for z in (0.0257, 0.0259):  # either side of the event at z = 0.02577
        graph = shell_graph_at(geo, z)
        ring = mesher.station_ring_points(graph)
        assert np.linalg.norm(ring[0, :2] - np.asarray(graph._aft_face_vertex)) < 1e-9
        start.append(ring[0, :2])
        closure = next(r for r in graph.loop if r.name == CLOSURE_NAME)
        ends = np.asarray(closure.points, float)[[0, -1], :2]
        start.append(ends)
    moved = float(np.linalg.norm(start[2] - start[0]))
    ends_moved = float(np.abs(np.linalg.norm(start[3] - start[1], axis=1)).min())
    assert moved < 1e-3 * ends_moved  # the vertex stays; both ends of the closure jump


@pytest.fixture(scope="module")
def four_webs():
    with capture_events() as record:
        mesh = shell_mesh(_09_geo("4D-F-PA-10R"), h=H)
    return mesh, list(record)


@pytest.fixture(scope="module")
def five_webs():
    with capture_events() as record:
        mesh = shell_mesh(_09_geo("5D-F-PA-10R"), h=H)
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


def test_a_strip_between_meeting_lines_ends_in_triangles_at_the_meeting(five_webs):
    """Plan row SS4c: the aft web runs into the trailing edge; the strips beside it end where they are e edges wide.

    With four webs the lines that met were a cap's end and the foot of the web it stops in, which are one line now (BG-317).
    """
    mesh, events = five_webs
    met = [e for e in events if e.kind == "clamp" and e.data.get("meeting")]
    assert met and all(e.data["distance"] <= E * H * (1 + 1e-9) for e in met)
    triangles = [i for i, (e, s, p) in enumerate(zip(mesh.elements, mesh.surface, mesh.partition))
                 if s == "skin" and len(e) == 3 and p != CLOSURE_NAME]
    assert 0 < len(triangles) <= 4 * len(met)
    assert not [p for p in check_shell_mesh(mesh) if "triangle" in p]


def test_a_triangle_where_the_closure_gives_way_is_the_closures():
    """A segment the closure covers at one station of a bay only: its triangles take that station's run."""
    a, b = [0, 1, 2], [10, 11, 12, 13]
    ua, ub = np.array([0.0, 0.5, 1.0]), np.array([0.0, 1 / 3, 2 / 3, 1.0])
    plain = list(mesher._skin_bay(a, b, [0, 2], [0, 3], ua, ub, frozenset({0})))
    owned = list(mesher._skin_bay(a, b, [0, 2], [0, 3], ua, ub, frozenset({0}), closure_end={0: 0}))
    assert [e for e, _own, _edge in plain] == [e for e, _own, _edge in owned]
    assert {own for e, own, _edge in plain if len(e) == 3} == {1}  # its edge is on the second row
    assert {own for _e, own, _edge in owned} == {0}  # the closure is at the first
    assert all(0 <= i0 < i1 <= 2 for _e, _own, (i0, i1) in owned)


def test_the_five_web_layout_passes_the_strict_check(five_webs):
    """Where a web starts beside the closure, 1.9 m from the root, the closure's triangle is the closure's."""
    assert check_shell_mesh(five_webs[0]) == []
