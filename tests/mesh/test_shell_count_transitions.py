"""Column counts follow the width, in quads (decision 0052 rule 2, plan row SS4)."""
from __future__ import annotations

from importlib import import_module
from types import SimpleNamespace

import numpy as np
import pytest

from implicit_geometry_kernel.blade import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.loft.parallel_cuts import shell_graph_at
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell import check_shell_mesh

mesher = import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")
H = 0.1


def test_counts_keep_one_parity_and_never_fall_below_the_need():
    need = [7, 7, 6, 6, 5, 4, 4, 3, 2, 2, 1, 1]
    counts = mesher._follow_width(need)
    assert all(n >= m for n, m in zip(counts, need))
    assert {n % 2 for n in counts} == {1}  # the narrowest station needs one column
    assert all(n - m <= 1 for n, m in zip(counts, need))
    assert counts[-2:] == [1, 1]


def test_a_short_dip_in_the_count_is_filled():
    assert mesher._follow_width([5, 5, 3, 3, 5, 5, 3, 3, 3, 5]) == [5, 5, 5, 5, 5, 5, 3, 3, 3, 5]


def test_a_width_that_wavers_about_a_whole_number_of_edges_keeps_one_count():
    # widths of 4.9 to 5.1 edges: the need steps from 5 to 6, and 6 serves every station
    need, most = [5] * 6 + [6] * 6, [6] * 12
    assert mesher._follow_width(need, most) == [6] * 12
    # without the slack the narrowest station's parity made it a change of two
    assert mesher._follow_width(need) == [5] * 6 + [7] * 6
    # a real change of width is still followed, in the parity with fewer changes
    assert mesher._follow_width([7, 7, 7, 5, 4, 3, 3], [8, 8, 8, 6, 5, 4, 4]) == [7, 7, 7, 5, 5, 3, 3]


def test_a_count_the_parity_would_lift_past_the_slack_drops_by_one_where_the_width_allows():
    # 5.03 edges wide at the first station, under 5 after: the parity of the rest of the span is odd
    need = most = [6, 5, 5, 5, 3, 3, 1, 1]
    assert mesher._follow_width(need, most) == [7, 5, 5, 5, 3, 3, 1, 1]
    assert mesher._follow_width(need, most, least=[5, 5, 5, 5, 3, 3, 1, 1]) == [5, 5, 5, 5, 3, 3, 1, 1]
    # a width that needs the count keeps it
    assert mesher._follow_width(need, most, least=need) == [7, 5, 5, 5, 3, 3, 1, 1]


def test_a_narrow_strip_is_not_given_a_second_column_to_spare_a_change():
    need, most = [1, 1, 1, 2, 2], [1, 1, 1, 3, 3]
    assert mesher._follow_width(need, most) == [1, 1, 1, 3, 3]


def test_a_twisted_blade_of_one_section_has_one_count_along_the_span():
    """The ring is the same at every station, so no count changes (it did under the bare parity rule)."""
    foil = Airfoil.naca4("0030")
    stations = [Station(0.0, 1.0, foil, pitch_axis=0.3, twist=30.0), Station(1.0, 1.0, foil, pitch_axis=0.3, twist=0.0)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.003, pitch_axis=0.3, spar_cap_thickness=0.003,
                        shear_web_thickness=0.003, web_positions=(0.18, 0.48), trailing_edge="pinch")
    mesh = shell_mesh(geo, h=H)
    assert "transition" not in set(mesh.node_origin)
    eps = mesher.EPS_OVER_C * 1.0
    ring = {}
    for element, surface in zip(mesh.elements, mesh.surface):
        if surface == "skin":
            for a, b in zip(element, element[1:] + element[:1]):
                if abs(mesh.nodes[a][2] - mesh.nodes[b][2]) < 1e-12:
                    ring[(min(a, b), max(a, b))] = float(mesh.nodes[a][2])
    # every chord along a row is within the chordal tolerance of the section (R9.28)
    for z in sorted(set(ring.values()))[::5]:
        curve = mesher.ring_curve(mesher.station_ring_points(shell_graph_at(geo, z)))
        dense = curve.at_fraction(np.linspace(0.0, 1.0, 4001))
        for (a, b), za in ring.items():
            if za == z:
                mid = 0.5 * (np.asarray(mesh.nodes[a])[:2] + np.asarray(mesh.nodes[b])[:2])
                assert np.linalg.norm(dense - mid, axis=1).min() <= 1.02 * eps


def test_a_bay_changes_by_no_more_than_twice_its_smaller_count():
    counts = mesher._follow_width([9, 1, 1, 1])
    assert counts[0] - counts[1] <= 2 * counts[1]


def test_the_pattern_stands_where_the_rows_spacings_part():
    # five edges, the first three short: the narrow row's first edge faces them
    wide = [0.0, 0.1, 0.2, 0.3, 0.65, 1.0]
    narrow = [0.0, 0.3, 0.65, 1.0]
    assert mesher._transition_edges(wide, narrow) == {0}
    # and the last three: its last edge does
    wide = [0.0, 0.35, 0.7, 0.8, 0.9, 1.0]
    narrow = [0.0, 0.35, 0.7, 1.0]
    assert mesher._transition_edges(wide, narrow) == {2}


def test_a_transition_is_four_quads_on_two_inside_nodes():
    made = []

    def between(w, n0, n1, f):
        made.append((w, n0, n1, f))
        return 100 + len(made)

    quads = list(mesher._quad_transition([0, 1, 2, 3], [10, 11], [0, 1 / 3, 2 / 3, 1], [0, 1], between, False))
    assert [q for q, _on_wide, _e in quads] == [(0, 1, 101, 10), (1, 2, 102, 101), (2, 3, 11, 102), (101, 102, 11, 10)]
    assert [on_wide for _q, on_wide, _e in quads] == [True, True, True, False]
    assert made == [(1, 10, 11, pytest.approx(1 / 3)), (2, 10, 11, pytest.approx(2 / 3))]
    # every edge inside the patch is shared by two quads, every boundary edge used once
    uses: dict = {}
    for q, _on_wide, _e in quads:
        for a, b in zip(q, q[1:] + q[:1]):
            uses[frozenset((a, b))] = uses.get(frozenset((a, b)), 0) + 1
    boundary = {frozenset(p) for p in ((0, 1), (1, 2), (2, 3), (3, 11), (11, 10), (10, 0))}
    assert all(n == (1 if e in boundary else 2) for e, n in uses.items()) and boundary <= set(uses)


def test_held_lines_stand_clear_of_the_lines_that_are_there():
    u = np.linspace(0.0, 1.0, 101)
    loop = SimpleNamespace(u=u, w=20.0 * u, length=1.0)  # twenty edges round the ring
    live_a, held_1, held_2, live_b, met = ("a",), ("h", 1), ("h", 2), ("b",), ("m",)
    breaks = [[(("ring_start",), 0.0), (live_a, 0.2), (held_1, 0.2005), (held_2, 0.201), (live_b, 0.5),
               (met, 0.5), (("end", 1), 1.0)]]
    mesher._space_held_lines(breaks, [frozenset({held_1, held_2, met})], [loop], [frozenset()], [0.0])
    at = dict(breaks[0])
    gaps = 20.0 * np.diff([at[live_a], at[held_1], at[held_2], at[live_b]])
    assert np.all(gaps >= mesher._HELD_CLEAR - 1e-12)
    assert at[live_a] == 0.2 and at[live_b] == 0.5  # lines that are there do not move
    assert at[met] == 0.5  # a held line on another stays on it


def test_a_held_line_leaves_the_place_its_member_ended_at_gradually():
    """BG-167: cleared of its neighbour at once, a web's old foot took the columns of a 20 mm bay sideways by half an edge."""
    u = np.linspace(0.0, 1.0, 101)
    loop = SimpleNamespace(u=u, w=20.0 * u, length=2.0)
    z = [0.0, 0.02, 0.12, 0.42]
    there, foot = ("a",), ("foot",)
    breaks = [[(("ring_start",), 0.0), (there, 0.2), (foot, 0.201), (("end", 1), 1.0)] for _ in z]
    mesher._space_held_lines(breaks, [frozenset()] + [frozenset({foot})] * 3, [loop] * 4, [frozenset()] * 4, z)
    moved = np.array([dict(b)[foot] - 0.201 for b in breaks]) * loop.length
    assert moved[0] == 0.0
    assert np.all(np.diff(moved) <= mesher.LEAN * np.diff(z) + 1e-12)
    assert moved[1] == pytest.approx(mesher.LEAN * 0.02)
    assert dict(breaks[3])[foot] == pytest.approx(0.2 + mesher._HELD_CLEAR / 20.0)


def test_the_strip_across_the_ring_start_is_as_wide_as_the_lines_that_are_left():
    """BG-169: a line beside the ring start met it, and the next one, three edges away, was taken there with it."""
    u = np.linspace(0.0, 1.0, 101)
    loop = SimpleNamespace(u=u, w=20.0 * u, length=2.0, seam=0)
    near, far, last = ("near",), ("far",), ("last",)
    breaks = [[(("end", 0), 0.0), (near, 0.001), (far, 0.15), (last, 0.999), (("end", 1), 1.0)]]
    mesher._meet_close_lines(breaks, [frozenset({near, far, last})], [loop], [frozenset()], [0.0], 0.1)
    at = dict(breaks[0])
    assert at[near] == 0.0 and at[last] == 1.0
    assert at[far] == 0.15


@pytest.fixture(scope="module")
def tapered():
    foil = Airfoil.naca4("2421")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(6.0, 0.35, foil, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.3)
    return geo, shell_mesh(geo, h=H)


def test_a_tapering_blade_loses_columns_toward_the_tip_in_quads(tapered):
    _geo, mesh = tapered
    assert check_shell_mesh(mesh) == []
    nodes = np.asarray(mesh.nodes, float)
    zs = [round(float(z), 9) for z in mesh.stations]
    ring: dict = {z: set() for z in zs}
    for e, s, part in zip(mesh.elements, mesh.surface, mesh.partition):
        if s == "skin":
            assert len(e) == 4 or part == "trailing_edge_closure"
            for k in e:
                if mesh.node_origin[k] == "station":
                    ring[round(float(nodes[k][2]), 9)].add(k)
    counts = [len(ring[z]) for z in zs]
    assert counts[-1] < counts[0]  # fewer columns where the chord is a third
    assert {(a - b) % 2 for a, b in zip(counts, counts[1:])} == {0}  # every change is by two
    sheet = [i for i, s in enumerate(mesh.surface) if s in ("skin", "web") and len(mesh.elements[i]) == 4]
    table = mesh.element_quality
    assert float(table["scaled_jacobian"][sheet].min()) >= 0.3
    # no edge shorter than a tenth of the edge the sizing rule asked for there (decision 0052)
    corners = nodes[np.array([mesh.elements[i] for i in sheet])]
    shortest = np.linalg.norm(corners - np.roll(corners, -1, axis=1), axis=2).min(axis=1)
    assert float((shortest / np.minimum(H, table["target_edge"][sheet])).min()) >= 0.1


def test_inside_nodes_are_on_the_section_at_their_own_span_position(tapered):
    geo, mesh = tapered
    nodes = np.asarray(mesh.nodes, float)
    inside = [k for k, origin in enumerate(mesh.node_origin) if origin == "transition"]
    assert inside
    stations = {round(float(z), 9) for z in mesh.stations}
    on_skin = {k for e, s in zip(mesh.elements, mesh.surface) if s == "skin" for k in e}
    checked = 0
    for k in inside[:40]:
        z = float(nodes[k][2])
        assert round(z, 9) not in stations
        graph = shell_graph_at(geo, z)
        if k in on_skin:
            line = mesher.station_ring_points(graph)
            line = np.vstack([line, line[:1]])
        else:
            web = next(e for e, s in zip(mesh.elements, mesh.surface) if s == "web" and k in e)
            name = mesh.name[mesh.elements.index(web)]
            line = np.asarray(next(r for r in graph.webs if r.name == name).points, float)
        _t, distance = mesher._closest_t(line[:, :2], nodes[k][:2])
        assert distance < 1e-12  # R9.29: the closest point of the member's own section there
        checked += 1
    assert checked


def test_a_strip_that_narrows_to_a_sliver_changes_count_a_row_earlier():
    """BG-167: a pattern's inside edges are a third of its narrow edge, so not on a row under three merge distances."""
    change = mesher._change_before_sliver
    assert change([1, 1, 3, 1, 1], [0.97, 1.00, 1.26, 0.19, 0.14]) == [1, 1, 1, 1, 1]
    assert change([3, 3, 3, 1], [1.52, 1.52, 1.19, 0.28]) == [3, 3, 1, 1]
    # A row too wide for one column keeps its three, and a narrow row with room for the pattern keeps it.
    assert change([3, 3, 1], [1.60, 1.52, 0.28]) == [3, 3, 1]
    assert change([3, 3, 1], [1.60, 1.19, 0.90]) == [3, 3, 1]
    # A row between five columns and one is left: five to one is no pattern.
    assert change([5, 3, 1], [4.60, 1.40, 0.28]) == [5, 3, 1]
