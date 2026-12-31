"""Every span event is a row of the shell mesh (decision 0052 rule 3, plan row SS2)."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell import stations
from implicit_geometry_kernel.mesh.shell.stations import ShellEvent
from implicit_geometry_kernel.provenance import capture_events
from implicit_geometry_kernel.structure import LayerExtent, SubPartition
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES
from tests.test_shell_topology import _09_geo

H = 0.12
REACH = DEFAULT_TOLERANCES.mesh_line * H


def test_a_web_that_enters_and_leaves_inside_one_interval_gives_two_events():
    web = SimpleNamespace(index=0, z0=None, z1=None)
    geo = SimpleNamespace(region_graph=SimpleNamespace(webs=[web]),
                          stations=[SimpleNamespace(z=z) for z in (0.0, 1.0)])
    geo.section_at = lambda z: SimpleNamespace(dropped_web_indices=() if 0.2 <= z < 0.4 else (0,))
    seed, termination = stations._web_events(geo)
    assert (seed.feature, seed.change) == ("shear_web_0", "seed")
    assert (termination.feature, termination.change) == ("shear_web_0", "termination")
    # each bracket holds the change, with the web live at one end and absent at the other
    assert seed.bracket[0] < 0.2 <= seed.bracket[1] == seed.z
    assert termination.bracket[0] < 0.4 <= termination.bracket[1] == termination.z
    assert seed.bracket[1] - seed.bracket[0] <= 1e-6 and termination.bracket[1] - termination.bracket[0] <= 1e-6


def test_an_observed_event_beside_a_row_shares_it_and_says_so():
    events = [
        ShellEvent(0.0, "blade_boundary", "root"), ShellEvent(2.0, "blade_boundary", "tip"),
        ShellEvent(1.0, "transverse", "rib_1"),
        ShellEvent(0.995, "web_intersection", "shear_web_0", "termination", bracket=(0.9949, 0.995)),
        ShellEvent(0.5, "web_intersection", "shear_web_1", "seed", bracket=(0.4999, 0.5)),
        ShellEvent(0.508, "cap_closure_contact", "trailing_edge_closure", "separation", "suction", (0.508, 0.5081)),
        ShellEvent(1.5, "web_intersection", "shear_web_1", "termination", bracket=(1.4999, 1.5)),
    ]
    rows = sorted(event.z for event in events)
    with capture_events() as record:
        shared = stations._share_rows(events, rows, lambda z: H)
    # the web end 5 mm from the rib takes the rib's row; the contact 8 mm from the seed takes the seed's
    assert shared == (0.0, 0.5, 1.0, 1.5, 2.0)
    moved = {e.data["feature"]: e.data for e in record if e.kind == "clamp"}
    assert set(moved) == {"shear_web_0", "trailing_edge_closure"}
    assert moved["shear_web_0"]["row_z"] == 1.0 and moved["shear_web_0"]["distance"] == pytest.approx(0.005)
    assert all(data["distance"] <= data["reach"] == pytest.approx(REACH) for data in moved.values())
    # nothing moves when the rows are further apart than the reach
    with capture_events() as record:
        assert stations._share_rows(events, rows, lambda z: 0.04) == tuple(rows)
    assert not [e for e in record if e.kind == "clamp"]


def test_every_event_of_the_four_web_layout_is_a_row():
    geo = _09_geo("4D-F-PA-10R")
    events = stations._shell_events(geo)
    observed = [e for e in events if e.kind in stations.OBSERVED_EVENTS]
    # the aft web enters just outboard of the root and leaves again; a cap leaves the closure twice
    assert {(e.kind, e.feature, e.change) for e in observed} >= {
        ("web_intersection", "shear_web_3", "seed"), ("web_intersection", "shear_web_3", "termination"),
        ("cap_closure_contact", "trailing_edge_closure", "separation"),
    }
    rows = np.asarray(stations.mesh_stations(geo, h=H))
    for event in events:
        distance = float(np.abs(rows - event.z).min())
        if event.kind in stations.OBSERVED_EVENTS:
            assert distance <= REACH, event
        else:
            assert distance == 0.0, event


def test_a_web_end_beside_a_rib_shares_the_ribs_row_and_the_web_reaches_it():
    geo = _09_geo("3D-F-PA-10R")
    end, = [e for e in stations._web_events(geo) if e.feature == "shear_web_0"]
    rib = min((float(m.z) for m in geo.transverse), key=lambda z: abs(z - end.z))
    assert 0.0 < rib - end.z < REACH  # the web leaves the section 3 mm inboard of a rib
    mesh = shell_mesh(geo, h=H, strict=True)
    rows = np.asarray(mesh.stations)
    assert rib in rows and end.z not in rows
    pitch = np.diff(rows)
    assert np.max(np.maximum(pitch[:-1] / pitch[1:], pitch[1:] / pitch[:-1])) <= 2.0 * (1 + 1e-9)
    z = np.asarray(mesh.nodes)[:, 2]
    assert max(z[list(e)].max() for e, name in zip(mesh.elements, mesh.name) if name == "shear_web_0") == rib
    clamp, = [e for e in mesh.build.events if e.kind == "clamp" and e.where == "mesh.shell.stations"]
    assert clamp.data["feature"] == "shear_web_0" and clamp.data["row_z"] == rib
    assert clamp.data["distance"] == pytest.approx(rib - end.z)


def test_rows_grade_away_from_a_short_bay():
    """Decision 0052 rule 4: two neighbouring bays differ by at most a factor of two."""
    for anchors in ([0.0, 0.0258, 9.0], [0.0, 4.0, 4.01, 9.0], [0.0, 0.03, 0.2, 9.0]):
        rows = np.array(stations._fill_gaps(anchors, lambda z: 0.12))
        pitch = np.diff(rows)
        assert set(anchors) <= set(rows.tolist())
        assert float(np.max(np.maximum(pitch[1:] / pitch[:-1], pitch[:-1] / pitch[1:]))) <= 2.0
        assert float(pitch.max()) <= 0.12 * (1.0 + 1e-9)
    # a gap with no short bay beside it keeps its equal bays
    assert np.diff(stations._fill_gaps([0.0, 3.0, 9.0], lambda z: 0.12)) == pytest.approx(0.12)


def test_rows_between_events_close_together_differ_by_no_more_than_the_growth():
    """BG-172: two short bays side by side, and any five events within a few edges of each other."""
    rng = np.random.default_rng(0)
    clusters = [[0.0258, 0.0379]] + [list(0.012 * np.arange(1, 6) + np.sort(rng.uniform(0.0, 0.35, 5))) for _ in range(200)]
    for events in clusters:
        pitch = np.diff(stations._fill_gaps([0.0, *events, 2.0], lambda z: 0.12))
        assert float(np.max(np.maximum(pitch[1:] / pitch[:-1], pitch[:-1] / pitch[1:]))) <= 2.0 * (1.0 + 1e-9), events
        assert float(pitch.min()) >= 0.01, events  # and no bay is made much shorter than the events are apart



def test_a_key_crossing_beside_a_row_shares_it_and_says_so(monkeypatch):
    """BG-129: a crossing a hair from a row is on that row, not a row of its own.

    Bisection places a crossing only to the noise of the chord fractions it
    compares, so one found again between the rows can land nanometres from a
    row. A row of its own there is a bay of that length, and the pitch grading
    from it (rule 4) filled the span with tens of thousands of rows.
    """
    geo = _09_geo("2B-CN-LC-0R")
    plain = stations.mesh_stations(geo, h=H)
    row = plain[len(plain) // 2]
    far = 0.5 * (plain[3] + plain[4])
    monkeypatch.setattr(stations, "key_crossing_stations", lambda g, zs: (row + 3e-8, far))
    with capture_events() as events:
        rows = stations.mesh_stations(geo, h=H)
    assert row in rows and row + 3e-8 not in rows and far in rows
    assert len(rows) <= len(plain) + 2
    assert float(np.min(np.diff(rows))) >= REACH
    clamp, = [e for e in events if e.kind == "clamp" and e.data.get("event") == "key_crossing"]
    assert clamp.data["row_z"] == row and clamp.data["distance"] == pytest.approx(3e-8)


def test_window_ends_a_hair_apart_stand_on_one_row_and_say_so():
    """BG-216: two ends of span windows closer than ``e h`` are one row, as is an end beside a row."""
    bands = [SubPartition("a", "skin_suction_surface", (0.2, 0.4), 0.01, z_range=(0.5, 1.2)),
             SubPartition("b", "skin_suction_surface", (0.5, 0.7), 0.01, z_range=(1.2 + 1e-6, 1.795)),
             SubPartition("c", "skin_suction_surface", (0.8, 0.9), 0.01),
             SubPartition("d", "skin_suction_surface", (0.1, 0.15), 0.01, z_range=(-1.0, 2.0))]
    rows = [0.0, 0.3, 0.6, 0.9, 1.5, 1.8, 2.0]
    with capture_events() as record:
        out, windows = stations._window_rows(rows, bands, lambda z: H)
    # 0.5 and 1.2 are rows of their own; b's start takes a's end; b's end takes the row 5 mm away
    assert out == [0.0, 0.3, 0.5, 0.6, 0.9, 1.2, 1.5, 1.8, 2.0]
    assert windows == [(0.5, 1.2), (1.2, 1.8), None, (0.0, 2.0)]
    moved = [e.data for e in record if e.kind == "clamp"]
    assert [(d["feature"], d["row_z"]) for d in moved] == [("b", 1.2), ("b", 1.8)]
    assert moved[0]["distance"] == pytest.approx(1e-6, abs=1e-9) and moved[1]["distance"] == pytest.approx(0.005)
    assert all(d["distance"] <= d["reach"] == pytest.approx(REACH) for d in moved)


def test_a_mesh_with_window_ends_a_hair_apart_has_one_row_there():
    """BG-216: the mesh of two layers whose windows end a micrometre apart has one row there."""
    geo = _09_geo("2D-F-LC-0R")
    z = 0.4 * float(geo.stations[-1].z)
    host = next(r.name for r in geo.section_at(z).shell_graph().loop if "cap" in r.name)
    extents = [LayerExtent("p", host, (0.1, 0.9), 0.002, z_range=(0.0, z), mesh_lines="span"),
               LayerExtent("q", host, (0.1, 0.9), 0.002, z_range=(z + 1e-6, 2.0 * z), mesh_lines="span")]
    with capture_events() as record:
        mesh = shell_mesh(geo, h=H, sub_partitions=extents)
    rows = np.unique(np.round(mesh.nodes[:, 2], 9))
    assert rows[np.abs(rows - z) <= REACH].tolist() == [pytest.approx(z, abs=1e-9)]
    moved = [e.data for e in record if e.kind == "clamp" and e.data.get("event") == "band_window"]
    assert any(d["feature"] == "q" and d["event_z"] == z + 1e-6 for d in moved)
    assert all(d["distance"] <= d["reach"] for d in moved)


def test_a_window_end_between_two_rows_has_graded_bays_beside_it():
    """BG-224: a layer's end is a row before the regular rows are placed, so no short bay stands beside it."""
    geo = _09_geo("2D-F-LC-0R")
    z = 0.413 * float(geo.stations[-1].z)  # 0.3 of an edge past a regular row of the mesh without the layer
    host = next(r.name for r in geo.section_at(z).shell_graph().loop if "cap" in r.name)
    extents = [LayerExtent("p", host, (0.1, 0.9), 0.002, z_range=(0.0, z))]
    plain = np.asarray(stations._rows_with_windows(geo, H, ()))
    assert 0.2 * H < np.min(np.abs(plain - z)) < 0.4 * H
    rows = np.asarray(stations._rows_with_windows(geo, H, extents))
    at = int(np.argmin(np.abs(rows - z)))
    assert rows[at] == pytest.approx(z, abs=1e-9)
    bays = np.diff(rows)[at - 3:at + 3]
    assert bays.min() > 0.5 * H
    assert np.max(bays[1:] / bays[:-1]) < 2.0 + 1e-9 and np.min(bays[1:] / bays[:-1]) > 0.5 - 1e-9


def test_the_edge_size_grows_along_the_span_no_faster_than_the_grading():
    """BG-236: a row's edge is no more than its neighbour's plus the grading times the bay between them."""
    import importlib

    pm = importlib.import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")

    class Loop:
        def __init__(self, edge):
            self.edge, self.capped = np.asarray(edge, float), None

        def edge_at(self, u):
            return np.interp(u, np.linspace(0.0, 1.0, len(self.edge)), self.edge)

        def cap_along_span(self, u, edge):
            self.capped = np.asarray(edge, float)

    fine, coarse = [0.02, 0.02, 0.10], [0.10, 0.10, 0.10]
    loops = [Loop(coarse), Loop(coarse), Loop(fine), Loop(coarse), Loop(coarse)]
    z = [0.0, 0.1, 0.2, 0.3, 0.5]
    pm._grade_edges_along_span(loops, z)
    assert loops[2].capped is None  # the finest row keeps its own size
    for j, far in ((1, 0.1), (3, 0.1), (4, 0.3)):
        assert loops[j].capped[0] == pytest.approx(0.02 + pm._GRADING * far, abs=1e-12)
        assert loops[j].capped[-1] == pytest.approx(0.10, abs=1e-12)  # no cap where the neighbour is as coarse
    assert loops[0].capped[0] == pytest.approx(0.02 + pm._GRADING * 0.2, abs=1e-12)


def test_a_change_of_count_is_moved_out_of_a_bay_too_short_for_its_pattern():
    """A count change in a bay under three quarters of an edge is made in the first longer bay beside it."""
    from implicit_geometry_kernel.mesh.shell.partition_mesh import _change_in_long_bays

    length = [1.0] * 6
    # Edges of 0.2 at five columns: the bays of 0.06 are too short, the bay of 0.24 after them is not.
    assert _change_in_long_bays([9, 7, 5, 5, 5, 5], length, [0.24, 0.06, 0.06, 0.24, 0.24], 2) == [9, 7, 7, 7, 5, 5]
    # The same from the other side.
    assert _change_in_long_bays([5, 5, 5, 5, 7, 9], length, [0.24, 0.24, 0.06, 0.06, 0.24], 2) == [5, 5, 7, 7, 7, 9]
    # A change in a long bay stays, and so does one with no longer bay beside it.
    assert _change_in_long_bays([7, 7, 5, 5, 5, 5], length, [0.24] * 5, 2) == [7, 7, 5, 5, 5, 5]
    assert _change_in_long_bays([7, 5, 5, 5, 5, 5], length, [0.06] * 5, 2) == [7, 5, 5, 5, 5, 5]


def test_a_window_end_a_hair_past_a_regular_row_makes_no_sliver_bay():
    """BG-309: in 0.9.18 a layer's end 0.04 mm past a regular row of the mesh became a row of its own,
    so the mesh had a bay 0.04 mm long of sliver elements. The ends are now rows before the regular
    rows are placed (BG-224), so no regular row stands beside one."""
    geo = _09_geo("2D-F-LC-0R")
    plain = np.asarray(shell_mesh(geo, h=H).stations, float)
    near = float(plain[int(np.argmin(np.abs(plain - 0.413 * float(geo.stations[-1].z))))])
    z = near + 4e-5
    host = next(r.name for r in geo.section_at(z).shell_graph().loop if "cap" in r.name)
    extents = [LayerExtent("p", host, (0.1, 0.9), 0.002, z_range=(0.0, z))]
    rows = np.sort(np.asarray(shell_mesh(geo, h=H, sub_partitions=extents).stations, float))
    assert np.min(np.abs(rows - z)) <= 1e-9 or np.min(np.abs(rows - near)) <= 1e-9
    assert np.min(np.diff(rows)) > REACH
