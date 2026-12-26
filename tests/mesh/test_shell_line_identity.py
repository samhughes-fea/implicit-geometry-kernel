"""Mesh lines closer than ``e h`` are one line (decision 0052 rule 1, plan row SS3)."""
from __future__ import annotations

from importlib import import_module

import numpy as np
import pytest

from implicit_geometry_kernel.blade.trailing_edge import CLOSURE_NAME
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.provenance import capture_events
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES
from tests.test_shell_topology import _09_geo

mesher = import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")
H = 0.12
FOOT = ("junction", "shear_web_0", 1)
ON_FOOT = ("partition_boundary", (("skin", "cap"), FOOT), 0)
PARTS = ("partition_boundary", (("skin", "cap"), FOOT), 1)
CLOSURE = ("partition_boundary", ((CLOSURE_NAME, "skin"), None), 0)
BAND = ("band", "layer", 0)


def test_a_boundary_close_to_a_foot_wherever_it_is_takes_the_foots_place():
    # ring of 2 m, e h = 12 mm = 0.006 in u
    real = [
        {FOOT: 0.300, ON_FOOT: 0.302, PARTS: 0.305, CLOSURE: 0.004, BAND: 0.301, ("junction", "shear_web_0", 0): 0.304},
        {FOOT: 0.310, ON_FOOT: 0.315, PARTS: 0.330, CLOSURE: 0.002, BAND: 0.311},
        {FOOT: 0.320},
    ]
    with capture_events() as record:
        out = mesher._snap_close_lines(real, [0.006] * 3, [2.0] * 3, [0.0, 1.0, 2.0])
    assert [at[ON_FOOT] for at in out[:2]] == [0.300, 0.310]
    # close at one station only: it keeps its place (joining it there is a count change, rule 2)
    assert [at[PARTS] for at in out[:2]] == [0.305, 0.330]
    # a web foot, a closure boundary and a band edge never move
    for key in (FOOT, CLOSURE, BAND, ("junction", "shear_web_0", 0)):
        assert all(at[key] == before[key] for at, before in zip(out, real) if key in before)
    event, = [e for e in record if e.kind == "clamp"]
    assert event.data["line"] == repr(ON_FOOT) and event.data["onto"] == repr(FOOT)
    assert event.data["distance"] == pytest.approx(0.005 * 2.0) and event.data["stations"] == 2


def test_lines_further_apart_than_the_tolerance_are_left_alone():
    real = [{FOOT: 0.30, ON_FOOT: 0.31}, {FOOT: 0.31, ON_FOOT: 0.32}]
    with capture_events() as record:
        assert mesher._snap_close_lines(real, [0.006] * 2, [2.0] * 2, [0.0, 1.0]) is real
    assert not [e for e in record if e.kind == "clamp"]


def test_boundaries_micrometres_from_a_web_foot_share_its_nodes():
    """Before, three boundaries 4 to 7 um apart at one web foot gave quads of aspect 15,000."""
    mesh = shell_mesh(_09_geo("2D-F-PA-10R"), h=H, strict=True)
    moved = [e for e in mesh.build.events if e.kind == "clamp" and e.where == "mesh.shell.partition_mesh"]
    assert moved and all(0.0 < e.data["distance"] <= DEFAULT_TOLERANCES.mesh_line * H for e in moved)
    by_key = {repr(line.key): line for line in mesh.skeleton}
    for event in moved:
        line, onto = by_key[event.data["line"]], by_key[event.data["onto"]]
        both = [(a, b) for a, b in zip(np.asarray(line.node).ravel(), np.asarray(onto.node).ravel()) if a >= 0 and b >= 0]
        assert both and all(a == b for a, b in both)  # two names, one node at each station
    nodes = np.asarray(mesh.nodes)
    quads = np.array([e for e, s in zip(mesh.elements, mesh.surface) if len(e) == 4 and s in ("skin", "web")])
    edges = np.linalg.norm(nodes[quads] - np.roll(nodes[quads], -1, axis=1), axis=2)
    assert edges.min() > 1e-4  # was 7e-6 m


def _edges(*places):
    return [("band", f"ply{k}", 0) for k in range(len(places))], {("band", f"ply{k}", 0): u for k, u in enumerate(places)}


def test_layer_edges_stand_within_the_tolerance_of_their_own_place():
    """Five plies stepped by a third of the tolerance from a foot: two lines, not one (BG-152)."""
    keys, at = _edges(0.302, 0.304, 0.306, 0.308, 0.310)
    with capture_events() as record:
        lines, alias = mesher._merge_close_lines([{FOOT: 0.300, **at}] * 2, [0.0065] * 2, None, [2.0] * 2, [0.0, 1.0])
    assert [alias.get(k) for k in keys] == [FOOT, FOOT, FOOT, None, keys[3]]
    for key, line in alias.items():
        assert abs(lines[0][line] - at[key]) <= 0.0065
    moves = {e.data["line"]: e.data["distance"] for e in record if e.kind == "clamp"}
    assert moves[repr(keys[0])] == pytest.approx(0.002 * 2.0) and len(moves) == len(alias)


def test_the_two_edges_of_a_layer_never_share_a_line():
    near, far = ("band", "strip", 0), ("band", "strip", 1)
    lines, alias = mesher._merge_close_lines([{FOOT: 0.300, near: 0.301, far: 0.303}] * 2, [0.006] * 2)
    assert alias == {near: FOOT} and lines[0] == {FOOT: 0.300, far: 0.303}


def test_only_edges_that_cross_a_line_use_the_wider_tolerance():
    beside, over = ("band", "beside", 0), ("band", "over", 0)
    real = [{FOOT: 0.300, beside: 0.306, over: 0.306}, {FOOT: 0.300, beside: 0.308, over: 0.294}]
    _lines, alias = mesher._merge_close_lines(real, [0.001] * 2, [0.01] * 2)
    assert alias == {over: FOOT}


def test_a_narrow_strip_that_nears_a_line_keeps_its_width_unless_it_closes():
    """At a station a layer edge meets a close line, but the layer's other edge does not follow it there."""
    class Loop:
        u, w, length, seam = np.array([0.0, 1.0]), np.array([0.0, 100.0]), 10.0, None

    near, far = ("band", "strip", 0), ("band", "strip", 1)
    ring = [(("end", 0), 0.0), (FOOT, 0.300), (near, 0.3004), (far, 0.3008), (("end", 1), 1.0)]
    for closing, expected in ((frozenset(), 0.3008), (frozenset({"strip"}), 0.300)):
        breaks = [list(ring)]
        mesher._meet_close_lines(breaks, [frozenset()], [Loop()], [frozenset()], [0.0], 0.1, {}, [dict(ring)], 0.01, closing)
        assert [u for _k, u in breaks[0]][1:4] == [0.300, 0.300, expected]
    breaks = [list(ring)]  # no edge goes further than the reach from its own place
    mesher._meet_close_lines(breaks, [frozenset()], [Loop()], [frozenset()], [0.0], 0.1, {}, [dict(ring)], 0.003, frozenset())
    assert breaks[0] == ring


def test_a_layer_edge_that_crosses_a_foot_is_a_new_line_on_the_far_side():
    edge, hair = ("band", "ply", 0), ("band", "hair", 0)
    foot_lines = [{FOOT: 0.300}] * 4  # the web is absent at the first station, its foot held there
    real = [{edge: 0.28, hair: 0.301}, {FOOT: 0.30, edge: 0.29, hair: 0.299},
            {FOOT: 0.30, edge: 0.31, hair: 0.301}, {FOOT: 0.30}]
    hints = [{}, {}, {}, {edge: 0.28}]
    lines, waits = mesher._split_crossing_edges(real, hints, foot_lines, [0.002] * 4)
    assert [sorted(k for k in at if k[1] == "ply") for at in lines] == [[edge], [edge], [(*edge, 1)], []]
    assert waits[3] == {(*edge, 2): 0.28}  # back short of the foot, where it only waits: no line's hint
    assert all(hair in at for at in lines[:3])  # drawn on the foot: left to stand on it


def test_a_ply_whose_edge_passes_a_web_foot_meshes_and_keeps_its_area():
    """BG-153: a tapered ply on the cap over three webs, its edge passing the middle web's foot."""
    from dataclasses import replace

    from implicit_geometry_kernel.mesh import assign_layer_extents
    from implicit_geometry_kernel.structure import LayerExtent
    from implicit_geometry_kernel.structure.laws import TableLaw

    geo, zs = _09_geo("3D-F-LC-10R"), [6.0, 6.2, 6.4, 6.6, 6.8, 7.0]
    ply = LayerExtent("ply", "spar_cap_suction_surface", (TableLaw([6.0, 7.0], [0.3, 0.7]), 1.0), 0.001)
    area = {}
    for how in ("all", "span"):
        extent = replace(ply, mesh_lines=how)
        mesh = mesher.partition_mesh(geo, h=0.2, zs=zs, sub_partitions=[extent])
        a = assign_layer_extents(mesh, geo, [extent])
        size = np.asarray(mesh.element_quality["area"], float)
        area[how] = sum(size[i] * s for i, shares in enumerate(a.layer_shares) for s in shares)
        if how == "all":
            runs = [line for line in mesh.skeleton if line.kind == "band"]
            assert [line.key[3:] for line in runs] == [(), (1,)]  # one line either side of the foot
            assert all(a_held != b_held for a_held, b_held in zip(runs[0].held, runs[1].held))
    assert area["all"] == pytest.approx(area["span"], rel=5e-3)  # R9.12: "span" has no lines, the shares are the area
