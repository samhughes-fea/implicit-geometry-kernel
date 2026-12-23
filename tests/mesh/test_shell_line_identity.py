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
