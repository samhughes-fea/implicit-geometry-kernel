"""Tagged skeleton lines with shared node ids on the partition mesh (decision 0015)."""

from dataclasses import replace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, Stringer
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell import SKELETON_LINE_KINDS, check_shell_mesh, check_skeleton
from implicit_geometry_kernel.mesh.shell.partition_mesh import partition_mesh
from implicit_geometry_kernel.structure import SubPartition

# Some tests here run the ruled-strip mesher, deprecated in 0.9.7; remove or port
# them to the partition mesher when it goes in 0.9.8.
pytestmark = pytest.mark.filterwarnings("ignore:the ruled-strip shell mesher:DeprecationWarning")

BAND_HOST = "skin_suction_surface:trailing_edge"


def _blade(layout="2D-F-LC-0R", **kw):
    foil = Airfoil.naca4("0018")
    stations = [
        Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3),
        Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(
        stations, layout, 0.004,
        spar_cap_thickness=0.008, shear_web_thickness=0.004, pitch_axis=0.3, **kw,
    )


@pytest.fixture(scope="module")
def banded():
    geo = _blade()
    band = SubPartition("flange", BAND_HOST, (0.13, 0.41), 0.006, kind="bond_flange")
    return geo, partition_mesh(geo, h=0.1, sub_partitions=[band])


def _users(mesh, surface=None, partition=None):
    out: set = set()
    for e, s, p in zip(mesh.elements, mesh.surface, mesh.partition):
        if (surface is None or s == surface) and (partition is None or p == partition):
            out.update(e)
    return out


def test_every_web_foot_band_edge_and_the_seam_is_a_tagged_line(banded):
    _geo, mesh = banded
    assert mesh.skeleton
    assert {line.kind for line in mesh.skeleton} <= set(SKELETON_LINE_KINDS)
    keys = {line.key for line in mesh.skeleton}
    for web in ("shear_web_0", "shear_web_1"):
        assert {("junction", web, 0), ("junction", web, 1)} <= keys
    assert {("band", "flange", 0), ("band", "flange", 1), ("ring_start",)} <= keys
    n_st = len(mesh.stations)
    for line in mesh.skeleton:
        assert len(line.node) == n_st and len(line.held) == n_st
    assert check_skeleton(mesh) == []


def test_a_junction_node_is_shared_by_the_skin_and_its_web(banded):
    _geo, mesh = banded
    skin = _users(mesh, "skin")
    for line in mesh.skeleton:
        if line.kind != "junction":
            continue
        web = _users(mesh, partition=line.member)
        assert all(k in skin and k in web for k in line.node)
        # One node per station, at that station's span, and distinct along the span.
        z = mesh.nodes[list(line.node), 2]
        assert z == pytest.approx(np.asarray(mesh.stations), abs=1e-12)
        assert len(set(line.node)) == len(line.node)


def test_a_line_is_a_mesh_line_along_the_span(banded):
    _geo, mesh = banded
    edges = mesh.edge_use()
    for line in mesh.skeleton:
        for a, b in zip(line.node, line.node[1:]):
            assert (min(a, b), max(a, b)) in edges


def test_the_ruled_strip_mesh_has_no_skeleton():
    mesh = shell_mesh(_blade(), h=0.25, method="ruled")
    assert mesh.skeleton == ()
    assert check_skeleton(mesh) == []


def test_a_web_that_ends_mid_span_holds_its_foot_lines():
    """The aft web of a leading-edge layout ends inside the span: its feet are held, then terminate."""
    geo = _blade("5D-F-LE-0R")
    mesh = partition_mesh(geo, h=0.25)
    feet = [line for line in mesh.skeleton if line.kind == "junction" and line.member == "shear_web_4"]
    assert len(feet) == 2
    for line in feet:
        assert line.terminates and any(line.held) and not all(line.held)
        assert all(n >= 0 for n in line.node)  # a held foot line still has a skin node
        # The web has nodes only where it is real, and there the foot is on it.
        web = _users(mesh, partition="shear_web_4")
        assert all(n in web for n, h in zip(line.node, line.held) if not h)
    assert check_shell_mesh(mesh) == []


def test_a_stringer_has_a_junction_and_a_free_edge():
    geo = _blade("2D-F-LC-2R", stringers=[Stringer("a", 0.6, 0.004, 0.02, extent=(1.0, 3.0))])
    mesh = partition_mesh(geo, h=0.25)
    lines = {line.kind: line for line in mesh.skeleton if line.member == "a"}
    assert set(lines) == {"junction", "free_edge"}
    free = lines["free_edge"]
    # The stringer exists from z = 1 to 3 only: no free-edge node outside.
    zs = np.asarray(mesh.stations)
    present = [n >= 0 for n in free.node]
    assert present == [bool(1.0 - 1e-6 <= z <= 3.0 + 1e-6) for z in zs]
    assert free.terminates
    assert check_skeleton(mesh) == []


def test_the_gate_catches_a_broken_skeleton_line(banded):
    _geo, mesh = banded
    line = next(line for line in mesh.skeleton if line.kind == "junction")
    i = mesh.skeleton.index(line)
    # Point the junction at another skin node at the same station: still on the
    # skin, but not on its web and not joined to its neighbours along the span.
    j = len(line.node) // 2
    moved = list(line.node)
    moved[j] = next(k for k in sorted(_users(mesh, "skin"))
                    if abs(mesh.nodes[k, 2] - mesh.stations[j]) < 1e-12 and k not in _users(mesh, "web"))
    bad = replace(mesh, skeleton=mesh.skeleton[:i] + (replace(line, node=tuple(moved)),) + mesh.skeleton[i + 1:])
    problems = check_skeleton(bad)
    assert any("not joined by a mesh edge" in p for p in problems)
    assert any("not on their member" in p for p in problems)
    assert check_shell_mesh(bad) == problems
    short = replace(mesh, skeleton=(replace(line, node=line.node[:-1]),))
    assert any("one node and one held flag" in p for p in check_skeleton(short))
    wild = replace(mesh, skeleton=(replace(line, node=(len(mesh.nodes),) + line.node[1:]),))
    assert any("out of range" in p for p in check_skeleton(wild))


def test_skeleton_csv_lists_each_line_at_each_station(banded, tmp_path):
    import csv

    from implicit_geometry_kernel.mesh.tables import write_mesh_tables

    _geo, mesh = banded
    write_mesh_tables(mesh, tmp_path)
    with (tmp_path / "skeleton.csv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == sum(sum(n >= 0 for n in line.node) for line in mesh.skeleton)
    foot = [r for r in rows if r["key"] == repr(("junction", "shear_web_0", 0))]
    assert [int(r["node_id"]) for r in foot] == list(next(
        line.node for line in mesh.skeleton if line.key == ("junction", "shear_web_0", 0)))
