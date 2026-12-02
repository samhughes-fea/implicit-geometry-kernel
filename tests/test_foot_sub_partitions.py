"""Stepped sub-partitions on the partition mesh: span windows, moving windows, foot builders (decision 0016)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import foot_sub_partitions
from implicit_geometry_kernel.mesh.shell.fields import assign_sub_partitions
from implicit_geometry_kernel.mesh.shell.invariants import check_junctions, check_shell_mesh
from implicit_geometry_kernel.mesh.shell.partition_mesh import partition_mesh
from implicit_geometry_kernel.structure import SubPartition, TableLaw, check_sub_partitions

H = 0.08
HOST = "skin_suction_surface:trailing_edge"


def _blade():
    foil = Airfoil.naca4("0018")
    stations = [
        Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3),
        Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(
        stations, "2D-F-LC-0R", 0.004,
        spar_cap_thickness=0.008, shear_web_thickness=0.004, pivot_fraction=0.3,
    )


@pytest.fixture(scope="module")
def geo():
    return _blade()


def test_t_window_laws_validate_and_evaluate():
    s = SubPartition("a", "h", (TableLaw([0.0, 4.0], [0.1, 0.3]), 0.5), 0.01)
    assert s.varies_in_t
    t0, t1 = s.t_window([0.0, 2.0, 4.0])
    assert t0 == pytest.approx([0.1, 0.2, 0.3]) and t1 == pytest.approx([0.5, 0.5, 0.5])
    assert s.contains([0.15, 0.25], 2.0).tolist() == [False, True]
    bad = SubPartition("b", "h", (TableLaw([0.0, 4.0], [0.1, 0.6]), 0.5), 0.01)
    with pytest.raises(ValueError, match="t0 >= t1"):
        bad.t_window(4.0)
    with pytest.raises(ValueError, match="t_range"):
        SubPartition("c", "h", (0.1,), 0.01)


def test_moving_windows_overlap_only_where_they_meet():
    a = SubPartition("a", "h", (0.0, TableLaw([0.0, 4.0], [0.2, 0.6])), 0.01)
    b = SubPartition("b", "h", (0.4, 1.0), 0.01, z_range=(0.0, 1.0))
    c = SubPartition("c", "h", (0.4, 1.0), 0.01, z_range=(3.0, 4.0))
    assert check_sub_partitions([a, b]) == []
    assert any("overlap" in m for m in check_sub_partitions([a, c]))


def test_span_window_ends_are_mesh_stations_and_nothing_straddles(geo):
    band = SubPartition("drop", HOST, (0.2, 0.5), 0.006, z_range=(1.03, 2.71), kind="ply_drop")
    mesh = partition_mesh(geo, h=H, sub_partitions=[band])
    assert any(abs(z - 1.03) < 1e-9 for z in mesh.stations)
    assert any(abs(z - 2.71) < 1e-9 for z in mesh.stations)
    out = assign_sub_partitions(mesh, geo, [band])
    assert not out.straddles.any()
    hit = out.band == "drop"
    assert hit.any()
    z0 = np.asarray(mesh.z0)[hit]
    z1 = np.asarray(mesh.z1)[hit]
    assert z0.min() >= 1.03 - 1e-9 and z1.max() <= 2.71 + 1e-9
    assert check_shell_mesh(mesh) == []
    # Outside its window the band's lines are held, not real.
    held = {line.key: line for line in mesh.skeleton if line.kind == "band"}
    assert set(held) == {("band", "drop", 0), ("band", "drop", 1)}
    for line in held.values():
        for z, h in zip(mesh.stations, line.held):
            assert h == (not 1.03 - 1e-9 <= z <= 2.71 + 1e-9)


def test_moving_window_lines_follow_the_law(geo):
    law = TableLaw([0.0, 4.0], [0.2, 0.45])
    band = SubPartition("taper", HOST, (law, 0.7), 0.006)
    mesh = partition_mesh(geo, h=H, sub_partitions=[band])
    out = assign_sub_partitions(mesh, geo, [band])
    assert not out.straddles.any()
    assert (out.band == "taper").any()


@pytest.mark.parametrize("kind", ["bond_flange", "web_foot", "wedge"])
def test_foot_builders_mesh_without_straddles(geo, kind):
    bands = foot_sub_partitions(geo, kind, 0.03, 0.006, eccentricity=(0.001, 0.0005))
    assert bands
    assert check_sub_partitions(bands) == []
    assert all(b.kind == kind and b.eccentricity == (0.001, 0.0005) for b in bands)
    mesh = partition_mesh(geo, h=H, sub_partitions=bands)
    assert check_shell_mesh(mesh) == []
    assert check_junctions(mesh, geo) == []
    out = assign_sub_partitions(mesh, geo, bands)
    assert not out.straddles.any()
    for b in bands:
        assert (out.band == b.name).any(), b.name
    stepped = out.band != ""
    assert np.allclose(out.thickness[stepped], 0.006)
    assert np.allclose(out.eccentricity[stepped], [0.001, 0.0005])


def test_flange_width_is_metres_along_the_host(geo):
    bands = foot_sub_partitions(geo, "bond_flange", 0.03, 0.006, members=["shear_web_1"], side="ahead")
    assert {b.name.split(":")[1] for b in bands} == {"shear_web_1"}
    for z in (0.0, 2.0, 4.0):
        graph = geo.section_at(z).shell_graph()
        runs = {r.name: r for r in graph.loop}
        for b in bands:
            pts = np.asarray(runs[b.host].points, float)[:, :2]
            length = float(np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1)))
            t0, t1 = b.t_window(z)
            # Linear in z between samples: within a fraction of a millimetre.
            assert float(t1 - t0) * length == pytest.approx(0.03, abs=5e-4)


def test_web_foot_lies_on_the_web_from_each_foot(geo):
    bands = foot_sub_partitions(geo, "web_foot", 0.02, 0.008)
    assert {b.host for b in bands} == {"shear_web_0", "shear_web_1"}
    ends = sorted((b.host, float(b.t_window(0.0)[0]) == 0.0) for b in bands)
    assert ends == [("shear_web_0", False), ("shear_web_0", True), ("shear_web_1", False), ("shear_web_1", True)]


def test_wedge_takes_the_acute_side_only(geo):
    wedges = foot_sub_partitions(geo, "wedge", 0.01, 0.01)
    flanges = foot_sub_partitions(geo, "bond_flange", 0.01, 0.01)
    assert len(wedges) == len(flanges) // 2


def test_builder_refuses_bad_input(geo):
    with pytest.raises(ValueError, match="kind"):
        foot_sub_partitions(geo, "rib", 0.01, 0.01)
    with pytest.raises(ValueError, match="width"):
        foot_sub_partitions(geo, "wedge", 0.0, 0.01)
    with pytest.raises(ValueError, match="side"):
        foot_sub_partitions(geo, "bond_flange", 0.01, 0.01, side="left")
