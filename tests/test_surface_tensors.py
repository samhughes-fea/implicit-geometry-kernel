"""Surface tensors on partition patches and shell meshes (plan T1, decision 0017)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.patch import PartitionPatch, SurfaceTensors
from implicit_geometry_kernel.mesh.shell.fields import node_curvature, surface_tensors
from implicit_geometry_kernel.mesh.shell.shell_mesh import shell_mesh

SKIN_LE = "skin_suction_surface:leading_edge"
RADIUS = 0.5 - 0.002  # mid-surface radius of the cylinder's 4 mm skin


def _cylinder():
    foil = Airfoil.ellipse(1.0)
    stations = [Station(0.0, 1.0, foil, twist=0.0, pitch_axis=0.5), Station(4.0, 1.0, foil, twist=0.0, pitch_axis=0.5)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.5)


def _twisted(n):
    foil = Airfoil.naca4("0018")
    zs = np.linspace(0.0, 6.0, n)
    stations = [Station(float(z), float(1.0 - 0.06 * z), foil, twist=float(12.0 * np.sin(z / 2.0)), pitch_axis=0.3)
                for z in zs]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3, span_interp="pchip")


@pytest.fixture(scope="module")
def cylinder():
    return _cylinder()


@pytest.fixture(scope="module")
def cylinder_mesh(cylinder):
    return shell_mesh(cylinder, h=0.1, method="partition")


def test_a_cylinder_has_zero_gaussian_and_half_inverse_radius_mean_curvature(cylinder):
    patch = PartitionPatch(cylinder, SKIN_LE, np.linspace(0.0, 4.0, 9))
    st = patch.tensors(np.linspace(0.1, 0.8, 8), np.full(8, 2.0))
    assert isinstance(st, SurfaceTensors) and len(st) == 8
    assert np.all(np.abs(st.gaussian) < 1e-3)
    assert np.abs(st.mean) == pytest.approx(np.full(8, 0.5 / RADIUS), rel=5e-3)  # R8.10: curvature of the patch
    expected = np.linalg.norm(st.x_t, axis=1) * np.linalg.norm(st.x_z, axis=1)
    assert st.area_element == pytest.approx(expected, rel=1e-9)


def test_tensors_are_consistent_with_each_other_and_with_at():
    patch = PartitionPatch(_twisted(31), SKIN_LE, np.linspace(0.0, 6.0, 31))
    ts, zs = np.array([0.1, 0.35, 0.6, 0.9]), np.array([0.5, 2.2, 3.9, 5.5])
    st = patch.tensors(ts, zs)
    assert st.shape == pytest.approx(np.linalg.solve(st.first, st.second), abs=1e-12)
    assert st.gaussian == pytest.approx(np.linalg.det(st.shape), rel=1e-9, abs=1e-12)
    assert st.mean == pytest.approx(0.5 * np.trace(st.shape, axis1=1, axis2=2), rel=1e-9, abs=1e-12)
    assert st.normal_curvature(st.d1) == pytest.approx(st.k1, abs=1e-9)
    assert st.normal_curvature(st.d2) == pytest.approx(st.k2, abs=1e-9)
    for j in range(len(ts)):
        sp = patch.at(ts[j], zs[j])
        if sp.k1 != 0.0:
            assert st.k1[j] == pytest.approx(sp.k1, rel=1e-12)
        assert st.k2[j] == pytest.approx(sp.k2, rel=1e-12)


def test_gauss_points_integrate_the_true_partition_area(cylinder, cylinder_mesh):
    samples = surface_tensors(cylinder_mesh, cylinder, partition=SKIN_LE, at="gauss", order=3)
    graph = cylinder.section_at(2.0).shell_graph()
    run = next(r for r in graph.loop if r.name == SKIN_LE)
    pts = np.asarray(run.points, float)[:, :2]
    exact = float(np.linalg.norm(np.diff(pts, axis=0), axis=1).sum()) * 4.0
    assert samples.area.sum() == pytest.approx(exact, rel=1e-4)  # R8.10: area of the patch
    assert np.all(samples.element >= 0) and np.all(samples.node == -1)
    assert np.all(samples.weight > 0.0)


def test_node_samples_agree_with_node_curvature(cylinder, cylinder_mesh):
    samples = surface_tensors(cylinder_mesh, cylinder, partition=SKIN_LE, at="nodes")
    nc = node_curvature(cylinder_mesh, cylinder, partition=SKIN_LE)
    k2 = samples.tensors.k2
    assert k2 == pytest.approx(nc["k2"][samples.node], rel=1e-9)
    assert np.all(np.isnan(samples.area))


def test_centroid_samples_one_per_element(cylinder, cylinder_mesh):
    samples = surface_tensors(cylinder_mesh, cylinder, partition=SKIN_LE, at="centroids")
    members = [i for i, p in enumerate(cylinder_mesh.partition) if p == SKIN_LE]
    assert sorted(samples.element.tolist()) == members


def test_surface_tensors_refuses_bad_requests(cylinder, cylinder_mesh):
    with pytest.raises(ValueError):
        surface_tensors(cylinder_mesh, cylinder, partition=SKIN_LE, at="faces")
    with pytest.raises(ValueError):
        surface_tensors(cylinder_mesh, cylinder, partition=SKIN_LE, at="gauss", order=4)
    with pytest.raises(ValueError):
        surface_tensors(cylinder_mesh, cylinder, partition="not_a_partition")


def test_offset_tensors_follow_the_shifter(cylinder):
    patch = PartitionPatch(cylinder, SKIN_LE, np.linspace(0.0, 4.0, 9))
    st = patch.tensors([0.3, 0.5, 0.7], [1.0, 2.0, 3.0])
    zeta = 0.002  # along the patch normal, which points to the axis here
    off = st.offset(zeta)
    assert off.k2 == pytest.approx(st.k2 / (1.0 - zeta * st.k2), rel=1e-9)
    assert off.k2 == pytest.approx(np.full(3, 1.0 / (RADIUS - zeta)), rel=1e-3)  # R8.10: parallel surface
    assert off.area_element / st.area_element == pytest.approx(st.area_ratio(zeta), rel=1e-12)
    assert off.x == pytest.approx(st.x + zeta * st.normal)
    with pytest.raises(ValueError):
        st.offset(1.0)


@pytest.mark.parametrize("name", [SKIN_LE, "spar_cap_suction_surface", "shear_web_0"])
def test_gauss_bonnet_holds_on_smooth_patches(name):
    patch = PartitionPatch(_twisted(31), name, np.linspace(0.0, 6.0, 31))
    assert abs(patch.gauss_bonnet()) < 1e-9
    assert abs(patch.gauss_bonnet(1.0, 2.5)) < 1e-9


def test_patch_area_of_a_cylinder_partition(cylinder):
    patch = PartitionPatch(cylinder, SKIN_LE, np.linspace(0.0, 4.0, 9))
    half = patch.area(0.0, 2.0)
    assert patch.area() == pytest.approx(2.0 * half, rel=1e-12)
    with pytest.raises(ValueError):
        patch.area(3.0, 1.0)


@pytest.mark.xfail(strict=True, reason="BG-217: a spar cap that runs a few millimetres past a web's face is a cap run of its own in the shell graph (BG-207); the shell mesher snaps its edge onto the web's foot, so the leading-edge skin elements cover that strip and outgrow their patch")
def test_area_report_flat_facets_fall_short_of_the_patch(cylinder, cylinder_mesh):
    from implicit_geometry_kernel.mesh.shell.fields import area_report

    report = area_report(cylinder_mesh, cylinder)
    assert SKIN_LE in report and "shear_web_0" in report
    assert -2e-3 < report[SKIN_LE]["rel_error"] < 0.0
    assert abs(report["shear_web_0"]["rel_error"]) < 1e-9
