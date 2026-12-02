"""Smooth section curves in the partition mesher (decision 0017, plan item L4b, R9.18)."""

import warnings

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.patch import PartitionPatch
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.invariants import check_junctions, check_shell_mesh, junction_offsets
from implicit_geometry_kernel.mesh.shell.partition_mesh import partition_mesh
from implicit_geometry_kernel.mesh.shell.smooth_section import UnderSampledSection

H = 0.12
SKIN = 0.004
ZS = [0.0, 1.0, 2.0, 3.0]


def _blade(foil, pitch=0.3, layout="2D-F-LC-0R", twist=5.0):
    stations = [Station(0.0, 1.0, foil, twist=twist, pitch_axis=pitch),
                Station(3.0, 0.8, foil, twist=0.0, pitch_axis=pitch)]
    return BladeGeometry(stations, layout, SKIN, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pivot_fraction=pitch)


@pytest.fixture(scope="module")
def naca():
    geo = _blade(Airfoil.naca4("0018"))
    return geo, partition_mesh(geo, h=H, zs=ZS), partition_mesh(geo, h=H, zs=ZS, section_curve="spline")


def test_the_default_mesh_is_unchanged(naca):
    geo, plain, _smooth = naca
    assert partition_mesh(geo, h=H, zs=ZS, section_curve="polyline").digest() == plain.digest()
    assert plain.recipe.section_curve == "polyline"
    assert plain.provenance()["section_curve"] == "polyline"


def test_spline_nodes_keep_the_topology_and_move_by_a_sagitta(naca):
    _geo, plain, smooth = naca
    assert smooth.recipe.section_curve == "spline"
    assert smooth.provenance()["section_curve"] == "spline"
    n = plain.n_source
    assert smooth.n_source == n
    sheet = [i for i, s in enumerate(plain.surface) if s in ("skin", "web")]
    assert [plain.elements[i] for i in sheet] == [smooth.elements[i] for i in sheet]
    assert [ln.key for ln in plain.skeleton] == [ln.key for ln in smooth.skeleton]
    move = np.linalg.norm(plain.nodes[:n] - smooth.nodes[:n], axis=1)
    assert 0.0 < move.max() < 1e-4
    assert np.all(plain.nodes[:n, 2] == smooth.nodes[:n, 2])  # nodes stay in their station plane


def test_spline_web_feet_lie_on_both_smooth_curves(naca):
    geo, _plain, smooth = naca
    assert check_shell_mesh(smooth) == []
    offsets = junction_offsets(smooth, geo)
    assert offsets
    assert max(d for *_, d, _ in offsets) < 1e-12
    assert max(d for *_, d in offsets if not np.isnan(d)) < 1e-12
    assert check_junctions(smooth, geo) == []


def test_spline_nodes_are_nearer_the_true_circle():
    # A circular section: the mid-surface is a circle of radius c/2 - t/2 about
    # the section centre, so the polyline's chord error shows on every node.
    geo = _blade(Airfoil.ellipse(1.0, n=41), pitch=0.5, twist=0.0)
    plain = partition_mesh(geo, h=0.2, zs=[0.0, 1.5, 3.0])
    smooth = partition_mesh(geo, h=0.2, zs=[0.0, 1.5, 3.0], section_curve="spline")

    def radial_error(mesh):
        worst = 0.0
        skin = {k for e, s in zip(mesh.elements, mesh.surface) if s == "skin" for k in e}
        for z in mesh.stations:
            ids = [k for k in skin if abs(mesh.nodes[k, 2] - z) < 1e-12]
            xy = mesh.nodes[ids, :2]
            radius = 0.5 * float(geo.interpolate(z)[0]) - 0.5 * SKIN
            centre = 0.5 * (xy.max(axis=0) + xy.min(axis=0))
            worst = max(worst, float(np.max(np.abs(np.linalg.norm(xy - centre, axis=1) - radius))))
        return worst

    assert radial_error(smooth) < 0.2 * radial_error(plain)


def test_spline_mesh_through_shell_mesh_and_strict():
    geo = _blade(Airfoil.naca4("2418"), layout="3D-F-LE-0R")
    mesh = shell_mesh(geo, h=0.2, zs=ZS, section_curve="spline", strict=True)
    assert "partition" in tuple(mesh.constructor)
    assert mesh.recipe.section_curve == "spline"
    with pytest.raises(ValueError, match="section_curve"):
        shell_mesh(geo, h=0.2, method="ruled", section_curve="spline")
    with pytest.raises(ValueError, match="section_curve"):
        shell_mesh(geo, 5, section_curve="spline")


def test_an_under_sampled_section_raises_or_flags():
    geo = _blade(Airfoil.naca4("0018"))
    with pytest.raises(UnderSampledSection, match="too sparse"):
        partition_mesh(geo, h=0.3, zs=[0.0, 3.0], section_curve="spline", section_rtol=1e-9)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        partition_mesh(geo, h=0.3, zs=[0.0, 3.0], section_curve="spline", section_rtol=1e-9,
                       section_sampling="flag")
    assert any("too sparse" in str(w.message) for w in caught)


def test_bad_options():
    geo = _blade(Airfoil.naca4("0018"))
    with pytest.raises(ValueError, match="section_curve"):
        partition_mesh(geo, h=0.3, section_curve="cst")
    with pytest.raises(ValueError, match="section_sampling"):
        partition_mesh(geo, h=0.3, section_curve="spline", section_sampling="ignore")


def test_patch_distance_hessian_on_a_cylinder():
    foil = Airfoil.ellipse(1.0)
    stations = [Station(0.0, 1.0, foil, twist=0.0, pitch_axis=0.5), Station(4.0, 1.0, foil, twist=0.0, pitch_axis=0.5)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", SKIN, spar_cap_thickness=0.008,
                        shear_web_thickness=0.004, pivot_fraction=0.5)
    patch = PartitionPatch(geo, "skin_suction_surface:leading_edge", np.linspace(0.0, 4.0, 9))
    sp = patch.at(0.5, 2.0)
    radius = 1.0 / sp.k2
    q = sp.x + 0.01 * sp.normal + np.array([0.0, 0.0, 0.1])
    d = patch.distance(q, z0=2.1)
    assert d.phi == pytest.approx(0.01, abs=1e-9)
    assert np.allclose(d.gradient, sp.normal, atol=1e-9)
    # The normal points to the axis here, so phi grows towards it: the Hessian
    # is -(I - n n^T - e_z e_z^T) / r with r = radius - phi.
    g = sp.normal
    exact = -(np.eye(3) - np.outer(g, g) - np.diag([0.0, 0.0, 1.0])) / (radius - 0.01)
    assert np.allclose(d.hessian, exact, atol=1e-3 / radius)
    assert np.allclose(d.hessian @ g, 0.0, atol=1e-9)
