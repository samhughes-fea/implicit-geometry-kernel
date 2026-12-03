"""Shape sensitivities: SDF normal velocity, Hadamard moments, frozen-topology mesh (plan T4)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.integration.green import (
    ClosedSpline,
    PolygonCurve,
    exact_second_moments,
    moment_sensitivity,
    raw_moments,
    tensor_sensitivity,
)
from implicit_geometry_kernel.mesh.shell.morph import morph_mesh, node_jacobian
from implicit_geometry_kernel.mesh.shell.shell_mesh import shell_mesh
from implicit_geometry_kernel.sdf.sensitivity import shape_velocity
from implicit_geometry_kernel.sdf.shapes.airfoil import AirfoilSDF
from implicit_geometry_kernel.sdf.shapes.naca import naca_four_digit_vertices

A, B = 0.5, 0.09


def test_hadamard_derivatives_of_an_ellipse_match_the_closed_form():
    def field(bb):
        return lambda x, y: (np.hypot(x / A, y / bb) - 1.0) * min(A, bb)  # zero set is the ellipse

    th = np.linspace(0.0, 2.0 * np.pi, 160, endpoint=False)
    curve = ClosedSpline(np.column_stack([A * np.cos(th), B * np.sin(th)]))
    d = tensor_sensitivity(raw_moments(curve), moment_sensitivity(curve, lambda p: shape_velocity(field, B, p, dp=1e-7)))
    assert d["area"] == pytest.approx(np.pi * A, rel=1e-6)
    assert d["matrix"][1, 1] == pytest.approx(3.0 * np.pi * A * B**2 / 4.0, rel=1e-6)  # d Ixx / db
    assert d["matrix"][0, 0] == pytest.approx(np.pi * A**3 / 4.0, rel=1e-6)  # d Iyy / db
    assert d["centroid"] == pytest.approx([0.0, 0.0], abs=1e-9)


def _naca(tc):
    v = np.asarray(naca_four_digit_vertices(0, 0, tc, 400, 1.0))
    v = v[np.r_[True, np.linalg.norm(np.diff(v, axis=0), axis=1) > 1e-12]]
    return v if raw_moments(PolygonCurve(v))[0] > 0 else v[::-1]


def test_hadamard_on_an_airfoil_sdf_matches_finite_differences():
    curve = PolygonCurve(_naca(0.18))
    d = tensor_sensitivity(raw_moments(curve),
                           moment_sensitivity(curve, lambda p: shape_velocity(lambda tc: AirfoilSDF(_naca(tc)), 0.18, p, dp=1e-5)))
    h = 1e-4
    up, down = exact_second_moments([_naca(0.18 + h)], smooth=False), exact_second_moments([_naca(0.18 - h)], smooth=False)
    assert d["area"] == pytest.approx((up.area - down.area) / (2 * h), rel=1e-6)
    assert d["matrix"][1, 1] == pytest.approx((up.Ixx - down.Ixx) / (2 * h), rel=1e-5)


def _geo_at(root_chord):
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, root_chord, foil, twist=5.0, pitch_axis=0.3),
                Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-2R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.fixture(scope="module")
def mesh_and_geo():
    geo = _geo_at(1.0)
    return shell_mesh(geo, h=0.1, method="partition"), geo


def test_morph_onto_the_same_blade_is_the_identity(mesh_and_geo):
    mesh, geo = mesh_and_geo
    assert morph_mesh(mesh, geo, geo) == pytest.approx(np.asarray(mesh.nodes), abs=1e-12)


def test_node_jacobian_of_the_root_chord(mesh_and_geo):
    mesh, geo = mesh_and_geo
    jac = node_jacobian(mesh, _geo_at, 1.0, dp=1e-5)
    nodes = np.asarray(mesh.nodes)
    assert np.all(jac[:, 2] == 0.0)
    tip = np.abs(nodes[:, 2] - 4.0) < 1e-9
    assert np.abs(jac[tip]).max() == 0.0  # the tip station does not depend on the root chord
    root = np.abs(nodes[:, 2]) < 1e-9
    assert 0.5 < np.abs(jac[root]).max() < 0.8  # trailing edge moves about (1 - pivot) per metre of chord
    # Same connectivity at p + dp: the morphed mesh matches a fresh mesh's node count where the mesher agrees.
    fresh = shell_mesh(_geo_at(1.001), h=0.1, method="partition")
    assert len(fresh.nodes) == len(mesh.nodes)


@pytest.mark.filterwarnings("ignore:the ruled-strip shell mesher:DeprecationWarning")  # goes in 0.9.8
def test_morph_refuses_a_ruled_mesh():
    geo = _geo_at(1.0)
    ruled = shell_mesh(geo, h=0.2, method="ruled")
    with pytest.raises(ValueError):
        morph_mesh(ruled, geo, geo)
