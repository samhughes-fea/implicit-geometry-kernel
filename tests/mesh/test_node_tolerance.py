"""Node-position covariance through the frozen-topology node Jacobian (R9.22)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import with_parameter
from implicit_geometry_kernel.mesh.shell.morph import morph_mesh, node_jacobian
from implicit_geometry_kernel.mesh.shell.shell_mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.tolerance import (
    NodePositionCovariance,
    node_position_covariance,
    node_position_jacobian,
)
from implicit_geometry_kernel.section.properties.tolerance import parameter_covariance, tolerance_std

NAMES = ("skin_thickness", "chord[0]", "twist[1]")


def _blade():
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, foil, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.fixture(scope="module")
def setup():
    geo = _blade()
    mesh = shell_mesh(geo, h=0.6, method="partition")  # coarse: every morph cuts the blade at each station
    return mesh, geo, node_position_jacobian(mesh, geo, NAMES, dp=1e-5)


def test_columns_are_the_one_parameter_node_jacobians(setup):
    mesh, geo, jac = setup
    assert jac.parameters == NAMES
    assert jac.point == pytest.approx([0.004, 1.0, 0.0])
    one = node_jacobian(mesh, lambda p: with_parameter(geo, "chord[0]", p), 1.0, dp=1e-5)
    assert jac.column("chord[0]") == pytest.approx(one, rel=1e-9, abs=1e-12)
    assert np.all(jac.matrix[:, 2, :] == 0.0)  # nodes stay on their station
    assert jac.flat().shape == (3 * len(mesh.nodes), 3)
    with pytest.raises(KeyError):
        jac.column("span")


def test_independent_skin_tolerance_moves_the_skin_by_half(setup):
    mesh, geo, jac = setup
    sigma = 1e-4
    out = NodePositionCovariance(jac, np.diag([sigma**2, 0.0, 0.0]))
    skin = sorted({k for i, s in enumerate(mesh.surface) if s == "skin" for k in mesh.elements[i]})
    assert np.median(out.radial_std()[skin]) == pytest.approx(0.5 * sigma, rel=0.05)  # R9.17: median over skin nodes
    assert out.std()[:, 2] == pytest.approx(0.0, abs=0.0)


def test_blocks_agree_with_the_full_matrix_and_the_shares_sum_to_one(setup):
    mesh, geo, jac = setup
    std = tolerance_std([4e-4, 5e-3, 0.5], "normal")
    corr = np.array([[1.0, 0.3, 0.0], [0.3, 1.0, -0.2], [0.0, -0.2, 1.0]])
    c = parameter_covariance(std, corr)
    out = NodePositionCovariance(jac, c)
    pick = [0, 7, len(mesh.nodes) - 1]
    full = out.full(pick)
    assert full[0:3, 0:3] == pytest.approx(out.cov(pick[0]), rel=1e-12, abs=1e-20)
    assert full[0:3, 3:6] == pytest.approx(out.cov(pick[0], pick[1]), rel=1e-12, abs=1e-20)
    assert out.covariances()[pick[2]] == pytest.approx(out.cov(pick[2]), rel=1e-12, abs=1e-20)
    assert np.sqrt(np.diagonal(out.covariances(), axis1=1, axis2=2)) == pytest.approx(out.std(), rel=1e-12, abs=1e-20)
    k = int(np.argmax(out.radial_std()))
    shares = out.variance_shares(k, [1.0, 0.0, 0.0])
    assert sum(shares.values()) == pytest.approx(1.0)
    assert out.std_along([1.0, 0.0, 0.0]) == pytest.approx(out.std()[:, 0], rel=1e-12, abs=1e-20)
    assert out.std_along(np.tile([0.0, 2.0, 0.0], (len(mesh.nodes), 1))) == pytest.approx(out.std()[:, 1], rel=1e-12, abs=1e-20)
    assert out.correlation(k, k, [1.0, 0.0, 0.0]) == pytest.approx(1.0)


def test_first_order_model_matches_monte_carlo_on_the_same_draws(setup):
    """Linearised draws against morphed meshes: only the first-order error is left."""
    mesh, geo, jac = setup
    std = np.array([2e-4, 0.01, 0.5])
    rng = np.random.default_rng(3)
    draws = jac.point + rng.standard_normal((8, 3)) * std
    exact = []
    for v in draws:
        g = geo
        for nm, x in zip(NAMES, v):
            g = with_parameter(g, nm, float(x))
        exact.append(morph_mesh(mesh, geo, g))
    exact = np.array(exact)
    lin = np.array([jac.linearised(v) for v in draws])
    scale = np.abs(exact - np.asarray(mesh.nodes)).max()
    assert np.abs(lin - exact).max() < 0.02 * scale
    out = NodePositionCovariance(jac, np.diag(std**2))
    moved = out.radial_std() > 0.1 * out.radial_std().max()
    sample = np.sqrt(np.sum(np.std(exact - np.asarray(mesh.nodes), axis=0) ** 2, axis=1))
    linear = np.sqrt(np.sum(np.std(lin - np.asarray(mesh.nodes), axis=0) ** 2, axis=1))
    assert sample[moved] == pytest.approx(linear[moved], rel=0.03)  # R13.7: first-order covariance


def test_covariance_entry_point_matches_the_jacobian(setup):
    mesh, geo, jac = setup
    out = node_position_covariance(mesh, geo, ["skin_thickness"], [1e-8], dp=1e-5)
    assert out.jacobian.matrix[:, :, 0] == pytest.approx(jac.column("skin_thickness"), rel=1e-9, abs=1e-12)
    assert out.parameters == ("skin_thickness",)


def test_inputs_are_checked(setup):
    mesh, geo, _ = setup
    with pytest.raises(ValueError, match="at least one"):
        node_position_jacobian(mesh, geo, [])
    with pytest.raises(ValueError, match="distinct"):
        node_position_jacobian(mesh, geo, ["chord[0]", "chord[0]"])
    with pytest.raises(ValueError, match="positive"):
        node_position_jacobian(mesh, geo, ["chord[0]"], dp=0.0)
    with pytest.raises(ValueError, match="unknown"):
        node_position_jacobian(mesh, geo, ["span"])
    with pytest.raises(ValueError, match="variances"):
        node_position_covariance(mesh, geo, ["chord[0]"], [1.0, 2.0])
    with pytest.raises(ValueError, match="semi-definite"):
        node_position_covariance(mesh, geo, ["chord[0]", "twist[1]"], [[1.0, 2.0], [2.0, 1.0]])
