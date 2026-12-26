"""Tolerance propagation through the section-property sensitivities (R7.22)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, resolve_system_type
from implicit_geometry_kernel.section.properties.green import (
    green_section_properties,
    section_property_sensitivity,
)
from implicit_geometry_kernel.section.properties.tolerance import (
    QUANTITIES,
    parameter_covariance,
    propagate_covariance,
    section_property_covariance,
    section_property_jacobian,
    tolerance_std,
)
from implicit_geometry_kernel.section.spec import SectionGeometry, SectionOptions, SectionSpec

AF = Airfoil.naca4("2418").to_sdf(chord=2.0, n=161, spacing="uniform")
LAYOUT = resolve_system_type("2D-F-LC-0R")
NAMES = ("skin_thickness", "spar_cap_thickness", "shear_web_thickness", "web_0_x", "web_1_x")
P0 = np.array([0.008, 0.03, 0.015, 0.5, 1.0])
# +-10 % on the thicknesses and +-5 mm on the web positions, read as 3 sigma
STD = tolerance_std([0.0008, 0.003, 0.0015, 0.005, 0.005])


def build(v):
    spec = SectionSpec.from_kwargs(
        LAYOUT, AF, skin_thickness=v[0], spar_cap_thickness=v[1], shear_web_thickness=v[2],
        twist_rad=0.1, web_offsets=(v[3], v[4]),
    )
    return SectionGeometry(spec, SectionOptions(outputs=())).execute().get_results().section


def _vector(props, labels):
    return np.array([props[k][q] for k in labels for q in QUANTITIES])


# --- linear algebra -------------------------------------------------------------


def test_tolerance_std_reads_a_band_as_k_sigma_or_uniform():
    assert tolerance_std(0.3) == pytest.approx(0.1)
    assert tolerance_std(0.3, k=2.0) == pytest.approx(0.15)
    assert tolerance_std([0.3, 0.6], "uniform") == pytest.approx(np.array([0.3, 0.6]) / np.sqrt(3.0))
    with pytest.raises(ValueError):
        tolerance_std(-1.0)
    with pytest.raises(ValueError):
        tolerance_std(1.0, "triangular")


def test_parameter_covariance_is_d_r_d_and_refuses_bad_correlations():
    r = np.array([[1.0, 0.5], [0.5, 1.0]])
    c = parameter_covariance([2.0, 3.0], r)
    assert np.allclose(c, [[4.0, 3.0], [3.0, 9.0]])
    assert np.allclose(parameter_covariance([2.0, 3.0]), np.diag([4.0, 9.0]))
    with pytest.raises(ValueError, match="unit diagonal"):
        parameter_covariance([1.0, 1.0], [[2.0, 0.0], [0.0, 1.0]])
    with pytest.raises(ValueError, match="semi-definite"):
        parameter_covariance([1.0, 1.0], [[1.0, 1.5], [1.5, 1.0]])
    with pytest.raises(ValueError, match="symmetric"):
        parameter_covariance([1.0, 1.0], [[1.0, 0.2], [0.1, 1.0]])


def test_propagate_covariance_matches_a_large_linear_sample():
    rng = np.random.default_rng(3)
    j = rng.standard_normal((4, 3))
    c = parameter_covariance([0.5, 1.0, 2.0], [[1.0, 0.3, 0.0], [0.3, 1.0, -0.4], [0.0, -0.4, 1.0]])
    out = propagate_covariance(j, c)
    assert np.allclose(out, j @ c @ j.T)
    x = rng.multivariate_normal(np.zeros(3), c, size=200_000)
    assert np.allclose(np.cov((x @ j.T).T), out, atol=0.02 * np.abs(out).max())  # R13.7: Monte Carlo, 200k samples
    assert np.allclose(propagate_covariance(j, [1.0, 2.0, 3.0]), j @ np.diag([1.0, 2.0, 3.0]) @ j.T)
    with pytest.raises(ValueError, match="columns"):
        propagate_covariance(j, np.eye(2))


# --- sections -------------------------------------------------------------------


@pytest.fixture(scope="module")
def cov():
    return section_property_covariance(build, P0, STD**2, names=NAMES)


def test_jacobian_columns_are_the_one_parameter_sensitivities(cov):
    jac = cov.jacobian
    assert jac.parameters == NAMES
    assert jac.quantities == QUANTITIES
    here, _ = green_section_properties(build(P0))
    assert set(jac.labels) == set(here)
    assert np.allclose(jac.values, _vector(here, jac.labels), rtol=1e-12, atol=1e-15)
    for j in (0, 3):

        def along(t, _j=j):
            v = P0.copy()
            v[_j] = t
            return build(v)

        d = section_property_sensitivity(along, P0[j])
        col = np.array([d[k][q] for k in jac.labels for q in QUANTITIES])
        assert np.allclose(jac.matrix[:, j], col, rtol=1e-9, atol=1e-12 * np.abs(col).max())


def test_covariance_is_j_sigma_jt_with_cross_label_terms(cov):
    jac = cov.jacobian
    assert np.allclose(cov.covariance, jac.matrix @ np.diag(STD**2) @ jac.matrix.T)
    lab = "spar_cap_suction_surface"
    g = jac.row(lab, "Ixx")
    assert cov.variance(lab, "Ixx") == pytest.approx(float(g @ np.diag(STD**2) @ g))
    assert cov.block(lab).shape == (6, 6)
    lo, hi = cov.band(lab, "area", k=2.0)
    assert hi - lo == pytest.approx(4.0 * cov.std(lab, "area"))
    # both caps grow with the one cap thickness: strongly correlated areas
    assert cov.correlation("spar_cap_suction_surface", "area", "spar_cap_pressure_surface", "area") > 0.9
    shares = cov.variance_shares(lab, "Ixx")
    assert sum(shares.values()) == pytest.approx(1.0)
    assert max(shares, key=lambda k: shares[k]) == "spar_cap_thickness"
    s = cov.summary()
    assert s[lab]["area"]["std"] == pytest.approx(cov.std(lab, "area"))
    with pytest.raises(KeyError):
        cov.std("no_such_label", "area")


def test_section_property_covariance_checks_its_inputs():
    with pytest.raises(ValueError, match="variances for"):
        section_property_covariance(build, P0, [1.0, 2.0])
    with pytest.raises(ValueError, match="by"):
        section_property_covariance(build, P0, np.eye(3))
    with pytest.raises(ValueError, match="names"):
        section_property_jacobian(build, P0, names=("a", "b"))


def test_first_order_covariance_meets_monte_carlo_on_common_samples(cov):
    """Monte Carlo of the green backend against the linearisation on the same samples.

    Using the same draws for both removes the sampling noise, so what is left is
    the error of the first-order model itself (R7.22).
    """
    jac = cov.jacobian
    rng = np.random.default_rng(0)
    draws = rng.standard_normal((16, P0.size)) * STD
    exact = np.array([_vector(green_section_properties(build(P0 + s))[0], jac.labels) for s in draws])
    lin = np.array([jac.linearised(P0 + s) for s in draws])
    ratio = exact.std(axis=0, ddof=1) / lin.std(axis=0, ddof=1)
    assert np.all(np.abs(ratio - 1.0) < 0.1), ratio
    # the first-order model takes nearly all of each quantity's spread
    resid = np.abs(exact - lin).max(axis=0) / np.abs(exact - jac.values).max(axis=0)
    assert resid.max() < 0.2, resid.max()
