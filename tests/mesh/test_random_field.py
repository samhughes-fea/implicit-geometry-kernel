"""Karhunen-Loeve expansion of correlated fields (R9.20, R9.25, plan RB13)."""

import numpy as np
import pytest
from scipy.optimize import brentq

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import KarhunenLoeve, karhunen_loeve, shell_karhunen_loeve, shell_mesh
from implicit_geometry_kernel.mesh.shell.random_field import KERNELS, node_areas


def _exponential_eigenvalues(a, ell, sigma, k):
    """Exact eigenvalues of sigma^2 exp(-|x - y| / ell) on [-a, a] (Ghanem and Spanos 1991, Section 2.3)."""
    c = 1.0 / ell
    out = []
    for i in range(k):
        lo, hi = i * np.pi / (2 * a) + 1e-12, (i + 1) * np.pi / (2 * a) - 1e-12
        f = (lambda w: c - w * np.tan(w * a)) if i % 2 == 0 else (lambda w: w + c * np.tan(w * a))
        w = brentq(f, lo, hi)
        out.append(2.0 * sigma**2 * c / (w * w + c * c))
    return np.array(out)


@pytest.mark.parametrize("n, tol", [(201, 1e-3), (801, 1e-4)])
def test_the_exponential_kernel_on_a_line_has_its_closed_form_eigenvalues(n, tol):
    x = np.linspace(-1.0, 1.0, n)
    w = np.full(n, x[1] - x[0])
    w[[0, -1]] *= 0.5
    kl = karhunen_loeve(x[:, None], w, sigma=0.3, length=0.5, kernel="exponential", modes=6)
    assert kl.eigenvalues == pytest.approx(_exponential_eigenvalues(1.0, 0.5, 0.3, 6), rel=tol)  # R9.20: Nystrom, O(h^2) at the kernel's kink


@pytest.fixture(scope="module")
def blade_mesh():
    st = [Station(0.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
          Station(3.0, 0.8, Airfoil.naca4("0018"), pitch_axis=0.3)]
    geo = BladeGeometry(st, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.01, shear_web_thickness=0.005,
                        pitch_axis=0.3, trailing_edge="pinch")
    return shell_mesh(geo, h=0.1)


def test_modes_are_orthonormal_in_area_and_keep_the_asked_share(blade_mesh):
    kl = shell_karhunen_loeve(blade_mesh, sigma=2e-4, length=0.5, energy=0.9)
    assert isinstance(kl, KarhunenLoeve)
    gram = kl.modes.T @ (kl.weights[:, None] * kl.modes)
    assert gram == pytest.approx(np.eye(len(kl.eigenvalues)), abs=1e-10)
    assert kl.variance_fraction >= 0.9
    assert np.all(np.diff(kl.eigenvalues) <= 0.0)
    assert np.all(kl.variance() <= kl.sigma**2 * (1.0 + 1e-9))
    ids, area = node_areas(blade_mesh)
    assert np.array_equal(kl.index, ids) and area.sum() == pytest.approx(kl.total_variance / kl.sigma**2)


def test_all_modes_rebuild_the_kernel_at_the_nodes(blade_mesh):
    from scipy.spatial.distance import cdist

    ids, w = node_areas(blade_mesh, surfaces=("web",))
    pts = np.asarray(blade_mesh.nodes)[ids]
    kl = karhunen_loeve(pts, w, sigma=1.5, length=0.4, kernel="matern52", modes=len(ids))
    want = 1.5**2 * KERNELS["matern52"](cdist(pts, pts) / 0.4)
    assert kl.covariance() == pytest.approx(want, abs=1e-10)


def test_samples_have_the_expansions_covariance(blade_mesh):
    kl = shell_karhunen_loeve(blade_mesh, sigma=1.0, length=1.0, modes=8)
    xi = np.random.default_rng(1).standard_normal((20000, 8))
    f = kl.sample(xi)
    assert f.shape == (20000, len(kl.index))
    assert np.cov(f.T) == pytest.approx(kl.covariance(), abs=0.05)  # R9.20: 20000 samples, 1/sqrt(n) spread
    assert kl.sample(np.zeros(8)) == pytest.approx(np.zeros(len(kl.index)))


def test_a_normal_offset_field_gives_rank_one_position_covariances(blade_mesh):
    kl = shell_karhunen_loeve(blade_mesh, sigma=1e-3, length=0.3, modes=5)
    n = np.zeros((len(kl.index), 3))
    n[:, 1] = 1.0
    cov = kl.offset_covariance(n)
    assert cov[:, 1, 1] == pytest.approx(kl.variance())
    assert np.abs(cov[:, 0]).max() == 0.0 and np.abs(cov[:, 2]).max() == 0.0


def test_bad_requests_are_refused(blade_mesh):
    x = np.linspace(0.0, 1.0, 5)[:, None]
    w = np.full(5, 0.25)
    with pytest.raises(ValueError, match="weight"):
        karhunen_loeve(x, -w, sigma=1.0, length=1.0)
    with pytest.raises(ValueError, match="kernel"):
        karhunen_loeve(x, w, sigma=1.0, length=1.0, kernel="gaussian")
    with pytest.raises(ValueError, match="energy"):
        karhunen_loeve(x, w, sigma=1.0, length=1.0, energy=1.5)
    with pytest.raises(ValueError, match="modes"):
        karhunen_loeve(x, w, sigma=1.0, length=1.0, modes=6)
    with pytest.raises(ValueError, match="coefficients"):
        karhunen_loeve(x, w, sigma=1.0, length=1.0, modes=2).sample(np.zeros(3))
    with pytest.raises(ValueError, match="no element"):
        shell_karhunen_loeve(blade_mesh, sigma=1.0, length=1.0, surfaces=("nothing",))
