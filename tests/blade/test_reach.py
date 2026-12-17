"""Global reach of an offset: medial radii of an oriented sample (R11.22, plan RB9)."""

import numpy as np
import pytest

from implicit_geometry_kernel.blade import MedialRadii, medial_radii

R_MAX = 100.0


def _brute(points, normals):
    """min over q of |q - p|^2 / (2 (q - p).n) with (q - p).n > 0, by every pair."""
    d = points[None, :, :] - points[:, None, :]
    dn = np.einsum("ijk,ik->ij", d, normals)
    dd = np.einsum("ijk,ijk->ij", d, d)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(dn > 0.0, dd / (2.0 * dn), np.inf)
    r = r.min(axis=1)
    return np.where(r < R_MAX, r, np.inf)


def _wavy_tube(n_t=60, n_z=12):
    """A closed wavy tube: no symmetry, so no ties between samples."""
    t = np.linspace(0.0, 2.0 * np.pi, n_t, endpoint=False)
    z = np.linspace(0.0, 1.0, n_z)
    tt, zz = np.meshgrid(t, z, indexing="ij")
    r = 0.3 + 0.05 * np.sin(3.0 * tt + 2.0 * zz) + 0.1 * zz
    x = np.stack([r * np.cos(tt), 0.6 * r * np.sin(tt), zz], -1).reshape(-1, 3)
    # outward normal of the level set |(x, y / 0.6)| = r(t, z) by the sample's own neighbours
    eps = 1e-6
    def pos(a, b):
        rr = 0.3 + 0.05 * np.sin(3.0 * a + 2.0 * b) + 0.1 * b
        return np.stack([rr * np.cos(a), 0.6 * rr * np.sin(a), b], -1)
    xt = (pos(tt + eps, zz) - pos(tt - eps, zz)) / (2 * eps)
    xz = (pos(tt, zz + eps) - pos(tt, zz - eps)) / (2 * eps)
    nrm = np.cross(xt, xz).reshape(-1, 3)
    return x, nrm / np.linalg.norm(nrm, axis=1, keepdims=True)


def test_a_circle_has_its_radius_inside_and_no_bound_outside():
    th = np.linspace(0.0, 2.0 * np.pi, 200, endpoint=False)
    p = 0.5 * np.c_[np.cos(th), np.sin(th)]
    m = medial_radii(p, p / 0.5)
    np.testing.assert_allclose(m.minus, 0.5, rtol=1e-12)
    assert np.all(np.isinf(m.plus)) and np.all(m.partner_plus == -1)
    assert m.reach == pytest.approx(0.5, rel=1e-12)


def test_two_plates_are_bounded_by_half_the_gap_and_name_the_other_plate():
    x = np.linspace(0.0, 1.0, 101)
    pts = np.r_[np.c_[x, np.zeros_like(x)], np.c_[x, np.full_like(x, 0.02)]]
    nrm = np.r_[np.tile([0.0, 1.0], (101, 1)), np.tile([0.0, -1.0], (101, 1))]
    m = medial_radii(pts, nrm, index=np.arange(1000, 1202))
    np.testing.assert_allclose(m.plus, 0.01, rtol=1e-12)
    assert np.all(m.partner_plus[:101] >= 101) and np.all(m.partner_plus[101:] < 101)
    assert np.all(np.isinf(m.minus))
    m.check_offset(0.0099)
    with pytest.raises(ValueError, match=r"sample 10\d\d .*bounded by sample 1\d\d\d"):
        m.check_offset(0.0101)
    assert not m.offset_ok(0.0101).any() and m.offset_ok(-5.0).all()


def test_radii_are_the_minimum_over_every_sample():
    """The shrinking ball stops at the exact minimum over the sample, for any neighbour count."""
    x, n = _wavy_tube()
    ref_minus, ref_plus = _brute(x, -n), _brute(x, n)
    for k in (1, 4, 16):
        m = medial_radii(x, n, neighbours=k, r_max=R_MAX)
        np.testing.assert_allclose(m.minus, ref_minus, rtol=1e-12)  # same minimum; r(q) to round-off
        np.testing.assert_allclose(m.plus, ref_plus, rtol=1e-12)
    rq = lambda p, q, nv: float((q - p) @ (q - p) / (2.0 * ((q - p) @ nv)))  # noqa: E731
    i = int(np.argmin(m.minus))
    assert rq(x[i], x[m.partner_minus[i]], -n[i]) == pytest.approx(m.minus[i], rel=1e-14)


def test_curvature_caps_each_side_by_its_focal_distance():
    th = np.linspace(0.0, 2.0 * np.pi, 12, endpoint=False)  # coarse: the sample alone overestimates nothing here
    p = np.c_[np.cos(th), np.sin(th)]
    k = np.full(12, -1.0 / 0.8)  # bends away from the outward normal with radius 0.8
    m = medial_radii(p, p, k1=k)
    np.testing.assert_allclose(m.minus, 0.8)
    assert np.all(m.partner_minus == -1) and np.all(np.isinf(m.focal_plus))
    m = medial_radii(p, p, k1=-k)  # towards the normal: caps the outside instead
    np.testing.assert_allclose(m.plus, 0.8)
    np.testing.assert_allclose(m.minus, 1.0)


def test_bad_inputs_are_refused_and_an_empty_sample_has_no_bound():
    with pytest.raises(ValueError, match="unit vectors"):
        medial_radii(np.zeros((2, 3)), np.ones((2, 3)))
    with pytest.raises(ValueError, match="must both be"):
        medial_radii(np.zeros((2, 3)), np.ones((3, 3)))
    with pytest.raises(ValueError, match="r_max"):
        medial_radii(np.zeros((2, 3)), np.tile([0.0, 0.0, 1.0], (2, 1)), r_max=np.inf)
    m = medial_radii(np.empty((0, 3)), np.empty((0, 3)))
    assert isinstance(m, MedialRadii) and len(m) == 0 and m.reach == np.inf
