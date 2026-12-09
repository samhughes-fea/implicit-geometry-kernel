"""CF-005: B is right-handed, and the swapped order carries pseudo-vectors with a sign change.

Moments taken with the right-handed cross product in the swapped order ``(x, y, z)``
and in B ``(X, Y, Z)`` from the same forces at the same points differ by ``-P3``
(R1.28); points and forces differ by ``P3`` (R1.27). The twist rotation of (R1.4),
measured right-handed in each order, is ``-theta`` about ``Z_B`` and ``+theta`` about
``z``, as the pseudo-vector map says.
"""

import numpy as np
import pytest

from implicit_geometry_kernel.frames import (
    SWAPPED_TO_B_PSEUDO,
    SWAPPED_TO_B_VECTOR,
    SWAPPED_TO_B_WRENCH,
    rotate_S_to_B,
    transform_vectors_B_to_swapped,
    transform_vectors_swapped_to_B,
)


def _moment(points, forces):
    return np.cross(points, forces).sum(axis=0)


def test_moments_change_sign_under_the_swap():
    rng = np.random.default_rng(5)
    r_sw = rng.normal(size=(40, 3))
    f_sw = rng.normal(size=(40, 3))
    m_sw = _moment(r_sw, f_sw)
    r_b = transform_vectors_swapped_to_B(r_sw)
    f_b = transform_vectors_swapped_to_B(f_sw)
    m_b = _moment(r_b, f_b)  # right-handed in B components (R1.15)
    np.testing.assert_allclose(m_b, transform_vectors_swapped_to_B(m_sw, pseudo=True), atol=1e-12)
    np.testing.assert_allclose(m_b, SWAPPED_TO_B_PSEUDO @ m_sw, atol=1e-12)
    np.testing.assert_allclose(r_b, r_sw @ SWAPPED_TO_B_VECTOR.T, atol=0.0)


def test_in_plane_moments_follow_R1_15():
    rng = np.random.default_rng(6)
    pts_b = rng.normal(size=(30, 2))
    fz = rng.normal(size=30)
    r_b = np.column_stack([pts_b, np.zeros(30)])
    f_b = np.column_stack([np.zeros((30, 2)), fz])
    m = _moment(r_b, f_b)
    assert m[0] == pytest.approx(float((pts_b[:, 1] * fz).sum()), abs=1e-12)
    assert m[1] == pytest.approx(float((-pts_b[:, 0] * fz).sum()), abs=1e-12)


def _right_handed_angle(before, after):
    """Rotation angle (radians) about the third axis, right-handed in the (first, second) plane."""
    cross = before[:, 0] * after[:, 1] - before[:, 1] * after[:, 0]
    dot = (before * after).sum(axis=1)
    return float(np.arctan2(cross.sum(), dot.sum()))


@pytest.mark.parametrize("theta_deg", [-60.0, -12.0, 7.5, 20.0, 45.0])
def test_twist_is_minus_theta_about_ZB_and_plus_theta_about_z(theta_deg):
    rng = np.random.default_rng(7)
    pts_s = rng.normal(size=(20, 2))
    theta = np.radians(theta_deg)
    pts_b = rotate_S_to_B(pts_s, theta)
    assert _right_handed_angle(pts_s, pts_b) == pytest.approx(-theta, abs=1e-12)
    swap = pts_s[:, ::-1], pts_b[:, ::-1]
    assert _right_handed_angle(*swap) == pytest.approx(theta, abs=1e-12)
    w_b = transform_vectors_swapped_to_B([0.0, 0.0, theta], pseudo=True)
    assert w_b[2] == pytest.approx(-theta, abs=0.0)


@pytest.mark.parametrize("pseudo", [False, True])
def test_maps_are_their_own_inverse(pseudo):
    v = np.arange(12.0).reshape(4, 3)
    back = transform_vectors_B_to_swapped(transform_vectors_swapped_to_B(v, pseudo=pseudo), pseudo=pseudo)
    np.testing.assert_array_equal(back, v)


def test_wrench_block():
    w = np.arange(6.0)
    got = SWAPPED_TO_B_WRENCH @ w
    np.testing.assert_array_equal(got[:3], transform_vectors_swapped_to_B(w[:3]))
    np.testing.assert_array_equal(got[3:], transform_vectors_swapped_to_B(w[3:], pseudo=True))
    with pytest.raises(ValueError):
        transform_vectors_swapped_to_B(np.zeros((2, 2)))
