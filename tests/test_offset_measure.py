"""The measure of a layer offset from a curve or a surface, ``det(1 - q S)`` (R7.24, R11.21): one law, four users."""

import numpy as np
import pytest

from implicit_geometry_kernel._numeric import offset_measure, offset_moments
from implicit_geometry_kernel.integration import thin_wall_integrals


def test_a_circle_and_a_sphere_have_their_closed_forms():
    R, q = 2.0, 0.3
    # offset towards the centre of a circle: the circumference ratio (R - q) / R
    assert offset_measure(q, 1.0 / R) == pytest.approx((R - q) / R, rel=1e-15)
    # and of a sphere (2H = 2/R, K = 1/R^2): the area ratio ((R - q) / R)^2
    assert offset_measure(q, 2.0 / R, 1.0 / R**2) == pytest.approx(((R - q) / R) ** 2, rel=1e-15)
    assert offset_measure(0.0, 5.0, 7.0) == 1.0


def test_the_moments_are_the_integrals_of_the_measure():
    lo, hi, trace, det = -0.07, 0.11, 0.9, -0.4
    g, w = np.polynomial.legendre.leggauss(4)
    q = 0.5 * (hi + lo) + 0.5 * (hi - lo) * g
    got = offset_moments(lo, hi, trace, det, order=2)
    for k in range(3):
        assert got[k] == pytest.approx(0.5 * (hi - lo) * np.sum(w * q**k * offset_measure(q, trace, det)), rel=1e-13)
    assert len(offset_moments(lo, hi, trace)) == 1


def test_a_shell_of_a_sphere_and_an_annulus_have_their_volume_and_area():
    R, t = 2.0, 0.2
    volume = 4.0 * np.pi * R**2 * offset_moments(-t / 2, t / 2, 2.0 / R, 1.0 / R**2)[0]
    assert volume == pytest.approx(4.0 / 3.0 * np.pi * ((R + t / 2) ** 3 - (R - t / 2) ** 3), rel=1e-14)
    area = 2.0 * np.pi * R * offset_moments(-t / 2, t / 2, 1.0 / R)[0]
    assert area == pytest.approx(np.pi * ((R + t / 2) ** 2 - (R - t / 2) ** 2), rel=1e-14)


def test_it_broadcasts_over_nodes_and_layers():
    trace = np.array([0.0, 0.5, 1.0])
    got = offset_moments(np.array([[0.0], [0.1]]), np.array([[0.1], [0.2]]), trace, order=1)
    assert got[0].shape == (2, 3) and got[0][:, 0] == pytest.approx([0.1, 0.1], rel=1e-15)


def test_the_strip_integral_uses_it():
    """The ring's area by the strip integral is the annulus the measure gives, to the curve fit."""
    th = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)
    got = thin_wall_integrals(np.column_stack([np.cos(th), np.sin(th)]), 0.1, depth=0.05)
    assert got.area == pytest.approx(2.0 * np.pi * offset_moments(0.0, 0.1, 1.0)[0], rel=1e-6)
