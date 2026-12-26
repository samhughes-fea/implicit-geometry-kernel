"""Closed forms for exported geometric quantities that had no check of their own (plan row LT2, #482).

Each test builds the smallest input whose answer is known exactly and compares the
public function with it. V1, Section 3.11, lists them with the measured error.
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import chord_fraction_from_pitch, chord_point, oml_area
from implicit_geometry_kernel.mesh import axis_directions, mesh_quality
from implicit_geometry_kernel.sdf import sdf_oriented_box, sdf_rounded_box
from implicit_geometry_kernel.structure import pchip_slopes

CHORD, PITCH = 2.0, 0.3


def _prism(airfoil, *, twist=0.0, n_airfoil_points=161, offset=None):
    stations = [Station(0.0, CHORD, airfoil, twist=twist, pitch_axis=PITCH),
                Station(4.0, CHORD, airfoil, twist=twist, pitch_axis=PITCH)]
    return BladeGeometry(stations, "0A-LC-0R", 0.01, pitch_axis=PITCH, n_airfoil_points=n_airfoil_points,
                         offset=offset)


# ------------------------------------------------------------------ oml_area
def test_oml_area_of_an_ellipse_converges_at_second_order_to_the_closed_form():
    tau = 0.4
    exact = np.pi * CHORD * CHORD * tau / 4.0  # pi a b with a = c / 2, b = tau c / 2
    errors = []
    for n in (161, 321, 641):
        got = oml_area(_prism(Airfoil.ellipse(tau, n=161), n_airfoil_points=n), 2.0)
        errors.append(exact - got.area)
        # The ellipse is centred at mid-chord, on the chord line; B has y along the chord.
        np.testing.assert_allclose(got.centroid, [0.0, (0.5 - PITCH) * CHORD], rtol=0, atol=1e-6 * CHORD)
    # An inscribed polygon's deficit is positive and falls as n^-2 (R7.8).
    assert all(e > 0 for e in errors)
    ratios = [errors[i] / errors[i + 1] for i in range(2)]
    assert all(3.6 < r < 4.4 for r in ratios), ratios
    assert errors[-1] < 1e-5 * exact  # R7.8: n^-2 deficit at 641 points per surface


# ------------------------------------------------------- chord_point and pitch
@pytest.mark.parametrize("twist", [0.0, 10.0, -35.0])
def test_chord_point_lies_on_the_twisted_chord_line(twist):
    geo = _prism(Airfoil.naca4("0012"), twist=twist)
    for fraction in (0.0, PITCH, 0.5, 1.0):
        p = chord_point(geo, 1.5, fraction)
        # Distance from the pitch axis along the chord, and the chord line turned by the twist.
        d = (fraction - PITCH) * CHORD
        assert np.hypot(p[0], p[1]) == pytest.approx(abs(d), abs=1e-12)
        if d:
            # R1.12: a positive twist turns the chord nose up, which in B moves the
            # leading edge toward +x.
            angle = np.degrees(np.arctan2(-p[0], p[1])) if d > 0 else np.degrees(np.arctan2(p[0], -p[1]))
            assert angle == pytest.approx(twist, abs=1e-9)
        assert p[2] == pytest.approx(1.5, abs=1e-15)


def test_chord_fraction_from_pitch_is_the_inverse_of_placing_on_the_chord():
    for x in (-0.6, 0.0, 0.5, 1.4):
        f = chord_fraction_from_pitch(x, CHORD, PITCH)
        assert f == pytest.approx(PITCH + x / CHORD, abs=1e-15)


# ------------------------------------------------------------ axis_directions
def test_axis_directions_straight_and_swept():
    assert np.array_equal(axis_directions(_prism(Airfoil.naca4("0012")), [0.5, 3.0]),
                          np.tile([0.0, 0.0, 1.0], (2, 1)))
    a = 0.1  # the reference axis leans by a per metre of span
    swept = _prism(Airfoil.naca4("0012"), offset=([0.0, 4.0], [[0.0, 0.0], [4.0 * a, 0.0]]))
    d3 = axis_directions(swept, [0.5, 2.0, 3.5])
    lean = np.array([a, 0.0, 1.0]) / np.hypot(a, 1.0)
    np.testing.assert_allclose(np.abs(d3), np.tile(np.abs(lean), (3, 1)), rtol=0, atol=1e-12)
    assert np.all(d3[:, 2] > 0)


# --------------------------------------------------------------- box fields
def test_oriented_and_rounded_box_distances():
    # Rotated by 90 degrees the box's half-width lies along y.
    d = sdf_oriented_box(np.array([3.0, 0.0, 0.0]), np.array([0.0, 0.0, 2.0]), half_w=1.0, half_h=0.5,
                         angle=np.pi / 2)
    np.testing.assert_allclose(d, [2.5, -0.5, 1.0], rtol=0, atol=1e-15)
    # Rounded box: outside a corner the distance is to the corner circle's centre minus r.
    r = 0.1
    d = sdf_rounded_box(np.array([2.0, 0.0, 1.5]), np.array([1.5, 0.0, 0.0]), half_w=1.0, half_h=0.5, r=r)
    np.testing.assert_allclose(d, [np.hypot(1.1, 1.1) - r, -0.5, 0.5], rtol=0, atol=1e-15)


# ---------------------------------------------------------------- pchip_slopes
def test_pchip_slopes_are_the_fritsch_carlson_formulas():
    z = np.array([0.0, 1.0, 3.0, 4.0])
    v = np.array([0.0, 1.0, 2.0, 2.0])
    h, d = np.diff(z), np.diff(v) / np.diff(z)
    m = pchip_slopes(z, v)
    # Interior: the weighted harmonic mean (2h1 + h0, h1 + 2h0) of the secants; zero at a plateau.
    w1, w2 = 2 * h[1] + h[0], h[1] + 2 * h[0]
    assert m[1] == pytest.approx((w1 + w2) / (w1 / d[0] + w2 / d[1]), abs=1e-15)
    assert m[2] == 0.0
    # Ends: the one-sided three-point estimate, here inside the monotone limits.
    assert m[0] == pytest.approx(((2 * h[0] + h[1]) * d[0] - h[0] * d[1]) / (h[0] + h[1]), abs=1e-15)
    assert m[3] == 0.0  # the end bay is flat
    np.testing.assert_allclose(pchip_slopes(z[:2], v[:2]), [d[0], d[0]], rtol=0, atol=1e-15)


# ---------------------------------------------------------------- mesh_quality
def test_mesh_quality_of_a_parallelogram_and_a_trapezoid():
    theta = np.radians(60.0)
    par = np.array([[0, 0, 0], [2, 0, 0], [2 + np.cos(theta), np.sin(theta), 0], [np.cos(theta), np.sin(theta), 0]])
    trap = np.array([[0, 0, 0], [2, 0, 0], [1.5, 1, 0], [0.5, 1, 0]], float) + [5.0, 0.0, 0.0]
    nodes = np.vstack([par, trap])
    q = {r.partition: r for r in mesh_quality(nodes, [[0, 1, 2, 3], [4, 5, 6, 7]], ["par", "trap"])}
    p, t = q["par"], q["trap"]
    # Parallelogram: sides 2 and 1, corners 60 and 120 degrees, constant Jacobian.
    assert (p.aspect_max, p.jacobian_min, p.inverted) == (pytest.approx(2.0), pytest.approx(1.0), 0)
    assert (p.angle_min, p.angle_max) == (pytest.approx(60.0), pytest.approx(120.0))
    assert p.scaled_jacobian_min == pytest.approx(np.sin(theta), abs=1e-12)
    # Trapezoid, bases 2 and 1, height 1: corner Jacobians 2, 2, 1, 1 (ratio 1/2),
    # base angles arctan 2, shortest edge 1.
    assert t.aspect_max == pytest.approx(2.0)
    assert t.jacobian_min == pytest.approx(0.5, abs=1e-12)
    assert t.angle_min == pytest.approx(np.degrees(np.arctan(2.0)), abs=1e-9)
    assert t.angle_max == pytest.approx(180.0 - np.degrees(np.arctan(2.0)), abs=1e-9)
    assert t.scaled_jacobian_min == pytest.approx(np.sin(np.arctan(2.0)), abs=1e-12)
