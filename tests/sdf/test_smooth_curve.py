"""Smooth plane curves with an analytic distance, gradient and Hessian (decision 0017, L4b)."""

import numpy as np
import pytest

from implicit_geometry_kernel.sdf import SmoothCurve, distance_hessian, intersect_fields, line_field

R = 0.5


def _circle(n=60, clockwise=False):
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    pts = np.c_[R * np.cos(th), R * np.sin(th)]
    return pts[::-1] if clockwise else pts


@pytest.mark.parametrize("clockwise", [False, True])
def test_a_circle_has_the_radius_curvature_and_an_outward_normal(clockwise):
    c = SmoothCurve(_circle(clockwise=clockwise), closed=True)
    assert c.length == pytest.approx(2.0 * np.pi * R, rel=1e-3)  # R4.12: spline through samples
    for s in np.linspace(0.0, c.length, 7, endpoint=False):
        assert c.curvature(s) == pytest.approx(-1.0 / R, rel=2e-3)  # R4.12: spline through samples
        x = c(s)
        assert c.normal(s) @ (x / np.linalg.norm(x)) == pytest.approx(1.0, abs=1e-6)
    assert c.distance((0.1, 0.0)).phi < 0.0 < c.distance((0.9, 0.0)).phi


@pytest.mark.parametrize("p", [(0.7, 0.1), (0.2, -0.1), (-0.3, 0.45)])
def test_distance_gradient_and_hessian_match_the_exact_circle(p):
    c = SmoothCurve(_circle(), closed=True)
    d = c.distance(p)
    r = float(np.hypot(*p))
    g = np.asarray(p) / r
    assert d.phi == pytest.approx(r - R, abs=1e-5)
    assert np.allclose(d.gradient, g, atol=2e-5)
    assert np.allclose(d.hessian, (np.eye(2) - np.outer(g, g)) / r, rtol=0, atol=5e-3 / r)  # R4.12: spline through samples


def test_hessian_is_the_derivative_of_the_analytic_gradient():
    c = SmoothCurve(_circle(24), closed=True)
    p, e = np.array([0.62, 0.31]), 1e-6
    fd = np.array([(c.distance(p + e * v).gradient - c.distance(p - e * v).gradient) / (2 * e) for v in np.eye(2)]).T
    assert np.allclose(fd, c.distance(p).hessian, atol=1e-6)


def test_distance_hessian_of_a_sphere():
    # Outward normal, the sphere bends away from it: k = -1/R; Hessian (I - n n^T) / (R + phi).
    n = np.array([0.0, 0.0, 1.0])
    h = distance_hessian(n, [-1.0 / R, -1.0 / R], [np.array([1.0, 0, 0]), np.array([0, 1.0, 0])], 0.2)
    assert np.allclose(h, np.diag([1.0, 1.0, 0.0]) / (R + 0.2))
    with pytest.raises(ValueError):
        distance_hessian(n, [1.0 / R], [np.array([1.0, 0, 0])], R)  # at the centre of curvature


def test_corners_split_the_curve_and_outside_a_corner_the_distance_is_to_the_corner():
    sq = SmoothCurve([[0, 0], [1, 0], [1, 1], [0, 1]], closed=True)
    assert np.allclose(sq.corners, [0.0, 1.0, 2.0, 3.0])
    assert sq.distance((2.0, 2.0)).phi == pytest.approx(np.sqrt(2.0))
    assert sq.distance((0.5, 0.4)).phi == pytest.approx(-0.4)
    assert np.allclose(sq(0.5), [0.5, 0.0])  # a straight side stays straight


def test_points_inserted_on_a_chord_do_not_bend_the_curve():
    th = np.linspace(0.0, np.pi, 15)
    arc = np.c_[np.cos(th), np.sin(th)]
    dense = np.vstack([arc[:6], 0.5 * (arc[5] + arc[6]), arc[6:]])  # a cut point on one chord
    a, b = SmoothCurve(arc), SmoothCurve(dense)
    assert b.length == pytest.approx(a.length)
    s = np.linspace(0.0, a.length, 41)
    assert np.allclose(a(s), b(s), atol=1e-12)


def test_leave_one_out_check_passes_dense_and_fails_sparse_curves():
    t = np.linspace(0.0, 1.0, 200)
    wave = np.c_[t, 0.05 * np.sin(6.0 * np.pi * t)]
    assert SmoothCurve(wave).sampling().ok
    sparse = SmoothCurve(wave[::16], corner_deg=90.0)
    assert len(sparse.corners) == 0
    report = sparse.sampling()
    assert not report.ok and report.worst[1] > report.tolerance
    assert SmoothCurve(_circle(), closed=True).sampling().ok


def test_two_fields_meet_by_newton():
    c = SmoothCurve(_circle(), closed=True)
    p, res = intersect_fields(c.field(), line_field((0.1, -1.0), (0.1, 1.0)), (0.1, 0.45))
    assert res < 1e-12
    assert p == pytest.approx([0.1, np.sqrt(R * R - 0.01)], abs=1e-5)
    with pytest.raises(ValueError):
        intersect_fields(line_field((0, 0), (1, 0)), line_field((0, 1), (1, 1)), (0.0, 0.5))


def test_an_extended_open_curve_continues_along_its_end_tangent():
    web = SmoothCurve([[0.0, 0.0], [0.0, 0.5], [0.0, 1.0]], extend=True)
    assert web.closest((0.2, 1.3)) == pytest.approx(1.3)
    assert web.distance((0.2, 1.3)).phi == pytest.approx(0.2)  # normal (t_y, -t_x) = +x
    plain = SmoothCurve([[0.0, 0.0], [0.0, 1.0]])
    assert plain.distance((0.0, 1.3)).phi == pytest.approx(0.3)  # to the end point


def test_bad_inputs():
    with pytest.raises(ValueError):
        SmoothCurve([[0.0, 0.0]])
    with pytest.raises(ValueError):
        SmoothCurve([[0.0, 0.0], [1.0, 0.0]], closed=True)


def test_arrays_in_arrays_out():
    c = SmoothCurve(_circle(), closed=True)
    s = np.linspace(0.0, c.length, 5, endpoint=False)
    assert c(s).shape == (5, 2) and c.tangent(s).shape == (5, 2) and c.normal(s).shape == (5, 2)
    assert c.curvature(s).shape == (5,)
    assert np.allclose(c(s)[2], c(float(s[2])))
    phi, grad, hess = c.distances(np.array([[0.7, 0.1], [0.2, -0.1]]))
    assert phi.shape == (2,) and grad.shape == (2, 2) and hess.shape == (2, 2, 2)
    assert phi[0] == pytest.approx(c.distance((0.7, 0.1)).phi)


def test_closest_point_across_the_seam_of_a_closed_curve():
    # The first vertex sits on a chord, so the spline's knots start past s = 0;
    # a point at the seam must still find its foot there, not at the first knot.
    pts = _circle(40)
    ring = np.vstack([0.5 * (pts[-1] + pts[0]), pts])
    c = SmoothCurve(ring, closed=True)
    p = 1.001 * c(0.0)
    assert abs(c.distance(p).phi) == pytest.approx(0.001 * R, rel=1e-4)  # R4.12: spline through 40 samples
