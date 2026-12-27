"""Exact moments over smooth closed curves and the second-moment tensor (plan T3)."""

import numpy as np
import pytest

from implicit_geometry_kernel.integration.boundary.green import (
    ClosedSpline,
    SecondMomentTensor,
    exact_second_moments,
    raw_moments,
)
from implicit_geometry_kernel.integration.boundary.shoelace import section_properties_S
from implicit_geometry_kernel.integration import thin_wall_integrals

A, B = 0.5, 0.09


def _ellipse(n, cx=0.0, cy=0.0, angle=0.0):
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    c, s = np.cos(angle), np.sin(angle)
    x, y = A * np.cos(th), B * np.sin(th)
    return np.column_stack([c * x - s * y + cx, s * x + c * y + cy])


@pytest.mark.parametrize("n", [40, 80, 160])
def test_spline_moments_converge_at_fourth_order_and_beat_the_polygon(n):
    exact_ixx = np.pi * A * B**3 / 4.0
    smooth = exact_second_moments([_ellipse(n, 0.3, -0.1)])
    poly = exact_second_moments([_ellipse(n, 0.3, -0.1)], smooth=False)
    assert smooth.area == pytest.approx(np.pi * A * B, rel=6e-4 * (40 / n) ** 4)  # R7.10: fourth-order in n
    assert smooth.Ixx == pytest.approx(exact_ixx, rel=6e-4 * (40 / n) ** 4)  # R7.10: fourth-order in n
    assert abs(smooth.Ixx / exact_ixx - 1) < abs(poly.Ixx / exact_ixx - 1) / 100.0
    assert smooth.centroid == pytest.approx([0.3, -0.1], abs=1e-12)


def test_polygon_curve_reproduces_the_shoelace_values():
    pts = _ellipse(37, 0.2, 0.05)
    from implicit_geometry_kernel.geos.geom import Polygon

    from implicit_geometry_kernel.integration.boundary.green import PolygonCurve

    raw = raw_moments(PolygonCurve(pts))
    # section_properties_S gives area, centroid and second moments about the frame origin
    area, (cx, cy), ixx, iyy, ixy = section_properties_S(Polygon(pts))
    assert raw == pytest.approx([area, area * cx, area * cy, iyy, ixx, ixy], rel=1e-10)


def test_a_cubic_is_integrated_exactly():
    spline = ClosedSpline(_ellipse(12))
    raw = raw_moments(spline)
    # Dense trapezoid on the same spline: exact moments agree to quadrature error.
    n = spline.segments()
    u = np.linspace(0.0, 1.0, 4001)
    acc = 0.0
    for k in range(n):
        p = spline.evaluate(np.full(u.size, k), u)
        dp = spline.evaluate(np.full(u.size, k), u, 1)
        f = p[:, 0] ** 3 / 3.0 * dp[:, 1]
        # Written out: np.trapezoid is numpy 2 only and the package allows numpy 1.22 (#181).
        acc += float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(u)))
    assert raw[3] == pytest.approx(acc, rel=1e-7)


def test_principal_axes_of_a_rotated_ellipse():
    t = exact_second_moments([_ellipse(200, angle=0.4)])
    assert t.principal == pytest.approx([np.pi * A * B**3 / 4.0, np.pi * A**3 * B / 4.0], rel=1e-6)
    assert t.angle == pytest.approx(0.4 - np.pi / 2.0, abs=1e-6)
    back = t.rotated(0.4)
    assert back.Ixy == pytest.approx(0.0, abs=1e-10)
    assert np.trace(back.matrix) == pytest.approx(np.trace(t.matrix))


def test_holes_subtract():
    th = np.linspace(0.0, 2.0 * np.pi, 100, endpoint=False)
    outer = np.column_stack([np.cos(th), np.sin(th)])
    hole = np.column_stack([0.5 * np.cos(th), -0.5 * np.sin(th)])
    t = exact_second_moments([outer, hole])
    assert t.area == pytest.approx(0.75 * np.pi, rel=1e-6)
    assert t.Ixx == pytest.approx(np.pi / 4.0 * (1 - 0.5**4), rel=1e-6)


def test_thin_ring_tensors_and_bredt():
    th = np.linspace(0.0, 2.0 * np.pi, 100, endpoint=False)
    tw = thin_wall_integrals(np.column_stack([np.cos(th), np.sin(th)]), 0.01)
    # A ring of radius 1 and wall 0.01: pi R^3 t + pi R t^3 / 4 about a diameter, the
    # wall's own bending included (R7.24), which thin_wall_tensors left out.
    assert tw.ixx == pytest.approx(np.pi * 0.01 + np.pi * 0.01**3 / 4.0, rel=1e-5)
    assert tw.enclosed_area == pytest.approx(np.pi, rel=1e-6)
    assert tw.bredt == pytest.approx(2.0 * np.pi * 0.01, rel=1e-6)


def test_tensor_round_trips_through_property_names():
    t = exact_second_moments([_ellipse(64, 0.1, 0.2, 0.3)])
    again = SecondMomentTensor.from_properties(t.as_properties())
    assert again.matrix == pytest.approx(t.matrix)
    with pytest.raises(ValueError):
        SecondMomentTensor.from_raw([0, 0, 0, 0, 0, 0])
    with pytest.raises(ValueError):
        ClosedSpline([[0, 0], [1, 0]])


def test_corners_stay_corners_and_keep_fourth_order():
    # half disc of radius 1 on y >= 0: two right-angle corners on the x axis
    th = np.linspace(0.0, np.pi, 41)
    pts = np.column_stack([np.cos(th), np.sin(th)])
    spline = ClosedSpline(pts)
    assert len(spline.curve.corners) == 2
    exact_area, exact_cy, exact_ixx_origin = np.pi / 2, 4.0 / (3.0 * np.pi), np.pi / 8
    smooth = exact_second_moments([pts])
    poly = exact_second_moments([pts], smooth=False)
    assert abs(smooth.area - exact_area) / exact_area < 1e-6
    assert abs(poly.area - exact_area) / exact_area > 1e-3
    assert smooth.centroid == pytest.approx([0.0, exact_cy], abs=1e-6)
    assert smooth.Ixx + smooth.area * smooth.centroid[1] ** 2 == pytest.approx(exact_ixx_origin, rel=1e-5)
    # without corner splitting a periodic spline overshoots round the corners
    rounded = exact_second_moments([pts], corner_deg=180.0)
    assert abs(rounded.area - exact_area) > 100 * abs(smooth.area - exact_area)
