"""The kernel's one shoelace routine (R7.1 to R7.5) and the callers that share it."""

import numpy as np
import pytest

from implicit_geometry_kernel.geos import signed_area
from implicit_geometry_kernel.integration import BOUNDARY_POLYGON_SUMS, boundary_polygon_centroid, boundary_polygon_sums, ring_sums_S
from implicit_geometry_kernel.integration.boundary.green import PolygonCurve, raw_moments

RECT = np.array([[1.0, 2.0], [4.0, 2.0], [4.0, 4.0], [1.0, 4.0]])  # 3 by 2, anticlockwise


def test_a_rectangle_has_its_closed_forms():
    got = dict(zip(BOUNDARY_POLYGON_SUMS, boundary_polygon_sums(RECT)))
    assert got["area"] == pytest.approx(6.0, rel=1e-15)
    assert got["x"] == pytest.approx(6.0 * 2.5, rel=1e-15) and got["y"] == pytest.approx(6.0 * 3.0, rel=1e-15)
    assert got["xx"] == pytest.approx(2.0 * (4.0**3 - 1.0**3) / 3.0, rel=1e-15)
    assert got["yy"] == pytest.approx(3.0 * (4.0**3 - 2.0**3) / 3.0, rel=1e-15)
    assert got["xy"] == pytest.approx((4.0**2 - 1.0**2) / 2.0 * (4.0**2 - 2.0**2) / 2.0, rel=1e-15)


def test_orientation_signs_the_sums_and_a_repeated_first_vertex_adds_nothing():
    assert boundary_polygon_sums(RECT[::-1]) == pytest.approx(-boundary_polygon_sums(RECT), rel=1e-15)
    assert np.array_equal(boundary_polygon_sums(np.vstack([RECT, RECT[:1]])), boundary_polygon_sums(RECT))
    assert not boundary_polygon_sums(RECT[:2]).any()
    with pytest.raises(ValueError, match="ring vertices"):
        boundary_polygon_sums(np.zeros((4, 3)))


def test_a_batch_is_each_ring_on_its_own():
    rng = np.random.default_rng(7)
    rings = rng.normal(size=(5, 6, 2))
    got = boundary_polygon_sums(rings)
    assert got.shape == (5, 6)
    for one, ring in zip(got, rings):
        assert np.array_equal(one, boundary_polygon_sums(ring))


def test_the_area_is_the_orientation_primitive_and_the_curve_integral_agrees():
    rng = np.random.default_rng(11)
    th = np.sort(rng.uniform(0.0, 2.0 * np.pi, 17))
    ring = np.column_stack([np.cos(th), 0.4 * np.sin(th)]) * rng.uniform(0.5, 1.5, 17)[:, None] + [0.3, -0.2]
    sums = boundary_polygon_sums(ring)
    assert sums[0] == pytest.approx(signed_area(ring), rel=1e-14)
    assert sums == pytest.approx(raw_moments(PolygonCurve(ring.tolist())), rel=1e-12)
    raw = ring_sums_S(ring)  # the section-frame sums are the same six, before their divisors
    assert raw == pytest.approx((2 * sums[0], 6 * sums[1], 6 * sums[2], 12 * sums[4], 12 * sums[3], 24 * sums[5]),
                                rel=1e-15)


def test_centroid_of_a_ring_and_of_a_ring_without_area():
    assert boundary_polygon_centroid(RECT) == pytest.approx([2.5, 3.0], rel=1e-15)
    assert boundary_polygon_centroid(RECT[::-1]) == pytest.approx([2.5, 3.0], rel=1e-15)
    line = np.array([[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]])
    assert boundary_polygon_centroid(line) == pytest.approx([1.0, 1.0], rel=1e-15)


def test_the_two_methods_are_named_and_the_area_method_does_not_call_the_boundary_one():
    import inspect

    from implicit_geometry_kernel.integration import INTEGRATION_METHODS
    from implicit_geometry_kernel.integration.area import moments
    from implicit_geometry_kernel.section.properties.backend import BACKEND_METHOD

    assert INTEGRATION_METHODS == ("boundary", "area")
    assert set(BACKEND_METHOD.values()) == set(INTEGRATION_METHODS)
    assert BACKEND_METHOD["quadtree"] == BACKEND_METHOD["grid"] == "area"
    # area integration keeps its own cut-leaf sums, so that each method can check the other
    assert "boundary_polygon_sums" not in inspect.getsource(moments)
    square = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]) + 0.25
    assert moments._polygon_moments(square) == pytest.approx(tuple(boundary_polygon_sums(square)), rel=1e-14)
