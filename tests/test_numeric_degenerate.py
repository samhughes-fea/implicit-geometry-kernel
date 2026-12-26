"""Exact degenerate cases of small geometric divisions (decision 0048, plan RB7)."""

import numpy as np
import pytest

from implicit_geometry_kernel._numeric import segment_param, unit_rows
from implicit_geometry_kernel.sdf.kernels.csg import smooth_intersect, smooth_union
from implicit_geometry_kernel.sdf.kernels.primitives import sdf_segment


def test_segment_param_is_zero_on_a_zero_length_segment_and_clamped_elsewhere():
    t = segment_param(np.array([3.0, -1.0, 0.5, 2.0]), np.array([0.0, 1.0, 1.0, 1.0]))
    assert t.tolist() == [0.0, 0.0, 0.5, 1.0]
    raw = segment_param(np.array([2.0, 5.0]), np.array([1.0, 0.0]), clamp=False)
    assert raw.tolist() == [2.0, 0.0]


def test_segment_param_broadcasts_points_against_segments():
    num = np.ones((3, 2))
    assert segment_param(num, np.array([2.0, 0.0])).tolist() == [[0.5, 0.0]] * 3


def test_tiny_segments_are_divided_exactly_not_floored():
    # an epsilon guard of 1e-30 would have clamped this to 1 only by accident of scale
    assert segment_param(1e-41, 2e-41).item() == 0.5


def test_unit_rows_names_the_zero_vector():
    assert np.allclose(unit_rows([[3.0, 4.0]]), [[0.6, 0.8]])
    with pytest.raises(ValueError, match="zero-length edge at index \\(1,\\)"):
        unit_rows([[1.0, 0.0], [0.0, 0.0]], what="edge")


def test_distance_to_a_point_segment_is_the_distance_to_the_point():
    d = sdf_segment(np.array([3.0]), np.array([4.0]), 0.0, 0.0, 0.0, 0.0)
    assert float(np.asarray(d).ravel()[0]) == 5.0


def test_zero_blend_radius_is_the_sharp_operation():
    a, b = np.array([1.0, -2.0, 0.5]), np.array([0.0, 3.0, 0.5])
    assert smooth_union(a, b, k=0.0)(None, None).tolist() == np.minimum(a, b).tolist()
    assert smooth_intersect(a, b, k=0.0)(None, None).tolist() == np.maximum(a, b).tolist()


def test_symmetric_cap_pad_ends_where_the_allowance_between_samples_falls_to_the_heights():
    """SG-051: the pad's end was the nearest infeasible sample, so it moved in steps along a taper."""
    from implicit_geometry_kernel.section.assembly.cap_feasibility import _symmetric_extent_about_center

    xs = np.linspace(0.0, 1.0, 11)
    allowed = np.full(11, 1.0)
    allowed[7] = 0.0  # infeasible at x = 0.7, distance 0.2 from the centre 0.5
    lo, hi = _symmetric_extent_about_center(xs_q=xs, allowed=allowed, caps_sum_q=0.5,
                                            x_lo=0.0, x_hi=1.0, center_x=0.5)
    # the allowance falls from 1 at 0.6 to 0 at 0.7: it is the heights' 0.5 half-way
    assert abs(hi - 0.65) <= 4 * np.spacing(0.65)
    assert abs((lo + hi) / 2 - 0.5) <= np.spacing(0.5)

    # no cavity at the sample: the pad ends at the last one with room
    allowed[7] = -np.inf
    lo, hi = _symmetric_extent_about_center(xs_q=xs, allowed=allowed, caps_sum_q=0.5,
                                            x_lo=0.0, x_hi=1.0, center_x=0.5)
    assert abs(hi - xs[6]) <= 4 * np.spacing(xs[6])

    # a linear allowance: the end follows the heights exactly, whatever the samples
    for caps in np.linspace(0.05, 0.45, 41):
        lo, hi = _symmetric_extent_about_center(xs_q=xs, allowed=1.0 - xs, caps_sum_q=caps,
                                                x_lo=0.0, x_hi=1.0, center_x=0.5)
        assert abs(hi - (1.0 - max(caps, 0.0))) <= 8 * np.spacing(1.0)


def test_a_cap_pad_ends_at_once_where_the_infeasible_sample_is_a_rounding_step_from_its_centre():
    """SG-049: the half-width was taken down by its own last digit, about 1e15 steps."""
    from implicit_geometry_kernel.section.assembly.cap_feasibility import _symmetric_extent_about_center

    c = 1.947662994435163
    xs = np.array([c - 0.1, np.nextafter(c, 2.0 * c), c + 0.1])
    lo, hi = _symmetric_extent_about_center(xs_q=xs, allowed=np.array([1.0, 0.0, 1.0]), caps_sum_q=0.5,
                                            x_lo=c - 0.08, x_hi=c + 0.08, center_x=c)
    assert lo == hi == c  # no room at the centre: the caller runs the pad out


def test_parse_number_reads_numbers_and_only_numbers():
    from implicit_geometry_kernel._numeric import parse_number

    assert [parse_number(t) for t in ("1.5", "-2e-3", ".5", "3.", "+7")] == [1.5, -0.002, 0.5, 3.0, 7.0]
    assert [parse_number(t) for t in ("NACA", "nan", "inf", "1,", "", "0x10")] == [None] * 6
