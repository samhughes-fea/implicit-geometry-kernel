"""Rates of labelled regions from the field alone, by Hadamard (decision 0056, R4.36, plan row LV5)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.sdf import Box, Circle, LabelRates, label_rates
from implicit_geometry_kernel.sdf.nodes.tagged import PriorityUnionNode, TagNode

H = 1e-4


def _two_boxes(p):
    """Boxes ``[-1, p]`` and ``[p, 1]`` of height 1: the shared face moves with ``p``."""
    left = TagNode(Box((p - 1.0) / 2.0, 0.0, (p + 1.0) / 2.0, 0.5), 1)
    right = TagNode(Box((p + 1.0) / 2.0, 0.0, (1.0 - p) / 2.0, 0.5), 2)
    return PriorityUnionNode((left, right), (1, 2))


def _disc_in_disc(r):
    """A disc of radius ``r`` (id 1) inside a fixed unit disc (id 2), both centred at ``(0.1, 0)``."""
    return PriorityUnionNode((TagNode(Circle(0.1, 0.0, r), 1), TagNode(Circle(0.1, 0.0, 1.0), 2)), (2, 1))


def test_a_growing_disc_converges_at_second_order():
    r = 0.5
    errors = []
    for n in (100, 200, 400):
        rates = label_rates(_disc_in_disc(r), _disc_in_disc(r + H), _disc_in_disc(r - H), H,
                            (-1.3, 1.3, -1.3, 1.3), n=n)
        assert isinstance(rates, LabelRates) and rates.labels == (1, 2) and rates.gradient_method == "analytic"
        errors.append(abs(rates.of(1)["area"] - 2 * np.pi * r) / (2 * np.pi * r))
        # the ring loses what the disc gains, and the solid does not move
        assert rates.area.sum() == pytest.approx(0.0, abs=1e-9)
        # d/dp of the integral of x: the centre's x times the rate of the area
        assert rates.of(1)["first"][0] == pytest.approx(0.1 * 2 * np.pi * r, rel=5 * errors[-1] + 1e-6)  # R4.7: grid error
        assert rates.of(1)["first"][1] == pytest.approx(0.0, abs=1e-4)  # R4.7: grid error
    assert errors[0] < 5e-4 and errors[2] < 2e-5
    assert np.log2(errors[0] / errors[2]) / 2 > 1.7


def test_a_moving_shared_face_moves_area_from_one_box_to_the_other():
    p = 0.2
    rates = label_rates(_two_boxes(p), _two_boxes(p + H), _two_boxes(p - H), H, (-1.3, 1.31, -0.8, 0.813), n=800)
    assert rates.of(1)["area"] == pytest.approx(1.0, abs=5e-3)  # the face is 1 long (R4.7: grid error)
    assert rates.of(2)["area"] == pytest.approx(-1.0, abs=5e-3)  # R4.7: grid error
    assert rates.of(1)["first"][0] == pytest.approx(p, abs=2e-3)  # the face stands at x = p (R4.7: grid error)
    assert rates.of(1)["second"][1] == pytest.approx(p * p, abs=1e-3)  # d/dp of the integral of x^2 (R4.7: grid error)
    assert rates.of(1)["second"][0] == pytest.approx(1.0 / 12.0, abs=2e-3)  # of y^2: the face's own second moment (R4.7: grid error)
    assert rates.of(1)["length"] == pytest.approx(2 * (1.0 + p) + 2.0, rel=5e-3)  # R4.7: grid error


def test_a_fixed_field_has_no_rates():
    node = _two_boxes(0.2)
    rates = label_rates(node, node, node, H, (-1.3, 1.3, -0.8, 0.8), n=100)
    assert np.all(rates.area == 0.0) and np.all(rates.first == 0.0) and np.all(rates.second == 0.0)


def test_a_tree_without_a_declared_gradient_falls_back_to_differences():
    from implicit_geometry_kernel.sdf import CallableField

    def field(r):
        ring = CallableField(f"disc-{r}", lambda x, y: np.hypot(x - 0.1, y) - r)
        return PriorityUnionNode((TagNode(ring, 1), TagNode(Circle(0.1, 0.0, 1.0), 2)), (2, 1))

    rates = label_rates(field(0.5), field(0.5 + H), field(0.5 - H), H, (-1.3, 1.3, -1.3, 1.3), n=200)
    assert rates.gradient_method == "difference"
    assert rates.of(1)["area"] == pytest.approx(np.pi, rel=1e-3)  # R4.7: grid error
