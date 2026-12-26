"""Label margins of SDF trees (decision 0056 item 1, plan row LV3).

A margin ``mu`` at a point claims that the point's label is settled by at least
``mu`` in field value: with 1-Lipschitz children the label cannot change within
``mu / 2``, and ``mu`` vanishes on the switch line. Each claim is checked by brute
force: labels on rings of radius just under ``mu / 2``, and the margin at points on
a known switch line.
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.sdf import Box, Circle, Intersect, Offset, Subtract, Union
from implicit_geometry_kernel.sdf.nodes.base import FieldSample
from implicit_geometry_kernel.sdf.nodes.span import MaxNode, SpanIntervalNode
from implicit_geometry_kernel.sdf.nodes.tagged import PriorityUnionNode, TagNode, TrimNode


def _sample(node, pts):
    return node.evaluate(np.column_stack([pts, np.zeros(len(pts))]))


A = TagNode(Circle(-0.5, 0.0, 0.7), 1)
B = TagNode(Box(0.5, 0.1, 0.6, 0.4), 2)
C = TagNode(Circle(0.2, 0.6, 0.4), 3)
TREES = {
    "union": Union(A, B),
    "intersect": Intersect(A, B),
    "union of three": Union(Union(A, B), C),
    "max": MaxNode(A, B, C),
    "priority": PriorityUnionNode((A, B, C), (1, 3, 2)),
    "priority, overlapping": PriorityUnionNode((TagNode(Box(0.0, 0.0, 1.0, 0.5), 1), TagNode(Box(0.3, 0.0, 0.4, 0.3), 2)), (1, 2)),
    "subtract keeps the base": Subtract(Union(A, B), C),
    "offset of a union": Offset(Union(A, B), -0.05),
    "trim": TrimNode(Union(A, B), Circle(0.0, 0.0, 1.0)),
}


@pytest.mark.parametrize("name", sorted(TREES))
def test_label_does_not_change_within_half_the_margin(name):
    node = TREES[name]
    rng = np.random.default_rng(7)
    pts = rng.uniform(-1.5, 1.5, size=(1500, 2))
    s = _sample(node, pts)
    assert np.all(s.margin >= 0.0)
    finite = np.isfinite(s.margin) & (s.margin > 1e-6)
    assert finite.sum() > 100
    ang = np.linspace(0.0, 2.0 * np.pi, 16, endpoint=False)
    unit = np.column_stack([np.cos(ang), np.sin(ang)])
    for f in (0.3, 0.99):
        r = f * 0.5 * s.margin[finite]
        ring = (pts[finite][:, None, :] + r[:, None, None] * unit[None, :, :]).reshape(-1, 2)
        labels = _sample(node, ring).meta.reshape(-1, len(ang))
        assert np.all(labels == s.meta[finite][:, None]), name


def test_margin_vanishes_on_the_switch_line_and_is_the_distance_between_two_members():
    # Two boxes side by side with a gap: outside both, the switch line is x = 0 and the
    # margin is twice the distance to it.
    u = Union(TagNode(Box(-1.0, 0.0, 0.5, 0.5), 1), TagNode(Box(1.0, 0.0, 0.5, 0.5), 2))
    x = np.linspace(-0.4, 0.4, 9)
    s = _sample(u, np.column_stack([x, np.zeros_like(x)]))
    assert np.allclose(s.margin, 2.0 * np.abs(x), atol=1e-14)
    assert s.margin[4] == 0.0


def test_priority_margin_is_the_depth_in_the_winner_and_the_gap_to_a_higher_child():
    outer, inner = TagNode(Box(0.0, 0.0, 1.0, 0.5), 1), TagNode(Box(0.3, 0.0, 0.2, 0.2), 2)
    node = PriorityUnionNode((outer, inner), (1, 2))
    s = _sample(node, np.array([[-0.5, 0.0], [0.3, 0.0], [0.05, 0.0]]))
    assert list(s.meta) == [1, 2, 1]
    assert s.margin[0] == pytest.approx(0.5)  # the outer box ends 0.5 away (y = +-0.5), the inner box starts 0.6 away
    assert s.margin[1] == pytest.approx(0.2)  # depth in the inner box
    assert s.margin[2] == pytest.approx(0.05)  # the inner box starts at x = 0.1


def test_one_label_is_never_contested():
    # Children with the same label: the union keeps the winner's margin (infinite here).
    same = Union(TagNode(Circle(-0.5, 0.0, 0.6), 4), TagNode(Circle(0.5, 0.0, 0.6), 4))
    assert np.all(np.isinf(_sample(same, np.array([[0.0, 0.0], [2.0, 2.0]])).margin))
    masked = MaxNode(Union(A, B), Circle(0.0, 0.0, 1.0), meta_from=0)
    pts = np.array([[0.0, 0.0], [-0.5, 0.0]])
    assert np.array_equal(_sample(masked, pts).margin, _sample(Union(A, B), pts).margin)


def test_span_interval_and_leaves():
    leaf = _sample(Circle(0.0, 0.0, 1.0), np.array([[0.0, 0.0]]))
    assert np.isinf(leaf.margin).all()
    node = SpanIntervalNode(Union(A, B), 0.0, 1.0)
    pts = np.array([[0.0, 0.0, 0.5], [0.0, 0.0, 2.0]])
    s = node.evaluate(pts)
    assert np.isfinite(s.margin[0]) and s.margin[0] == s.margin[1]


def test_sample_validates_margin_shape():
    assert FieldSample(np.zeros(3), np.zeros(3)).margin.shape == (3,)
    with pytest.raises(ValueError):
        FieldSample(np.zeros(3), np.zeros(3), np.zeros(2))


@pytest.mark.parametrize("name", sorted(TREES))
def test_margin_gradient_matches_the_sample_and_a_difference_quotient(name):
    from implicit_geometry_kernel.sdf import margin_gradient

    node = TREES[name]
    pts = np.random.default_rng(1).uniform(-1.5, 1.5, size=(2000, 2))
    margin, grad = margin_gradient(node, pts)
    assert np.array_equal(margin, _sample(node, pts).margin)
    # Check only (not used by the kernel): a forward difference away from kinks.
    h = 1e-7
    fd = np.column_stack(
        [(_sample(node, pts + [h, 0.0]).margin - margin) / h, (_sample(node, pts + [0.0, h]).margin - margin) / h]
    )
    smooth = np.isfinite(margin) & (margin > 1e-3) & np.all(np.abs(fd) < 3.0, axis=1)
    assert smooth.sum() > 1000
    assert np.max(np.abs(fd - grad)[smooth]) < 1e-5


def test_label_ties_name_the_rival_member():
    from implicit_geometry_kernel.sdf import label_ties

    outer, inner = TagNode(Box(0.0, 0.0, 1.0, 0.5), 1), TagNode(Box(0.3, 0.0, 0.2, 0.2), 2)
    node = PriorityUnionNode((outer, inner), (1, 2))
    pts = np.array([[0.1 - 1e-8, 0.0], [0.3, 0.2 - 1e-8], [-0.5, 0.0], [-1.0, 0.0]])
    ties = label_ties(node, pts, 1e-6)
    # The union's own boundary at x = -1 is no tie: no other member takes over there.
    assert list(ties.index) == [0, 1]
    assert list(ties.label) == [1, 2]
    assert list(ties.rival) == [2, 1]  # leaving the inner box hands the point to the outer
    assert ties.pairs() == {(1, 2): 2}
    with pytest.raises(ValueError):
        label_ties(node, pts, -1.0)
