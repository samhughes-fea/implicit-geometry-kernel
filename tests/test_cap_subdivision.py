"""Topology and physical admissibility of an event-anchored cap split."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def cap(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    return import_module("_shared.shell_cap_subdivision")


def test_cut_with_two_interior_nodes_pairs_every_shared_edge(cap):
    ring = list(range(8))
    first, second = cap.split_rings(ring, 3, [8, 9])
    assert first == [0, 1, 2, 3, 9, 8]
    assert second == [0, 8, 9, 3, 4, 5, 6, 7]
    assert cap.outline([first, second]) == cap.outline([ring])


def test_loss_corner_requires_the_same_ending_closure_edge(cap):
    from _shared.shell_event_chart import Graph, TrialBlocked

    lower, event, far, upper = (0.0, 0.4), (1.0, 0.5), (0.0, 0.8), (2.0, 0.7)
    lines = [(lower, event), (event, far), (far, lower), (lower, upper), (upper, event)]
    graph = Graph([[1, 2, 3], [-1, 4, 5]], lines, {}, [(cap.CLOSURE_NAME, ""), ("spar_cap_a", "pressure_surface")])
    assert cap.loss_corner(graph, 1.0, "pressure_surface") == (1, event)
    with pytest.raises(TrialBlocked):
        cap.loss_corner(graph, 1.0, "suction_surface")
    with pytest.raises(TrialBlocked):
        cap.loss_corner(graph, 0.5, "pressure_surface")

    # A closure divided into successive graph faces still owns the shared corner.
    graph.lines.append((far, upper))
    graph.faces.append([-5, -6, -2])
    graph.owners.append((cap.CLOSURE_NAME, ""))
    with pytest.raises(TrialBlocked):
        cap.loss_corner(graph, 1.0, "pressure_surface")


@pytest.mark.parametrize("clockwise", [True, False])
def test_feasible_cut_preserves_oriented_perimeter_and_paired_edge_ids(cap, clockwise):
    coordinates = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0), (0.0, 2.0), (0.0, 1.0)]
    uv = {i: np.array(p) for i, p in enumerate(coordinates)}
    ring = list(uv)
    if clockwise:
        ring.reverse()

    def lift(p):
        return np.array([p[1], 0.01 * p[1] * p[0], p[0]])

    points = {i: lift(p) for i, p in uv.items()}
    score, cells, cut, added, _, pieces, _, _ = cap.subdivide(ring, 1, uv, points, lift, 2.0, 8, 1.0)
    assert score > 0 and all(len(c) == 4 for c in cells)
    assert cap.outline(cells) == cap.outline([ring])
    assert not set(added).intersection(ring)
    assert cut[0] == 1
    first, second = (cap.outline(block) for _, block in pieces)
    for a, b in zip(cut, cut[1:]):
        assert first[a, b] + second[a, b] == first[b, a] + second[b, a] == 1


def test_positive_jacobian_does_not_admit_a_collapsed_edge(cap):
    eps = cap.DEFAULT_TOLERANCES.coincident / 2
    points = np.array([[0, 0, 0], [1, 0, 0], [1, eps, 0], [0, eps, 0]])
    assert cap.quad_scores(points, [[0, 1, 2, 3]])[0] < 0


def test_odd_fixed_cap_perimeter_blocks_before_placing_nodes(cap):
    with pytest.raises(cap.TrialBlocked, match="odd cap perimeter"):
        cap.subdivide(list(range(5)), 0, {}, {}, None, 0.0, 5, 1.0)
