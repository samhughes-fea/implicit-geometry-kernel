"""Boundary counts, physical ownership and inverse surface maps in the BG-127 experiment."""

import importlib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


@pytest.fixture
def trial(monkeypatch):
    examples = Path(__file__).resolve().parents[1] / "examples"
    monkeypatch.syspath_prepend(str(examples))
    monkeypatch.syspath_prepend(str(examples / "blade" / "09_blade_concepts"))
    return importlib.import_module("trial_event_maps")


def test_even_boundary_and_shared_opposite_counts(trial):
    from _shared.shell_event_chart import Graph, TrialBlocked
    from _shared.shell_event_layout import allocation

    boundary = [(0.0, 0.0), (0.0, 0.5), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0)]
    graph = Graph(
        [list(range(1, 6))], list(zip(boundary, boundary[1:] + boundary[:1])), {}, [("closure", "")]
    )
    section = lambda z: SimpleNamespace(point=lambda q: np.array([q, 0.0, z]))
    with pytest.raises(TrialBlocked, match="integer counts"):
        allocation(graph, section)
    counts, regular, _ = allocation(graph, section, transition=0)
    assert not regular
    np.testing.assert_array_equal(counts, np.ones(5))


def test_concave_transition_preserves_each_oriented_exterior_edge(trial):
    from _shared.shell_event_layout import fill_polygon
    from _shared.shell_event_quality import outline

    points = list(np.array([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.5, 0.5], [0.0, 1.0]]))
    poly = list(range(len(points)))

    def xy(ids):
        return np.array([points[i] for i in ids])

    def insert(p):
        points.append(p)
        return len(points) - 1

    cells = fill_polygon(poly, xy, insert)
    assert all(len(c) == 4 for c in cells)
    assert outline(cells) == outline([poly])


def test_unequal_opposite_counts_can_end_inside_even_transition(trial):
    from _shared.shell_event_chart import Graph
    from _shared.shell_event_layout import allocation

    points = [(0.0, 0.0), (0.0, 0.25), (0.0, 0.75), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0)]
    graph = Graph([list(range(1, 7))], list(zip(points, points[1:] + points[:1])), {}, [("skin", "")])
    section = lambda z: SimpleNamespace(point=lambda q: np.array([q, 0.0, z]))
    counts, regular, report = allocation(graph, section)
    assert not regular and report["reblocked_faces"] == [0]
    np.testing.assert_array_equal(counts, np.ones(6))


def test_harmonic_rectangle_keeps_interior_and_finds_physical_modulus(trial):
    from _shared.shell_event_layout import harmonic_positions
    from _shared.surface_harmonic import grid_modulus

    points = {j * 3 + k: np.array([j / 2, k / 2]) for j in range(3) for k in range(3)}
    lift = lambda p: np.array([p[1], 0.0, 2 * p[0]])
    grid = np.array([[lift(points[3 * j + k]) for k in range(3)] for j in range(3)])
    np.testing.assert_allclose(grid_modulus(grid), [2, 2], rtol=1e-10)
    cells = [(i, i + 3, i + 4, i + 1) for i in (0, 1, 3, 4)]
    moved = harmonic_positions(points, cells, [0, 3, 6, 7, 8, 5, 2, 1], lambda p: p, lift)
    assert set(moved) == {4}
    np.testing.assert_allclose(moved[4], points[4], atol=1e-12)


def test_coplanar_overlap_and_shared_edge_are_distinguished(trial):
    from _shared.shell_event_quality import crossings

    p = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.2, 0.2, 0.0],
            [0.6, 0.2, 0.0],
            [0.2, 0.6, 0.0],
        ]
    )
    assert crossings(p, [(0, 1, 2), (1, 3, 2)], 1) == []
    assert crossings(p, [(0, 1, 2), (4, 5, 6)], 1) == [(0, 1)]


def test_interruption_is_bound_to_each_mesh_even_with_two_closed_end_rows(trial):
    grid = {
        "observations": [
            {
                "kind": "physical_te",
                "feature": "interrupted",
                "change": change,
                "z": z,
                "bracket": [z - 0.001, z],
            }
            for z, change in ((0.24, "gained"), (0.26, "lost"))
        ]
    }
    for rows, expected in (([0.0, 0.5, 1.0], (0, 1)), ([0.0, 0.25, 0.5, 1.0], (0, 2))):
        (window,) = trial.distinct_windows(SimpleNamespace(stations=rows), grid)
        assert (window["first"], window["last"]) == expected


def test_real_closure_has_finite_width_on_both_sides_of_interruption(trial):
    from _shared.shell_event_chart import Section

    geo = trial.build_fixture("5D-F-PA-10R", "gallery")
    widths = []
    for z in (1.887273081, 1.890000000, 1.893819076):
        cut = Section(geo.section_at(z), "shear_web_4")
        widths.append(sum((b - a) * cut.width for a, b, _, name in cut.bands if name == trial.CLOSURE_NAME))
    assert widths[0] == pytest.approx(0.0134, abs=0.0001)
    assert widths[1] == 0
    assert widths[2] == pytest.approx(0.0133, abs=0.0001)
