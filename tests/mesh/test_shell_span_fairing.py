"""A strip's columns faired along the span (plan row SS10)."""
from __future__ import annotations

import numpy as np

from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell import check_shell_mesh
from implicit_geometry_kernel.mesh.shell.span_fairing import GROW, KEEP, LEAN, fair_strip, same_columns

from tests.mesh.test_shell_sizing_contract import H, _09_geo


def _graded(n: int, ratio: float) -> np.ndarray:
    """``n`` edges across a strip, the last ``ratio`` times the first."""
    steps = np.geomspace(1.0, ratio, n)
    return np.concatenate([[0.0], np.cumsum(steps)]) / steps.sum()


def _plain(rows):
    return [same_columns(len(r) - 1) for r in rows[1:]]


def _leans(rows, z, width) -> float:
    return max(float(np.abs(b - a).max()) * 0.5 * (wa + wb) / (zb - za)
               for a, b, za, zb, wa, wb in zip(rows, rows[1:], z, z[1:], width, width[1:]))


def test_rows_whose_columns_do_not_lean_are_left_as_given():
    rows = [_graded(12, 1.0 + 0.01 * j) for j in range(8)]
    z, width = [0.1 * j for j in range(8)], [1.0] * 8
    assert _leans(rows, z, width) < LEAN
    assert fair_strip(rows, z, width, _plain(rows)) is rows


def test_a_refinement_that_comes_and_goes_no_longer_shears_the_bays():
    # One row in the middle of the run is graded 1.6 to one, its neighbours are even.
    rows = [_graded(12, 1.6 if j == 5 else 1.0) for j in range(11)]
    z, width = [0.06 * j for j in range(11)], [1.2] * 11
    assert _leans(rows, z, width) > 2.0 * LEAN
    faired = fair_strip(rows, z, width, _plain(rows))
    assert _leans(faired, z, width) <= LEAN * (1.0 + 1.0e-9)
    for row in faired:
        assert row[0] == 0.0 and row[-1] == 1.0
        assert np.all(np.diff(row) > 0.0)
    # Each column keeps its mean place over the run: the nodes are shared out, not moved off.
    assert np.allclose(np.mean(faired, axis=0), np.mean(rows, axis=0))
    # The graded row keeps some of its grading, and its neighbours take some.
    assert rows[5][6] < faired[5][6] < faired[4][6] < faired[0][6] < rows[0][6]


def test_no_edge_leaves_its_share_of_the_placed_edge():
    # A grading of five to one on one row cannot be faired to the lean without
    # crushing its neighbours' edges: the fairing stops at the bounds.
    rows = [_graded(12, 5.0 if j == 5 else 1.0) for j in range(11)]
    z, width = [0.06 * j for j in range(11)], [1.2] * 11
    faired = fair_strip(rows, z, width, _plain(rows))
    ratio = np.concatenate([np.diff(a) / np.diff(b) for a, b in zip(faired, rows)])
    assert KEEP <= ratio.min() and ratio.max() <= GROW
    assert _leans(faired, z, width) < _leans(rows, z, width)


def test_a_wider_bay_allows_a_larger_move():
    rows = [_graded(12, 1.6 if j == 3 else 1.0) for j in range(7)]
    width = [1.2] * 7
    near = fair_strip(rows, [0.06 * j for j in range(7)], width, _plain(rows))
    far = fair_strip(rows, [0.6 * j for j in range(7)], width, _plain(rows))
    assert abs(far[3][6] - rows[3][6]) < abs(near[3][6] - rows[3][6])


def test_a_count_change_shares_its_lean_with_the_edges_beside_it():
    # Twelve even edges over ten even edges, one three-to-one pattern in the middle:
    # as placed, the columns beside the pattern lean by one edge over the bay.
    wide, narrow = np.linspace(0.0, 1.0, 13), np.linspace(0.0, 1.0, 11)
    rows = [wide] * 4 + [narrow] * 4
    z, width = [0.1 * j for j in range(8)], [1.2] * 8
    through = [(i, i) for i in range(6)] + [(i + 2, i) for i in range(6, 11)]
    change = [(((i, 1.0),), ((q, 1.0),), 2.0) for i, q in through]
    change += [(((6, 1.0),), ((5, 2.0 / 3.0), (6, 1.0 / 3.0)), 0.0), (((7, 1.0),), ((5, 1.0 / 3.0), (6, 2.0 / 3.0)), 0.0)]
    joins = [same_columns(12)] * 3 + [change] + [same_columns(10)] * 3
    faired = fair_strip(rows, z, width, joins)

    def lean(a, b):
        return max(abs(b[q] - a[i]) for i, q in through) * 1.2 / 0.1

    assert lean(rows[3], rows[4]) > 0.95
    assert lean(faired[3], faired[4]) < 0.9 * lean(rows[3], rows[4])
    # The wide row's edges at the pattern are shorter than placed, the narrow row's edge longer.
    assert faired[3][8] - faired[3][5] < wide[8] - wide[5]
    assert faired[4][6] - faired[4][5] > narrow[6] - narrow[5]
    for row, placed in zip(faired, rows):
        ratio = np.diff(row) / np.diff(placed)
        assert KEEP <= ratio.min() and ratio.max() <= GROW


def test_the_webless_blade_has_no_sheared_strip_between_count_changes():
    # Without fairing 30 of the 38 skin quads of one bay near z = 2.8 m lean 68 degrees.
    mesh = shell_mesh(_09_geo("0A-LC-0R"), h=H)
    assert check_shell_mesh(mesh) == []
    nodes = np.asarray(mesh.nodes, float)
    changing = {b.bay for b in mesh.blocks.blocks() if b.kind != "strip"}
    worst = 0.0
    for i, element in enumerate(mesh.elements):
        if mesh.surface[i] != "skin" or len(element) != 4 or mesh.bay[i] in changing:
            continue
        p = nodes[list(element)]
        ring = p[1] - p[0]
        up = p[3] - p[0]
        worst = max(worst, abs(float(ring @ up)) / float(np.linalg.norm(ring) * np.linalg.norm(up)))
    assert worst < 0.75  # the sine of the lean; 0.93 before


def test_a_web_strip_is_faired_through_its_count_changes():
    # Without fairing the aft web's change from nine columns to seven, in a bay half
    # an edge long near z = 1.2 m, leaves four web quads with a scaled Jacobian of 0.585.
    mesh = shell_mesh(_09_geo("2D-F-LC-0R"), h=H)
    assert check_shell_mesh(mesh) == []
    scaled = np.asarray(mesh.element_quality["scaled_jacobian"], float)
    webs = [i for i, e in enumerate(mesh.elements) if mesh.surface[i] == "web" and len(e) == 4]
    assert scaled[webs].min() > 0.6
