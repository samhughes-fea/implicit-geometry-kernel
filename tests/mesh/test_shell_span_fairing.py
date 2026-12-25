"""A strip's columns faired along the span (plan row SS10)."""
from __future__ import annotations

import numpy as np

from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell import check_shell_mesh
from implicit_geometry_kernel.mesh.shell.span_fairing import LEAN, fair_columns

from tests.mesh.test_shell_sizing_contract import H, _09_geo


def _graded(n: int, ratio: float) -> np.ndarray:
    """``n`` edges across a strip, the last ``ratio`` times the first."""
    steps = np.geomspace(1.0, ratio, n)
    return np.concatenate([[0.0], np.cumsum(steps)]) / steps.sum()


def _leans(rows, z, width) -> float:
    return max(float(np.abs(b - a).max()) * 0.5 * (wa + wb) / (zb - za)
               for a, b, za, zb, wa, wb in zip(rows, rows[1:], z, z[1:], width, width[1:]))


def test_rows_whose_columns_do_not_lean_are_left_as_given():
    rows = [_graded(12, 1.0 + 0.01 * j) for j in range(8)]
    z, width = [0.1 * j for j in range(8)], [1.0] * 8
    assert _leans(rows, z, width) < LEAN
    assert all(a is b for a, b in zip(fair_columns(rows, z, width), rows))


def test_a_refinement_that_comes_and_goes_no_longer_shears_the_bays():
    # One row in the middle of the run is graded three to one, its neighbours are even.
    rows = [_graded(12, 3.0 if j == 5 else 1.0) for j in range(11)]
    z, width = [0.06 * j for j in range(11)], [1.2] * 11
    assert _leans(rows, z, width) > 3.0 * LEAN
    faired = fair_columns(rows, z, width)
    assert _leans(faired, z, width) <= LEAN * (1.0 + 1.0e-9)
    for row in faired:
        assert row[0] == 0.0 and row[-1] == 1.0
        assert np.all(np.diff(row) > 0.0)
    # Each column keeps its mean place over the run: the nodes are shared out, not moved off.
    assert np.allclose(np.mean(faired, axis=0), np.mean(rows, axis=0))
    # The graded row keeps some of its grading, and its neighbours take some.
    assert rows[5][6] < faired[5][6] < faired[4][6] < faired[0][6] < rows[0][6]


def test_rows_of_different_counts_are_faired_on_the_lines_they_share():
    rows = [_graded(12 if j < 5 else 10, 3.0 if j in (2, 7) else 1.0) for j in range(10)]
    z, width = [0.06 * j for j in range(10)], [1.2] * 10
    faired = fair_columns(rows, z, width)
    assert [len(r) for r in faired] == [len(r) for r in rows]
    assert all(np.all(np.diff(r) > 0.0) and r[0] == 0.0 and r[-1] == 1.0 for r in faired)


def test_a_wider_bay_allows_a_larger_move():
    rows = [_graded(12, 3.0 if j == 3 else 1.0) for j in range(7)]
    width = [1.2] * 7
    near = fair_columns(rows, [0.06 * j for j in range(7)], width)
    far = fair_columns(rows, [0.6 * j for j in range(7)], width)
    assert abs(far[3][6] - rows[3][6]) < abs(near[3][6] - rows[3][6])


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
