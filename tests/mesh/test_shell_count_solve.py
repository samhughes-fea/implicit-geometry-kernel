"""Column counts of a segment along the span, solved together (plan row SS7)."""
from __future__ import annotations

import pytest

from implicit_geometry_kernel.blade import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import column_shell_mesh
from implicit_geometry_kernel.mesh.shell import check_shell_mesh
from implicit_geometry_kernel.mesh.shell.counts import solve_counts


def _solve(need, width=None, step=2, bay=0.1, regular_rows=()):
    width = [float(n) for n in need] if width is None else width
    return solve_counts(need, width, [0.1 * w for w in width], [bay] * (len(need) - 1), step, regular_rows)


def test_one_count_serves_a_constant_width():
    assert _solve([6] * 10) == [6] * 10
    assert _solve([5] * 10, step=1) == [5] * 10
    assert solve_counts([], [], [], []) == []


def test_every_count_is_at_least_its_need_and_every_bay_can_be_filled():
    need = [12] * 20 + [10] * 20 + [7] * 20 + [3] * 30
    for step in (1, 2):
        got = _solve(need, step=step)
        assert all(n >= lo for n, lo in zip(got, need))
        for a, b in zip(got, got[1:]):
            assert (a - b) % step == 0 and abs(a - b) <= step * min(a, b)
        assert got[0] in (12, 13) and got[-1] in (3, 4)


def test_a_width_that_wavers_about_a_whole_number_keeps_one_count():
    # The need goes 3, 4, 3, 4, ...: one count of 4, not a change at every station.
    need, width = [3, 4] * 20, [2.95, 3.05] * 20
    assert _solve(need, width) == [4] * 40


def test_a_strip_narrower_than_an_edge_stays_one_column():
    # Half the span the strip needs two columns, half it is a twentieth of an edge.
    need, width = [2] * 20 + [1] * 20, [1.6] * 20 + [0.05] * 20
    got = _solve(need, width)
    assert got[-1] == 1 and got[0] == 3  # one parity: the wide part takes a column more


def test_a_change_goes_to_the_squarest_bay_and_keeps_off_a_rib_row():
    need = [8] * 6 + [6] * 6
    bays = [0.02] * 5 + [0.1] + [0.02] * 5  # edges are 0.1 long: bay 5 is the square one
    width = [float(n) for n in need]
    got = solve_counts(need, width, [0.1 * w for w in width], bays)
    assert got == need
    # With equal bays the change is where the need drops; a rib on that row moves it.
    assert _solve(need) == need
    moved = _solve(need, regular_rows={5, 6})
    assert moved != need and all(n >= lo for n, lo in zip(moved, need))


def test_a_jump_too_large_for_one_bay_raises_the_low_side():
    # From one column a bay reaches three at most: the station before nine takes three.
    assert _solve([1, 9]) == [3, 9]
    assert _solve([1, 9], step=1) == [5, 9]


@pytest.fixture(scope="module")
def tapered():
    foil = Airfoil.naca4("2421")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(6.0, 0.35, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3)


def test_a_mesh_with_solved_counts_passes_the_strict_check(tapered):
    solved = column_shell_mesh(tapered, h=0.1, counts="solve")
    assert check_shell_mesh(solved) == []
    solved.blocks.check()
    assert any(b.kind == "transition" for b in solved.blocks.blocks())
    plain = column_shell_mesh(tapered, h=0.1, counts="width")
    assert len(solved.elements) <= len(plain.elements) * 1.02
    with pytest.raises(ValueError, match="solve"):
        column_shell_mesh(tapered, h=0.1, counts="together")
