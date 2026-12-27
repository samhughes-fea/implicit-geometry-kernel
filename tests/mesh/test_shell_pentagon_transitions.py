"""Pentagon transitions: a column count changes by one in a five-sided element (plan row SS8)."""
from __future__ import annotations

from importlib import import_module

import numpy as np
import pytest

from implicit_geometry_kernel.blade import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh
from implicit_geometry_kernel.mesh.shell import check_shell_mesh

mesher = import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")
H = 0.1


def test_counts_follow_the_need_with_no_parity():
    need = [7, 7, 6, 6, 5, 4, 4, 3, 2, 2, 1, 1]
    assert mesher._follow_width(need, step=1) == need
    # the slack still keeps one count where one serves a run of stations
    assert mesher._follow_width([5] * 6 + [6] * 6, [6] * 12, step=1) == [6] * 12


def test_a_bay_changes_by_no_more_than_its_smaller_count():
    counts = mesher._follow_width([9, 1, 1, 1], step=1)
    assert counts == [9, 5, 3, 2]
    assert all(abs(a - b) <= min(a, b) for a, b in zip(counts, counts[1:]))


def test_the_pentagon_stands_where_the_rows_spacings_part():
    # four edges, the first two short: the narrow row's first edge faces them
    assert mesher._pentagon_edges([0.0, 0.15, 0.3, 0.65, 1.0], [0.0, 0.3, 0.65, 1.0]) == {0}
    # and the last two: its last edge does
    assert mesher._pentagon_edges([0.0, 0.35, 0.7, 0.85, 1.0], [0.0, 0.35, 0.7, 1.0]) == {2}


def test_a_pentagon_runs_as_a_quad_does_with_one_node_more():
    wide, narrow = [0, 1, 2, 3], [10, 11, 12]
    fw, fn = [0.0, 0.25, 0.5, 1.0], [0.0, 0.5, 1.0]
    root = [cell for cell, _on_wide, _e in mesher._pentagon_transition(wide, narrow, fw, fn, None, False)]
    assert root == [(0, 1, 2, 11, 10), (2, 3, 12, 11)]  # along the root row, back along the tip row
    tip = [cell for cell, _on_wide, _e in mesher._pentagon_transition(wide, narrow, fw, fn, None, True)]
    assert tip == [(10, 11, 2, 1, 0), (11, 12, 3, 2)]  # the wide row at the tip: its three nodes come last
    # every edge inside the strip is shared by two elements, every boundary edge used once
    uses: dict = {}
    for cell in root:
        for a, b in zip(cell, cell[1:] + cell[:1]):
            uses[frozenset((a, b))] = uses.get(frozenset((a, b)), 0) + 1
    assert sorted(uses.values()) == [1] * 7 + [2]


@pytest.fixture(scope="module")
def tapered():
    foil = Airfoil.naca4("2421")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(6.0, 0.35, foil, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.3)
    return geo, shell_mesh(geo, h=H, transitions="pentagon")


def test_a_tapering_blade_loses_columns_one_at_a_time_with_no_inside_node(tapered):
    _geo, mesh = tapered
    assert check_shell_mesh(mesh) == []
    assert "transition" not in set(mesh.node_origin)  # no node inside a bay
    nodes = np.asarray(mesh.nodes, float)
    sheet = [i for i, s in enumerate(mesh.surface) if s in ("skin", "web")]
    five = [i for i in sheet if len(mesh.elements[i]) == 5]
    assert five and all(len(mesh.elements[i]) in (3, 4, 5) for i in sheet)
    for i in five:
        wide, narrow = mesh.pentagon_rows(i)
        z_wide, z_narrow = {round(float(nodes[k][2]), 9) for k in wide}, {round(float(nodes[k][2]), 9) for k in narrow}
        assert len(z_wide) == len(z_narrow) == 1 and z_wide != z_narrow
        # the element's nodes run round it: the wide row, then the narrow row backwards, from any node
        e, ring = tuple(mesh.elements[i]), wide + narrow[::-1]
        assert e + e in [tuple(ring[k:] + ring[:k]) * 2 for k in range(5)]
    quads = [i for i in sheet if len(mesh.elements[i]) == 4]
    assert mesh.pentagon_rows(quads[0]) is None
    table = mesh.element_quality
    assert float(table["scaled_jacobian"][quads + five].min()) >= 0.3
    for i in quads + five:
        p = nodes[list(mesh.elements[i])]
        shortest = float(np.linalg.norm(p - np.roll(p, -1, axis=0), axis=1).min())
        assert shortest >= 0.1 * min(H, float(table["target_edge"][i]))


def test_the_default_mesh_has_no_pentagon_and_the_option_is_checked(tapered):
    geo, mesh = tapered
    plain = shell_mesh(geo, h=H)
    assert not any(len(e) == 5 for e, s in zip(plain.elements, plain.surface) if s in ("skin", "web"))
    assert "transition" in set(plain.node_origin)
    assert len(mesh.nodes) < len(plain.nodes) and len(mesh.elements) < len(plain.elements)
    with pytest.raises(ValueError, match="transitions"):
        shell_mesh(geo, h=H, transitions="hexagon")
    with pytest.raises(ValueError, match="five or more nodes"):
        quadratic_shell_mesh(mesh, geo)


def test_the_check_refuses_a_pentagon_that_is_not_two_rows(tapered):
    from dataclasses import replace

    _geo, mesh = tapered
    i = next(i for i, (e, s) in enumerate(zip(mesh.elements, mesh.surface)) if s == "skin" and len(e) == 5)
    e = tuple(mesh.elements[i])
    crossed = list(mesh.elements)
    crossed[i] = (e[0], e[2], e[1], e[3], e[4])  # two neighbours swapped: its rows no longer run round it
    problems = check_shell_mesh(replace(mesh, elements=tuple(crossed)))
    assert any("three nodes on one row" in p or "halves" in p or "Jacobian" in p for p in problems)
    rows = replace(mesh, elements=tuple(crossed)).pentagon_rows(i)
    assert rows is None or rows != mesh.pentagon_rows(i)


def compare(key: str, mode: str) -> dict:
    """One gallery layout with one kind of transition: the row of the table in R9 Section 3.24."""
    from tests.mesh.test_shell_sizing_contract import H as SIZE
    from tests.test_shell_topology import _09_geo

    mesh = shell_mesh(_09_geo(key), h=SIZE, transitions=mode, strict=True)
    nodes = np.asarray(mesh.nodes, float)
    shell = np.array([s in ("skin", "web") for s in mesh.surface])
    corners = np.array([len(e) for e in mesh.elements])
    judged = np.flatnonzero(shell & (corners > 3))
    quality = np.asarray(mesh.element_quality["scaled_jacobian"], float)[judged]
    longest = max(float(np.linalg.norm(p - np.roll(p, -1, axis=0), axis=1).max())
                  for p in (nodes[list(mesh.elements[i])] for i in judged))
    return {"elements": int(shell.sum()), "transitions": int((shell & (corners == 5)).sum()) if mode == "pentagon"
            else sum(o == "transition" for o in mesh.node_origin) // 2,
            "worst": float(quality.min()), "low": float(np.percentile(quality, 1)), "longest": longest / SIZE}


def test_pentagons_take_the_place_of_the_worst_pattern_quads():
    """R9 Section 3.24: the layout with the gallery's worst quad, a quad of a pattern."""
    quad, pentagon = compare("2D-F-LE-4R", "quad"), compare("2D-F-LE-4R", "pentagon")
    assert pentagon["worst"] > quad["worst"] and pentagon["low"] > quad["low"] + 0.1
    assert pentagon["elements"] < quad["elements"] and pentagon["longest"] < quad["longest"]


if __name__ == "__main__":
    from tests.mesh.test_shell_sizing_contract import CONCEPTS

    print("| Layout | Elements | Transitions | Worst | Lowest 1 % | Longest edge / h |")
    print("|---|---|---|---|---|---|")
    for concept in CONCEPTS:
        a, b = compare(concept, "quad"), compare(concept, "pentagon")
        print(f"| {concept} | {a['elements']} / {b['elements']} | {a['transitions']} / {b['transitions']} "
              f"| {a['worst']:.2f} / {b['worst']:.2f} | {a['low']:.2f} / {b['low']:.2f} "
              f"| {a['longest']:.2f} / {b['longest']:.2f} |", flush=True)
