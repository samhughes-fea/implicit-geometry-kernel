"""Closure checks for the trailing edge as one set of regions (decision 0040, issue #282).

At every station the trailing edge is treated by exactly one region kind (a closure
on an aft-facing face, a bond behind the point where the stacks meet, or neither on a
sharp edge treated by the pinch), and that region joins the skin loop where the two
trailing-edge skins end, with no gap. The tiling of the section plane by these regions
is checked once the solid regions exist (plan L10).
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

CLOSURE, BOND = "trailing_edge_closure", "trailing_edge_bond"
SKINS = ("skin_suction_surface:trailing_edge", "skin_pressure_surface:trailing_edge")


@pytest.fixture(scope="module")
def geo():
    root = Airfoil.naca4("2430").with_te_thickness(0.08, spacing="cosine")
    mid = Airfoil.naca4("2424").with_te_thickness(0.03, spacing="cosine")
    stations = [Station(0.0, 2.0, root, pitch_axis=0.5),
                Station(3.0, 2.4, mid, pitch_axis=0.35, twist=8.0),
                Station(10.0, 1.0, Airfoil.naca4("2418"), pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.006, spar_cap_thickness=0.012, shear_web_thickness=0.005,
                         web_positions=(0.2, 0.5), pitch_axis=0.35, trailing_edge="medial")


ZS = tuple(float(z) for z in np.linspace(0.0, 10.0, 21))


def _runs(graph):
    return {r.name: r for r in (*graph.loop, *graph.webs, *graph.solids, *graph.branches)}


def test_each_station_has_one_trailing_edge_treatment_and_both_kinds_occur(geo):
    kinds = []
    for z in ZS:
        names = set(_runs(geo.section_at(z).shell_graph()))
        present = [k for k in (CLOSURE, BOND) if k in names]
        assert len(present) <= 1, f"z = {z}: {present}"
        kinds.append(present[0] if present else None)
    assert {CLOSURE, BOND} <= set(kinds)


@pytest.mark.parametrize("z", ZS)
def test_the_treatment_joins_the_loop_where_the_trailing_edge_skins_end(geo, z):
    graph = geo.section_at(z).shell_graph()
    runs = _runs(graph)
    scale = max(float(np.max(np.abs(np.asarray(r.points)[:, :2]))) for r in graph.loop)
    ends = [np.asarray(runs[s].points)[:, :2] for s in SKINS]
    if CLOSURE in runs:
        # the closure is a loop partition between the two skins: its ends are theirs
        c = np.asarray(runs[CLOSURE].points)[:, :2]
        for end in (c[0], c[-1]):
            assert min(float(np.min(np.linalg.norm(e[[0, -1]] - end, axis=1))) for e in ends) <= 1e-12 * scale
    if BOND in runs:
        # the bond starts at the junction where both trailing-edge skins end
        start = np.asarray(runs[BOND].points)[0, :2]
        for e in ends:
            assert float(np.min(np.linalg.norm(e[[0, -1]] - start, axis=1))) <= 1e-12 * scale
