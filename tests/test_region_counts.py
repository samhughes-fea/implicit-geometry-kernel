"""Region counts: node counts follow region length (element size h/2 to h), odd, still conforming."""


import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.topology.region_counts import _held_edges, _odd_nodes, region_counts


def _geo():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, pitch_axis=0.3,
                         spar_cap_thickness=0.008, shear_web_thickness=0.004)


def test_odd_nodes_follow_length():
    assert _odd_nodes(1.0, 0.25) == 5
    assert _odd_nodes(1.1, 0.25) == 7
    assert _odd_nodes(0.01, 0.25) == 3
    assert all(_odd_nodes(x, 0.1) % 2 == 1 for x in np.linspace(0.0, 2.0, 37))


def test_counts_are_held_while_the_element_size_stays_within_h_over_2_and_h():
    h = 0.1
    assert _held_edges(1.0, None, h, 3) == (10, "length")
    assert _held_edges(0.9, 10, h, 3) == (10, "held")  # 0.09 per element: held
    assert _held_edges(0.5, 10, h, 3) == (10, "held")  # h / 2 exactly: held
    assert _held_edges(0.49, 10, h, 3) == (8, "step")  # below h / 2: one step of two
    assert _held_edges(1.01, 10, h, 3) == (12, "step")  # past h: one step of two
    assert _held_edges(0.0, 4, h, 3) == (2, "step")


def test_zone_sizing_rejects_bad_input():
    with pytest.raises(ValueError):
        region_counts([], [], 0.0)


