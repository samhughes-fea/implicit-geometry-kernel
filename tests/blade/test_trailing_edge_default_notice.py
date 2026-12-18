"""The trailing-edge default (decision 0030, point 7; plan TE5): "medial" from 0.9.15."""

import warnings

import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

STATIONS = [Station(0.0, 1.0, Airfoil.naca4("2418"), pitch_axis=0.3),
            Station(2.0, 0.8, Airfoil.naca4("2418"), pitch_axis=0.3)]


def _blade(**kw):
    return BladeGeometry(STATIONS, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.01,
                         shear_web_thickness=0.005, web_positions=(0.2, 0.5), pitch_axis=0.3, **kw)


def test_omitting_trailing_edge_is_medial_and_does_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        geo = _blade()
    assert geo.trailing_edge == "medial"


@pytest.mark.parametrize("choice", ["pinch", "medial"])
def test_an_explicit_choice_does_not_warn(choice):
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        geo = _blade(trailing_edge=choice)
        assert geo.with_inputs(skin_thickness=0.005).trailing_edge == choice
