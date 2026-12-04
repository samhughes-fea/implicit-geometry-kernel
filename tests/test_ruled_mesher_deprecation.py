"""The ruled-strip mesher warns that it goes in 0.9.9; the partition mesher does not."""

import warnings

import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import shell_mesh


@pytest.fixture(scope="module")
def geo():
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil), Station(4.0, 0.7, foil)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.mark.parametrize("kw", [
    {"h": 0.5, "method": "ruled"},
    {"n_span": 5},
    {"h_over_c": 0.5},
    {},
], ids=["method", "n_span", "h_over_c", "no-size"])
def test_every_call_that_ends_in_the_ruled_mesher_warns(geo, kw):
    with pytest.warns(DeprecationWarning, match="goes in 0.9.9"):
        mesh = shell_mesh(geo, **kw)
    assert "partition" not in tuple(mesh.constructor)


def test_the_partition_mesher_does_not_warn(geo):
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        mesh = shell_mesh(geo, h=0.5)
    assert "partition" in tuple(mesh.constructor)
