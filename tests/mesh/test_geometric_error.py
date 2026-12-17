"""Geometric error of a shell mesh against the mid-surface it replaces (R9.23, R9.24; issue #330)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField
from implicit_geometry_kernel.mesh.shell import shell_mesh
from implicit_geometry_kernel.mesh.shell.fields import element_curvature, geometric_error

RADIUS = 0.495  # skin mid ring of a unit circle with a 10 mm skin


@pytest.fixture(scope="module")
def tube():
    st = [Station(0.0, 1.0, Airfoil.ellipse(1.0), pitch_axis=0.5), Station(2.0, 1.0, Airfoil.ellipse(1.0), pitch_axis=0.5)]
    geo = BladeGeometry(st, "2D-F-LC-0R", 0.01, spar_cap_thickness=0.02, shear_web_thickness=0.01,
                        pitch_axis=0.5, trailing_edge="pinch")
    mesh = shell_mesh(geo, h=0.2)
    skin = np.array([i for i, sf in enumerate(mesh.surface) if sf == "skin"])
    nodes = np.asarray(mesh.nodes)
    centre = np.array([nodes[list(mesh.elements[i])].mean(0) for i in skin])
    exact = RADIUS - np.linalg.norm(centre[:, :2], axis=1)  # the centroid's depth below the circle
    return geo, mesh, skin, exact


def test_on_a_cylinder_the_estimate_is_the_sagitta(tube):
    geo, mesh, skin, exact = tube
    est = geometric_error(mesh, geo)
    np.testing.assert_allclose(est[skin], exact, rtol=0.12)  # R9.19: a posteriori estimate
    flat = [i for i, sf in enumerate(mesh.surface) if sf not in ("skin", "web")]
    assert np.all(est[flat] == 0.0)


def test_a_curvature_dict_is_reused_and_geo_or_curvature_is_needed(tube):
    geo, mesh, skin, _ = tube
    np.testing.assert_array_equal(geometric_error(mesh, curvature=element_curvature(mesh, geo)),
                                  geometric_error(mesh, geo))
    with pytest.raises(ValueError, match="geo"):
        geometric_error(mesh)


def test_on_a_cylinder_the_measured_distance_is_the_sagitta(tube):
    geo, mesh, skin, exact = tube
    pick = skin[:: max(1, skin.size // 24)]
    measured = geometric_error(_Subset(mesh, pick), field=BladeField(geo))
    # the field is a spline through the mid ring's vertices: within about 1e-5 m of the circle
    np.testing.assert_allclose(measured, exact[:: max(1, skin.size // 24)][: len(pick)], rtol=1e-6, atol=1e-5)


class _Subset:
    """The skin elements ``pick`` of a mesh, as a mesh-like object."""

    def __init__(self, mesh, pick):
        self.nodes = mesh.nodes
        self.elements = tuple(mesh.elements[i] for i in pick)
        self.surface = tuple(mesh.surface[i] for i in pick)
