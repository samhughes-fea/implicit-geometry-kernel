"""Shell mesh quality by curvature class (plan row SS10, R9 Section 3.21).

The gallery blades are ruled between their stations, so their skins are singly
curved at the size of a mesh. The blades here have circular sections whose radius
is constant (a cylinder, singly curved), swells (a barrel, both curvatures of one
sign) or narrows (a waist, of opposite signs), so the doubly curved class is
measured on surfaces that have it.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh.shell.curvature_class import CLASSES, curvature_classes, quality_by_class
from implicit_geometry_kernel.mesh.shell.shell_mesh import shell_mesh

H = 0.08
LENGTH = 2.0
WORST = 0.6
"""Smallest scaled Jacobian of a quad of any class."""
SURFACE_SHARE = 0.01
"""Largest change of a class's worst scaled Jacobian when it is measured in the surface."""

SHAPES = {
    "cylinder": lambda z: 1.0 + 0.0 * z,
    "barrel": lambda z: 1.0 + 0.5 * np.sin(np.pi * z / LENGTH),
    "waist": lambda z: 1.5 - 0.5 * np.sin(np.pi * z / LENGTH),
}


def _blade(shape: str, layout: str) -> BladeGeometry:
    foil = Airfoil.ellipse(1.0)
    chord = SHAPES[shape]
    stations = [Station(float(z), float(chord(z)), foil, twist=0.0, pitch_axis=0.5)
                for z in np.linspace(0.0, LENGTH, 81)]
    return BladeGeometry(stations, layout, 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.5, span_interp="pchip")


@pytest.fixture(scope="module", params=[(s, k) for s in SHAPES for k in ("2D-F-LC-0R", "0A-LC-0R")],
                ids=lambda p: f"{p[0]}-{p[1]}")
def measured(request):
    shape, layout = request.param
    geo = _blade(shape, layout)
    mesh = shell_mesh(geo, h=H)
    return shape, layout, mesh, geo, quality_by_class(mesh, geo)


def test_every_skin_and_web_quad_has_one_class(measured):
    _shape, _layout, mesh, geo, by_class = measured
    classes = curvature_classes(mesh, geo)
    quads = [i for i, e in enumerate(mesh.elements) if len(e) == 4 and mesh.surface[i] in ("skin", "web")]
    assert set(classes[quads]) <= set(CLASSES)
    assert sum(c["count"] for c in by_class.values()) == len(quads)
    assert "unset" not in by_class


def test_the_class_follows_the_surface(measured):
    shape, layout, _mesh, _geo, by_class = measured
    doubly = by_class.get("doubly", {"count": 0})["count"]
    if shape == "cylinder":
        assert doubly == 0
        assert by_class["singly"]["webs"] == 0
    else:
        assert doubly > 500
    if layout == "2D-F-LC-0R":
        assert by_class["flat"]["webs"] > 0  # a web is flat whatever the skin does


def test_each_class_keeps_the_quality_floor_in_space_and_in_the_surface(measured):
    _shape, _layout, _mesh, _geo, by_class = measured
    for name, c in by_class.items():
        assert c["worst"] > WORST, (name, c["worst"])
        assert abs(c["worst_in_surface"] - c["worst"]) < SURFACE_SHARE, name
