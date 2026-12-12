"""Closure checks for the span position past the door (decision 0044, issue to follow #282).

Past the door the span position is the reference axis's arc length ``s``; ``z`` is an
input format. The laminate frame E takes its first axis from the axis tangent ``d3``
projected onto the element, so on a bent blade the ply reference follows the axis. On a
straight axis ``d3`` is ``+z`` and nothing changes.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import reference_axis
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.frames import element_axes

FOIL = Airfoil.naca4("0018")
OFFSETS = {"straight": lambda z: (0.0, 0.0), "flapwise": lambda z: (0.0, 0.05 * z * z)}


def _mesh(offset):
    stations = [Station(float(z), 1.0, FOIL, pitch_axis=0.3, offset=tuple(offset(z)))
                for z in np.linspace(0.0, 4.0, 9)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.3, span_interp="pchip", trailing_edge="pinch")
    return geo, shell_mesh(geo, h=0.15)


def _misalignment(offset):
    """Largest angle in degrees between E's e1 and the projected axis tangent on skin and web elements."""
    geo, mesh = _mesh(offset)
    axes = element_axes(mesh, geo)
    nodes = np.asarray(mesh.nodes, float)
    keep = [i for i, kind in enumerate(mesh.surface) if kind in ("skin", "web")]
    z = np.array([nodes[list(mesh.elements[i]), 2].mean() for i in keep])
    tangent = np.asarray(reference_axis(geo).tangent(list(z)), float)
    e1, e3 = np.asarray(axes.e1, float)[keep], np.asarray(axes.e3, float)[keep]
    projected = tangent - np.sum(tangent * e3, axis=1)[:, None] * e3
    projected /= np.linalg.norm(projected, axis=1)[:, None]
    cos = np.clip(np.abs(np.sum(e1 * projected, axis=1)), 0.0, 1.0)
    return float(np.degrees(np.arccos(cos.min())))


def test_on_a_straight_axis_e1_is_the_projected_tangent():
    assert _misalignment(OFFSETS["straight"]) == pytest.approx(0.0, abs=1e-6)


@pytest.mark.xfail(strict=True, reason="decision 0044: E's e1 is +z projected, not the axis tangent d3 (plan G3)")
def test_on_a_bent_axis_e1_is_the_projected_tangent():
    assert _misalignment(OFFSETS["flapwise"]) == pytest.approx(0.0, abs=1e-6)
