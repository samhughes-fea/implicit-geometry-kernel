"""Shell vertex tracking and web-foot errors on the template strips."""


import numpy as np

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.extract.curves import locate_shell_vertex
from implicit_geometry_kernel.mesh.gmsh import junction_web_errors


def _geo():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0012"), pitch_axis=0.3),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004, pitch_axis=0.3)


def test_locate_shell_vertex_tracks_te():
    geo = _geo()
    zs = np.linspace(0.0, 10.0, 6)
    pts = locate_shell_vertex(geo, ("TE", "suction"), zs)
    assert len(pts) == 6
    jumps = np.linalg.norm(np.diff(pts[:, :2], axis=0), axis=1)
    assert float(np.max(jumps)) < 0.5


def test_junction_web_errors_are_small():
    geo = _geo()
    assert junction_web_errors(geo, np.linspace(0.0, 10.0, 5), n_chord=4) < 0.05
