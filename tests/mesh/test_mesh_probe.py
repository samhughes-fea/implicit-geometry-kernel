"""The section of a shell mesh in a plane (plan CR11, decision 0041)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import probe_mesh, shell_mesh


@pytest.fixture(scope="module")
def geo():
    st = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
          Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(st, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                         pitch_axis=0.3, trailing_edge="pinch")


@pytest.fixture(scope="module")
def mesh(geo):
    return shell_mesh(geo, h=0.2)


def _ring(mesh, k):
    """Skin and web node ids at station k (rib and tip interiors left out)."""
    sheet = {n for i, e in enumerate(mesh.elements) if mesh.surface[i] in ("skin", "web") for n in e}
    return sorted(set(mesh.station_nodes(k).tolist()) & sheet)


@pytest.mark.parametrize("k", [0, 3, -1])
def test_at_a_station_the_section_is_the_station_nodes(mesh, k):
    z = float(mesh.stations[k])
    section = probe_mesh(mesh, z)
    assert section.at_station
    ends = {int(e[0]) for s in section.segments for e, w in zip(s.edges, s.weights) if w == 0.0}
    assert ends == set(_ring(mesh, k))
    np.testing.assert_array_equal(section.points()[:, 2], z)


def test_between_stations_each_crossed_element_gives_one_segment(mesh):
    z0, z1 = mesh.stations[3], mesh.stations[4]
    z = 0.37 * z0 + 0.63 * z1
    section = probe_mesh(mesh, z)
    assert not section.at_station
    elements = [s.element for s in section.segments]
    assert len(elements) == len(set(elements))
    np.testing.assert_allclose(section.points()[:, 2], z, atol=1e-12)
    assert {s.surface for s in section.segments} == {"skin", "web"}


def test_segments_interpolate_nodal_fields(mesh):
    section = probe_mesh(mesh, 1.111)
    for s in section.segments[:10]:
        np.testing.assert_allclose(s.interpolate(mesh.nodes), s.points, atol=1e-12)


def test_a_tilted_plane(mesh):
    n = np.array([0.0, 0.2, 1.0])
    section = probe_mesh(mesh, origin=[0.0, 0.0, 2.0], normal=n)
    P = section.points()
    assert len(P) and np.abs((P - [0.0, 0.0, 2.0]) @ (n / np.linalg.norm(n))).max() < 1e-12


def test_the_plane_is_given_once(mesh):
    with pytest.raises(ValueError, match="z, or origin"):
        probe_mesh(mesh)


def test_a_quadratic_mesh_is_cut_through_its_corners(geo, mesh):
    from implicit_geometry_kernel.mesh import quadratic_shell_mesh

    quad = quadratic_shell_mesh(mesh, geo)
    z = 0.41 * mesh.stations[2] + 0.59 * mesh.stations[3]
    a, b = probe_mesh(mesh, z), probe_mesh(quad, z)
    assert len(a.segments) == len(b.segments)
    np.testing.assert_allclose(b.points(), a.points(), atol=1e-12)
