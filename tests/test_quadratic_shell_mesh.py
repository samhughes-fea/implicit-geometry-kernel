"""Curved second-order shell mesh: 8-node quads and 6-node triangles on the geometry (plan G20)."""

from collections import Counter
from dataclasses import replace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import QuadraticShellMesh, quadratic_shell_mesh, shell_mesh, write_vtu
from implicit_geometry_kernel.mesh.export.vtu import read_vtu_arrays
from implicit_geometry_kernel.mesh.shell.quadratic import (
    _Cuts,
    _place_across,
    _project,
    quad8_derivatives,
    scaled_jacobians,
    tri6_derivatives,
)

def _blade(chord_tip=0.7, twist=5.0, layout="2D-F-LC-1R"):
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, twist=twist, pitch_axis=0.3),
                Station(2.0, chord_tip, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, layout, 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.fixture(scope="module")
def geo():
    return _blade()


@pytest.fixture(scope="module")
def linear(geo):
    return shell_mesh(geo, h=0.25, method="partition")


@pytest.fixture(scope="module")
def curved(linear, geo):
    return quadratic_shell_mesh(linear, geo)


def test_shape_function_derivatives_sum_to_zero_and_reproduce_coordinates():
    for xi, eta in [(0.3, -0.2), (-1.0, 1.0), (0.0, 0.0)]:
        d = quad8_derivatives(xi, eta)
        assert np.allclose(d.sum(axis=1), 0.0)
        nodes = np.array([(-1, -1), (1, -1), (1, 1), (-1, 1), (0, -1), (1, 0), (0, 1), (-1, 0)], float)
        assert np.allclose(d @ nodes, np.eye(2))
    for xi, eta in [(0.2, 0.3), (0.0, 0.0), (1 / 3, 1 / 3)]:
        d = tri6_derivatives(xi, eta)
        assert np.allclose(d.sum(axis=1), 0.0)
        nodes = np.array([(0, 0), (1, 0), (0, 1), (0.5, 0), (0.5, 0.5), (0, 0.5)], float)
        assert np.allclose(d @ nodes, np.eye(2))


def test_corners_are_the_linear_mesh(linear, curved):
    assert isinstance(curved, QuadraticShellMesh)
    n = len(linear.nodes)
    assert curved.n_linear == n
    assert np.array_equal(curved.nodes[:n], linear.nodes)
    assert len(curved.elements) == len(linear.elements)
    for lin, quad in zip(linear.elements, curved.elements):
        assert quad[:len(lin)] == lin
        assert len(quad) == 2 * len(lin)
    assert Counter(curved.element_type) == {"quad8": len(linear.quads), "tri6": len(linear.triangles)}
    assert curved.surface == linear.surface and curved.partition == linear.partition
    assert np.array_equal(curved.thickness, linear.thickness)


def test_one_shared_mid_node_per_edge(linear, curved):
    n = len(linear.nodes)
    use = Counter(i for e in curved.elements for i in e[len(e) // 2:])
    edges = linear.edge_use()
    assert len(use) == len(edges) == len(curved.mid_edge) == len(curved.nodes) - n
    for k, (a, b) in enumerate(curved.mid_edge):
        assert use[n + k] == edges[(int(a), int(b))]
    # each mid-side node lies on the edge it says, in element order
    for conn in curved.elements:
        m = len(conn) // 2
        for k in range(m):
            a, b = conn[k], conn[(k + 1) % m]
            assert tuple(sorted((a, b))) == tuple(curved.mid_edge[conn[m + k] - n])


def test_mid_nodes_lie_on_the_geometry(geo, linear, curved):
    n = len(linear.nodes)
    cuts = _Cuts(geo)
    chord = 1.0
    gain = 0.0
    for k, (a, b) in enumerate(curved.mid_edge):
        p = curved.nodes[n + k]
        users = [i for i, e in enumerate(linear.elements) if a in e and b in e]
        surfaces = {linear.surface[i] for i in users}
        if "skin" in surfaces:
            assert _project(cuts.loop(p[2]), p)[1] < 1e-4 * chord
        for i in users:
            if linear.surface[i] == "web":
                assert _project(np.asarray(cuts.run(p[2], linear.name[i]).points), p)[1] < 1e-4 * chord
        if surfaces <= {"rib", "tip_closure"}:
            assert np.allclose(p, 0.5 * (linear.nodes[a] + linear.nodes[b]))
        gain = max(gain, float(curved.mid_offset[k]))
    # the curved nodes move off the straight edges by a visible amount at the nose
    assert gain > 1e-4
    # "section" only on the medial trailing edge's bond, whose edges along a station
    # go on its mid-line (R9.18)
    bond = {k for e, sf in zip(linear.elements, linear.surface) if sf == "trailing_edge_bond" for k in e}
    for (a, b), method in zip(curved.mid_edge, curved.mid_method):
        assert method in ("patch", "plane") or {int(a), int(b)} <= bond


def test_elements_are_valid(curved):
    jac = scaled_jacobians(curved)
    assert np.all(jac > 0.0)
    assert np.median(jac) > 0.9


def test_curved_skin_area_converges_faster_than_linear():
    geo = _blade(chord_tip=1.0, twist=0.0, layout="2D-F-LC-0R")
    lin = shell_mesh(geo, h=0.25, method="partition")
    quad = quadratic_shell_mesh(lin, geo)
    graph = geo.section_at(1.0).shell_graph()
    ring = np.asarray(graph.loop_polygon(), float)
    exact = float(np.sum(np.linalg.norm(np.diff(ring, axis=0), axis=1))) * 2.0
    g = np.array([-1.0, 1.0]) / np.sqrt(3.0)

    def area(mesh, conn):
        p = mesh.nodes[list(conn)]
        if len(conn) == 4:
            dd = [np.array([[-(1 - e), (1 - e), (1 + e), -(1 + e)], [-(1 - x), -(1 + x), (1 + x), (1 - x)]]) / 4
                  for x in g for e in g]
        else:
            dd = [quad8_derivatives(x, e) for x in g for e in g]
        return sum(float(np.linalg.norm(np.cross(*(d @ p)))) for d in dd)

    skin = [i for i, s in enumerate(lin.surface) if s == "skin"]
    a_lin = sum(area(lin, lin.elements[i]) for i in skin)
    a_quad = sum(area(quad, quad.elements[i]) for i in skin)
    err_lin, err_quad = abs(a_lin - exact) / exact, abs(a_quad - exact) / exact
    assert err_quad < 0.1 * err_lin


def test_an_edge_across_a_bay_takes_the_closest_point_of_the_patch():
    """(R9.40) on a straight curve of length 1: the edge's middle, whatever the mean parameter, or no place."""
    curve = np.column_stack([np.linspace(0.0, 1.0, 257), np.zeros(257), np.full(257, 0.5)])
    a, b = np.array([0.4, 0.0, 0.0]), np.array([0.4, 0.0, 1.0])
    assert _place_across(curve, 0.5, a, b) == pytest.approx(0.4, abs=1e-12)
    assert _place_across(curve, 0.7, a, b) is None  # 0.3 away, over a quarter of the edge


def test_a_mid_side_node_keeps_its_place_where_a_cap_edge_jumps():
    """BG-164 (#538): the curved skin is as good as the linear one through a jump of the cap's edge."""
    from tests.test_shell_topology import _09_geo

    geo = _09_geo("2D-F-LE-0R")
    lin = shell_mesh(geo, h=0.12, zs=[9.7, 9.81641, 9.93612, 10.04])
    curved = quadratic_shell_mesh(lin, geo)
    sheet = np.array([s in ("skin", "web") for s in lin.surface])
    nodes = np.array(curved.nodes)
    nodes[len(lin.nodes):] = lin.nodes[curved.mid_edge].mean(axis=1)
    flat = scaled_jacobians(replace(curved, nodes=nodes))  # the same elements with straight edges
    assert scaled_jacobians(curved)[sheet].min() > flat[sheet].min() - 0.05
    length = np.linalg.norm(np.diff(lin.nodes[curved.mid_edge], axis=1)[:, 0], axis=1)
    assert np.max(curved.mid_offset / length) < 0.1  # on the surface, by the middle of its edge


def test_polygons_are_refused(linear, geo):
    bad = replace(linear, elements=(tuple(range(5)),) + linear.elements[1:])
    with pytest.raises(ValueError, match="polygons"):
        quadratic_shell_mesh(bad, geo)


def test_vtu_writes_quadratic_cells(curved, tmp_path):
    path = tmp_path / "curved.vtu"
    write_vtu(curved, path)
    arrays = read_vtu_arrays(path)
    assert set(np.unique(arrays["types"])) == {22, 23}
    assert len(arrays["Points"]) == len(curved.nodes)
    assert arrays["offsets"][-1] == sum(len(e) for e in curved.elements)
    prov = arrays["_meta"]["provenance"]
    assert prov["order"] == 2 and prov["digest"] == curved.digest()
    assert prov["linear_digest"] == curved.linear.digest()
