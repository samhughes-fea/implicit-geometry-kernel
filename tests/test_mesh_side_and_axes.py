"""ShellMesh.side, station node sets and per-element axes (consumer gaps CG-side, CG-station-nodes, CG-element-axes)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.frames import chord_directions, element_axes
from implicit_geometry_kernel.mesh.shell.invariants import check_shell_mesh


@pytest.fixture(scope="module")
def blade():
    stations = [
        Station(0.0, 1.0, Airfoil.naca4("2424"), twist=8.0, pitch_axis=0.3),
        Station(5.0, 0.6, Airfoil.naca4("2418"), twist=2.0, pitch_axis=0.3),
    ]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02,
                        shear_web_thickness=0.004, pitch_axis=0.3)
    return geo, shell_mesh(geo, h=0.25, method="partition")


def test_every_skin_element_has_a_side_and_no_other_does(blade):
    _geo, mesh = blade
    assert len(mesh.side) == len(mesh.elements)
    skin = [i for i, s in enumerate(mesh.surface) if s == "skin"]
    assert {mesh.side[i] for i in skin} == {"suction_surface", "pressure_surface"}
    assert all(mesh.side[i] == "" for i, s in enumerate(mesh.surface) if s != "skin")
    # A cap partition lies on one side, named for it.
    for i in skin:
        p = mesh.partition[i]
        if "suction" in p:
            assert mesh.side[i] == "suction_surface"
        if "pressure" in p:
            assert mesh.side[i] == "pressure_surface"
    assert not [m for m in check_shell_mesh(mesh) if "side" in m]


def test_suction_side_lies_above_the_pressure_side(blade):
    _geo, mesh = blade
    nodes = np.asarray(mesh.nodes)
    ys = {side: [] for side in ("suction_surface", "pressure_surface")}
    for i, side in enumerate(mesh.side):
        if side:
            ys[side].append(nodes[list(mesh.elements[i]), 1].mean())
    assert np.mean(ys["suction_surface"]) > np.mean(ys["pressure_surface"])


def test_side_invariant_catches_a_wrong_entry(blade):
    from dataclasses import replace

    _geo, mesh = blade
    web = next(i for i, s in enumerate(mesh.surface) if s == "web")
    bad = list(mesh.side)
    bad[web] = "suction_surface"
    assert [m for m in check_shell_mesh(replace(mesh, side=tuple(bad))) if "unknown side" in m]


def test_station_nodes_are_the_root_and_tip_rings(blade):
    _geo, mesh = blade
    nodes = np.asarray(mesh.nodes)
    root, tip = mesh.station_nodes(0), mesh.station_nodes(-1)
    assert len(root) and len(tip)
    assert np.allclose(nodes[root, 2], mesh.stations[0])
    assert np.allclose(nodes[tip, 2], mesh.stations[-1])
    # Every node of the root ring is used by a skin or web element.
    used = {k for e in mesh.elements for k in e}
    assert set(root.tolist()) <= used
    assert not set(root.tolist()) & set(tip.tolist())


def test_element_axes_run_along_span_on_walls_and_along_chord_flat(blade):
    geo, mesh = blade
    ax = element_axes(mesh, geo)
    n = len(mesh.elements)
    assert ax.e1.shape == (n, 3) and ax.edge_angle.shape == (n,)
    assert np.allclose(np.linalg.norm(ax.e1, axis=1), 1.0)
    assert np.allclose(np.einsum("ij,ij->i", ax.e1, ax.e3), 0.0, atol=1e-12)
    walls = np.array([s in ("skin", "web") for s in mesh.surface])
    assert not ax.fallback[walls].any()
    assert np.all(ax.e1[walls, 2] > 0.5)  # +z projected: the span
    flat = np.array([s in ("rib", "tip_closure") for s in mesh.surface])
    if flat.any():
        assert ax.fallback[flat].all()
        z = np.array([np.asarray(mesh.nodes)[list(mesh.elements[i]), 2].mean() for i in np.flatnonzero(flat)])
        assert np.allclose(np.abs(np.einsum("ij,ij->i", ax.e1[flat], chord_directions(geo, z))), 1.0)


def test_edge_angle_rotates_the_first_edge_onto_e1(blade):
    _geo, mesh = blade
    ax = element_axes(mesh)
    nodes = np.asarray(mesh.nodes)
    for i in range(0, len(mesh.elements), 37):
        e = mesh.elements[i]
        n = ax.e3[i]
        d = nodes[e[1]] - nodes[e[0]]
        d -= d.dot(n) * n
        d /= np.linalg.norm(d)
        c, s = np.cos(ax.edge_angle[i]), np.sin(ax.edge_angle[i])
        rotated = c * d + s * np.cross(n, d)  # Rodrigues about n, d normal to n
        assert np.allclose(rotated, ax.e1[i], atol=1e-10)
