"""Fields and node records at a medial trailing edge: the bond's patch and the outline (BG-161, BG-170, BG-171)."""
from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField
from implicit_geometry_kernel.mesh import element_curvature, reference_frames, section_solid_mesh, shell_mesh

BOND = "trailing_edge_bond"
Z = 3.0


@pytest.fixture(scope="module")
def blade():
    af = Airfoil.naca4("0024")
    stations = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.9, af, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge="medial")


@pytest.fixture(scope="module")
def shell(blade):
    return shell_mesh(blade, h=0.1, zs=[2.0, 2.5, 3.0])


@pytest.fixture(scope="module")
def section(blade):
    cut = blade.section_at(Z)
    keys = {k for r in cut.shell_graph().loop for k in r.layers if k.startswith("skin")}
    return section_solid_mesh(cut, element_size=0.03, order=2, split={k: [0.5, 0.5] for k in keys})


def _outer_nodes(mesh):
    """The nodes on the boundary of the mesh that lie on no cavity: the largest ring of free sides."""
    sides: dict = {}
    for el in mesh.elements:
        nc = len(el) // 2
        for i in range(nc):
            a, b = int(el[i]), int(el[(i + 1) % nc])
            sides.setdefault((min(a, b), max(a, b)), []).append((a, b, int(el[nc + i])))
    after = {s[0][0]: s[0][1:] for s in sides.values() if len(s) == 1}
    rings = []
    while after:
        k, ring = next(iter(after)), []
        while k in after:
            b, mid = after.pop(k)
            ring += [k, mid]
            k = b
        rings.append(ring)
    return np.array(max(rings, key=lambda r: np.ptp(mesh.nodes[r], axis=0).max()))


@pytest.mark.parametrize("at", ["nodes", "centroids", "gauss"])
def test_the_bond_has_reference_frames(blade, shell, at):
    """BG-161: the bond is a surface of the blade, so an axis projects onto it."""
    frames = reference_frames(shell, blade, partition=BOND, at=at)
    e1, e3 = frames.frame[:, 0], frames.frame[:, 2]
    assert len(e1) and np.allclose(frames.frame @ frames.frame.transpose(0, 2, 1), np.eye(3))
    assert np.all(e1[:, 2] > 0.99)  # along the span
    assert np.all(np.abs(e3[:, 2]) < 0.1)  # across the section, not out of it


def test_the_bond_elements_have_the_bonds_normal(blade, shell):
    """BG-161: they were given the plane of a rib, normal +z."""
    from implicit_geometry_kernel.mesh.shell.fields import element_normals

    on = np.array([s == BOND for s in shell.surface])
    curv = element_curvature(shell, blade, orient="mesh")
    assert on.any() and "UNSET" not in set(curv["kind"][on])
    cosine = np.einsum("ij,ij->i", curv["normal"][on], element_normals(shell)[on])
    assert np.all(cosine > 0.999)


def test_a_skin_ply_leaves_the_outline_where_it_is(section):
    """BG-170: past the corner of the bond too, where a node has no run of the field."""
    outer = _outer_nodes(section)
    assert section.outline and {k for k, _ in section.outline} <= set(outer.tolist())
    for key in sorted({k for k in section.layer if k.startswith("skin")}):
        for sub in (None, 0, 1):
            V = section.thickness_velocities(key, sub)
            assert np.abs(V[outer]).max() < 1e-9
            assert np.abs(V).max() > 0.5


def test_the_tip_moves_with_the_outline(blade, section):
    """BG-170: for a blade parameter the recorded tip nodes take the outline's own velocity."""
    d = BladeField(blade).derivative("chord[1]")
    V = section.node_velocities(d)
    rate = (d.plus.geo.oml_polyline(Z) - d.minus.geo.oml_polyline(Z))[:, :2] / (2.0 * d.step)
    for k, s in section.outline:
        i = min(int(s), len(rate) - 2)
        assert np.allclose(V[k], rate[i] + (s - i) * (rate[i + 1] - rate[i]), atol=1e-9)


def test_every_node_is_recorded_beside_itself(blade, section):
    """BG-171: a node at the start of the loop was recorded at the far end of its run."""
    placed = section.node_positions(BladeField(blade))
    known = np.isfinite(placed).all(axis=1)
    assert np.abs(placed[known] - section.nodes[known]).max() < 0.003  # one skin thickness
