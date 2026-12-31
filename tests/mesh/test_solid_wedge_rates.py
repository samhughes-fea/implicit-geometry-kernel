"""Node rates in the trailing-edge wedge of the section solid mesh (BG-274, issue 675).

Where the two skins are pressed into the wedge their layers fill the depth to the
outline's medial axis, so a ply that thickens pushes its neighbours thinner. The checks
compare the rates with meshes built again either side (numerics): a sub-layer's area and
second moment, which do not depend on how nodes slide along a wall.
"""
from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField
from implicit_geometry_kernel.blade.parameters import parameter_value, with_parameter
from implicit_geometry_kernel.mesh import section_solid_mesh

STATIONS = [Station(z, 1.0, Airfoil.naca4("0012"), pitch_axis=0.3) for z in (0.0, 6.0)]
PLY = 4.5e-3


def _geo(edge: str, inner: float = PLY, outer: float = PLY) -> BladeGeometry:
    return BladeGeometry(STATIONS, "0A-LC-0R", inner + outer, pitch_axis=0.3, trailing_edge=edge)


def _mesh(geo: BladeGeometry, z: float, h: float, inner: float = PLY, outer: float = PLY):
    cut = geo.section_at(z)
    return section_solid_mesh(cut, element_size=h, order=2, regions="walls",
                              split={w.label: [inner, outer] for w in cut.walls})


def _moments(mesh, nodes: np.ndarray, sub: int) -> np.ndarray:
    """Area and second moment about y = 0 of one skin sub-layer, corner nodes only."""
    out = np.zeros(2)
    for el, s, kind in zip(mesh.elements, mesh.sublayer, mesh.region_kind):
        if s != sub or kind == "core":
            continue
        p = nodes[np.asarray(el)[: len(el) // 2]]
        x, y = p[:, 0], p[:, 1]
        x1, y1 = np.roll(x, -1), np.roll(y, -1)
        c = x * y1 - x1 * y
        sign = 1.0 if c.sum() >= 0 else -1.0
        out += sign * np.array([c.sum() / 2.0, ((y * y + y * y1 + y1 * y1) * c).sum() / 12.0])
    return out


def _rates(mesh, velocity: np.ndarray, sub: int, e: float = 1e-6) -> np.ndarray:
    X = mesh.nodes[:, :2]
    return (_moments(mesh, X + e * velocity, sub) - _moments(mesh, X - e * velocity, sub)) / (2.0 * e)


@pytest.mark.parametrize("edge", ["medial", "pinch"])
def test_a_pressed_ply_pushes_its_neighbour_thinner(edge):
    """The issue's case: the inner ply's thickness rate, against the mesh built again."""
    geo, d = _geo(edge), 2e-6
    mesh = _mesh(geo, 3.0, 0.02)
    up = _mesh(_geo(edge, inner=PLY + d), 3.0, 0.02, inner=PLY + d)
    down = _mesh(_geo(edge, inner=PLY - d), 3.0, 0.02, inner=PLY - d)
    assert all(np.array_equal(a, b) for a, b in zip(up.elements, down.elements))
    V = sum(mesh.thickness_velocities(k, sublayer=0)[:, :2] for k in sorted(set(mesh.layer)))
    W = (up.nodes - down.nodes)[:, :2] / (2 * d)
    scale = abs(_rates(mesh, W, 0)[0])
    for sub in (0, 1):
        got, want = _rates(mesh, V, sub), _rates(mesh, W, sub)
        # was 2.3 % and 1.9 % of the inner ply's rate, at any element size: now the
        # first-order error of the one element where the wedge starts
        assert abs(got[0] - want[0]) < 0.008 * scale
    assert _rates(mesh, V, 1)[0] < 0.0  # the outer ply loses area to the inner one


@pytest.mark.parametrize("edge", ["medial", "pinch"])
def test_the_medial_axis_stays_where_a_ply_thickens(edge):
    mesh = _mesh(_geo(edge), 3.0, 0.02)
    pressed = (np.nan_to_num(mesh.node_scale, nan=1.0) < 1.0 - 1e-6) & (np.abs(mesh.node_depth_share - 1.0) < 1e-9)
    assert pressed.sum() >= 3
    for key in sorted({k for k in mesh.layer if k.startswith("skin")}):
        for sub in (0, 1):
            assert np.abs(mesh.thickness_velocities(key, sub)[pressed]).max() < 1e-9


@pytest.mark.parametrize("edge", ["medial", "pinch"])
def test_the_wedge_is_placed_on_its_own_field(edge):
    """The depth of a pressed column is read from the field's own outline; on the mesh's field it is the node."""
    geo = _geo(edge)
    mesh = _mesh(geo, 0.0, 0.02)
    placed = mesh.node_positions(BladeField(geo))
    known = np.isfinite(placed).all(axis=1)
    wedge = np.isfinite(mesh.node_wedge_scale) & known
    assert wedge.sum() >= 3
    assert np.abs(placed[wedge] - mesh.nodes[wedge, :2]).max() < 1e-8
    assert np.abs(placed[known] - mesh.nodes[known, :2]).max() < 1e-3  # a pinched tail's tip was 3 cm off
    # a pinched tail's inner nodes have no run, and still a place: a sum over elements stays finite
    assert known[list(mesh.tail)].all()
    assert edge == "medial" or mesh.tail


@pytest.mark.slow
@pytest.mark.parametrize("parameter", ["chord[0]", "skin_thickness"])
def test_blade_parameter_rates_in_the_wedge(parameter):
    """node_velocities: the pressed columns' scale follows the field's outline and stack."""
    geo = _geo("medial")
    mesh = _mesh(geo, 0.0, 0.02)
    V = mesh.node_velocities(BladeField(geo).derivative(parameter))[:, :2]
    p0 = parameter_value(geo, parameter)
    dp = 1e-6 * max(1.0, abs(p0))
    up, down = (_mesh(with_parameter(geo, parameter, p0 + s * dp), 0.0, 0.02) for s in (1, -1))
    assert up.n_nodes == down.n_nodes == mesh.n_nodes
    W = (up.nodes - down.nodes)[:, :2] / (2 * dp)
    for sub in (0, 1):
        got, want = _rates(mesh, V, sub), _rates(mesh, W, sub)
        assert np.all(np.abs(got - want) <= 0.008 * np.abs(want))  # was up to 1.4 %


def test_no_rate_where_the_mesh_switches():
    mesh = dataclasses.replace(_mesh(_geo("pinch"), 3.0, 0.02), rate_switch="the tail's column count changes here")
    with pytest.raises(ValueError, match="column count"):
        mesh.thickness_velocities("skin")
    with pytest.raises(ValueError, match="column count"):
        mesh.node_velocities(BladeField(_geo("pinch")).derivative("chord[0]"))
