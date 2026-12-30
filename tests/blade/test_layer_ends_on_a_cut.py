"""A cut where a layer ends has the layers just outboard of it (BG-336)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe
from implicit_geometry_kernel.mesh import assign_layer_extents, section_solid_mesh, shell_mesh
from implicit_geometry_kernel.structure import LayerExtent

CAP = "spar_cap_suction_surface"


def _blade(layout: str = "2D-F-LC-0R") -> BladeGeometry:
    foil = Airfoil.naca4("2424")
    return BladeGeometry([Station(z, 2.0, foil, twist=0.0, pitch_axis=0.3) for z in (0.0, 3.0, 6.0)], layout, 0.004,
                         spar_cap_thickness=0.006, shear_web_thickness=0.004, pitch_axis=0.3)


def _ply(name: str, z0: float, z1: float, host: str = CAP, layer: str | None = None) -> LayerExtent:
    return LayerExtent(name, host, (0.0, 1.0), 0.006, (z0, z1), layer=layer or name)


def _on(geo: BladeGeometry, plies: list[LayerExtent], z: float, host: str = CAP) -> set[tuple[tuple[str, ...], float]]:
    """The stacks on ``host`` in the cut at ``z``: their layer keys and thickness (m)."""
    cut = probe(BladeField(geo), z).layer_assignment(plies)
    return {(keys, round(sum(t), 9)) for h, keys, t in zip(cut.hosts, cut.layers, cut.layer_thicknesses)
            if h.split(":")[0] == host}


@pytest.mark.parametrize("keys", [("one", "two"), ("same", "same")])
def test_where_one_layer_ends_and_the_next_begins_the_cut_has_the_next(keys):
    geo = _blade()
    plies = [_ply("inner", 0.0, 3.0, layer=keys[0]), _ply("outer", 3.0, 6.0, layer=keys[1])]
    assert _on(geo, plies, 3.0 - 1e-6) == {((keys[0],), 0.006)}
    assert _on(geo, plies, 3.0) == _on(geo, plies, 3.0 + 1e-6) == {((keys[1],), 0.006)}
    jet = probe(BladeField(geo), 3.0)
    assert set(jet.point_layers(plies, CAP, 0.5).layers) == {(keys[1],)}


def test_where_every_layer_ends_the_cut_has_none():
    geo = _blade()
    plies = [_ply("a", 0.0, 3.0), _ply("b", 0.0, 3.0)]
    assert _on(geo, plies, 3.0 - 1e-6) == {(("a", "b"), 0.012)}
    assert _on(geo, plies, 3.0) == _on(geo, plies, 3.0 + 1e-6) == {((), 0.0)}


def test_at_the_tip_the_layers_that_end_there_stay():
    geo = _blade()
    assert _on(geo, [_ply("outer", 3.0, 6.0)], 6.0) == {(("outer",), 0.006)}


def test_a_layer_that_ends_with_its_web_stays_where_the_web_ends():
    geo = _blade()
    graph = geo.region_graph
    geo.region_graph = replace(graph, webs=(graph.webs[0], replace(graph.webs[1], z0=1.0, z1=4.0)))
    plies = [_ply("short", 1.0, 4.0, "shear_web_1"), _ply("long", 0.0, 4.0, "shear_web_0")]
    assert _on(geo, plies, 4.0, "shear_web_1") == {(("short",), 0.006)}
    assert _on(geo, plies, 4.0, "shear_web_0") == {((), 0.0)}      # this web goes on


@pytest.mark.parametrize("layout", ["2B-F-LC-0R", "2C-F-LC-0R"])
def test_where_a_web_ends_every_part_of_the_skin_has_the_layers_of_one_side(layout):
    """The skin is cut into bays by the webs, and into fewer where one ends: no bay is bare or has both sides."""
    geo = _blade(layout)
    graph = geo.region_graph
    geo.region_graph = replace(graph, webs=(graph.webs[0], replace(graph.webs[1], z1=4.0)))

    def hosts(z):
        return sorted({r.name for r in geo.section_at(z).shell_graph().loop})

    inboard, outboard = hosts(4.0), hosts(4.0 + 1e-6)
    assert inboard != outboard
    plies = [_ply(f"in_{h}", 0.0, 4.0, h, "in") for h in inboard]
    plies += [_ply(f"out_{h}", 4.0, 6.0, h, "out") for h in outboard]
    cut = probe(BladeField(geo), 4.0).layer_assignment(plies)
    for host, keys in zip(cut.hosts, cut.layers):
        if host in inboard:
            assert keys == (("out",) if host in outboard else ("in",)), host


@pytest.mark.parametrize("bare", [False, True])
def test_the_section_solid_has_one_ply_group_at_the_joint(bare):
    geo = _blade()
    skin = [LayerExtent(f"shell_{h}", h, (0.0, 1.0), 0.004, layer="shell")
            for h in {r.name.split(":")[0] for r in geo.section_at(3.0).shell_graph().loop}]
    plies = [*skin, _ply("one", 0.0, 3.0), _ply("two", 3.0, 6.0)]

    def areas(z):
        source = geo.section_at(z) if bare else probe(BladeField(geo), z)
        mesh = section_solid_mesh(source, element_size=0.05, extents=plies)
        return mesh.region_areas()

    at, past = areas(3.0), areas(3.0 + 1e-6)
    assert at.keys() == past.keys()
    for key, area in past.items():
        assert at[key] == pytest.approx(area, rel=1e-6)


def test_an_element_whose_middle_is_on_the_joint_has_one_layer():
    """Built without the extents, so no row stands on the joint: the element is flagged and has the layer that begins."""
    geo = _blade()
    plies = [_ply("one", 0.0, 3.0), _ply("two", 3.0, 6.0)]
    mesh = shell_mesh(geo, h=0.3, zs=np.linspace(0.0, 6.0, 14))
    on = assign_layer_extents(mesh, geo, plies)
    middle = np.array([np.asarray(mesh.nodes)[list(e), 2].mean() for e in mesh.elements])
    across = [i for i, p in enumerate(mesh.partition) if p == CAP and abs(middle[i] - 3.0) < 1e-9]
    assert across
    for i in across:
        assert on.layers[i] == ("two",) and on.straddles[i]
