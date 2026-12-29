"""A layer hosted on a region covers the region's pieces (BG-239, R9.43)."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import trapezoid

from implicit_geometry_kernel.blade import BladeField, probe
from implicit_geometry_kernel.blade.hosts import extents_on, piece_map, region_of
from implicit_geometry_kernel.blade.loft.parallel_cuts import shell_graph_at
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.fields import assign_layer_extents
from implicit_geometry_kernel.structure import AlongDirection, GeodesicFrom, LayerExtent
from tests.test_shell_topology import _09_geo

CAP = "spar_cap_suction_surface_0"


def _run(name, x0, x1):
    return SimpleNamespace(name=name, points=np.array([[x0, 0.0], [x1, 0.0]]))


def test_a_pieces_t_maps_onto_its_region_by_arc_length_whatever_order_the_pieces_are_listed_in():
    runs = [_run("cap:bay_0", 1.0, 4.0), _run("skin:bay_0", 4.0, 9.0), _run("cap:leading_edge", 0.0, 1.0), _run("web", 0.0, 1.0)]
    assert region_of("cap:bay_0") == "cap" and region_of("web") == "web"
    assert piece_map(runs, "cap:leading_edge") == pytest.approx((0.0, 0.25), abs=1e-12)
    assert piece_map(runs, "cap:bay_0") == pytest.approx((0.25, 0.75), abs=1e-12)
    assert piece_map(runs, "cap:trailing_edge") is None


def test_a_layer_given_on_a_piece_stands_for_that_layer_there():
    runs = [_run("cap:leading_edge", 0.0, 1.0), _run("cap:bay_0", 1.0, 4.0)]
    on_region = [LayerExtent("r1", "cap", (0.0, 1.0), 0.001, layer="ply#1"), LayerExtent("r2", "cap", (0.0, 1.0), 0.001, layer="ply#2")]
    on_piece = [LayerExtent("p1", "cap:bay_0", (0.0, 1.0), 0.001, layer="ply#1")]
    got = extents_on({"cap": on_region, "cap:bay_0": on_piece}, runs, "cap:bay_0")
    assert [(e.name, a, b) for e, a, b in got] == [("p1", 0.0, 1.0), ("r2", pytest.approx(0.25), pytest.approx(0.75))]
    assert [e.name for e, _a, _b in extents_on({"cap": on_region}, runs, "cap")] == ["r1", "r2"]


@pytest.fixture(scope="module")
def split_cap():
    """A gallery blade whose suction cap is split by a web's foot along part of the span."""
    geo = _09_geo("2C-F-PA-0R")
    mesh = shell_mesh(geo, h=0.4)
    pieces = [i for i, p in enumerate(mesh.partition) if region_of(p) == CAP and p != CAP]
    assert pieces and any(p == CAP for p in mesh.partition)
    return geo, mesh, pieces


def _area(mesh, i):
    c = np.asarray(mesh.nodes, float)[list(mesh.elements[i])]
    return 0.5 * float(np.linalg.norm(np.cross(c[2] - c[0], c[-1] - c[1])))


def _width(geo, z):
    """The cap's arc length in the section at ``z``, over its pieces or whole."""
    runs = [np.asarray(r.points, float)[:, :2] for r in shell_graph_at(geo, z).loop if region_of(r.name) == CAP]
    return sum(float(np.sum(np.linalg.norm(np.diff(p, axis=0), axis=1))) for p in runs)


def test_a_layer_on_the_cap_reaches_every_element_of_the_caps_pieces(split_cap):
    geo, mesh, pieces = split_cap
    got = assign_layer_extents(mesh, geo, [LayerExtent("ply", CAP, (0.0, 1.0), 0.002)])
    assert all(got.layers[i] == ("ply",) and got.layer_thicknesses[i] == (0.002,) for i in pieces)
    # Given on the pieces as well (the way round the fault before the fix), it is not counted twice.
    names = sorted({mesh.partition[i] for i in pieces})
    both = [LayerExtent("ply", CAP, (0.0, 1.0), 0.002, layer="ply"),
            *(LayerExtent(f"ply on {n}", n, (0.0, 1.0), 0.002, layer="ply") for n in names)]
    twice = assign_layer_extents(mesh, geo, both)
    assert all(twice.layers[i] == ("ply",) and twice.layer_thicknesses[i] == (0.002,) for i in pieces)


def test_a_layer_on_the_whole_cap_is_on_every_element_at_its_share_of_the_cap(split_cap):
    """The cap splits into pieces inside one bay and joins inside the next; no part of its layer is lost (BG-240).

    An identity, element by element: the layer's share is the sum of the element's shares of the cap and
    its pieces (an equations check, to round-off).
    """
    geo, mesh, _pieces = split_cap
    got = assign_layer_extents(mesh, geo, [LayerExtent("ply", CAP, (0.0, 1.0), 0.002)])
    on_cap = [sum(s for name, s in shares if region_of(name) == CAP) for shares in mesh.partition_shares]
    assert sum(1 for shares in mesh.partition_shares if len({n for n, _s in shares if region_of(n) == CAP}) > 1) > 4
    layer = [got.layer_shares[i][0] if got.layers[i] else 0.0 for i in range(len(mesh.elements))]
    assert layer == pytest.approx(on_cap, abs=1e-12)


@pytest.mark.parametrize("window", [(0.0, 0.25), (0.25, 0.75)])
def test_a_layer_on_part_of_the_cap_covers_that_part_of_the_section(split_cap, window):
    """The cap's pieces join inside a bay, so the cap there is on more elements than the pieces' own (BG-240).

    The layer's area over every element of the bay is held against the cap's own area, from 65 cuts of
    the bay: a numerics check. The tolerance is for the cap's taper across one 0.4 m bay, since a share
    is of an element's (t, z) area and the areas here are in metres.
    """
    geo, mesh, pieces = split_cap
    got = assign_layer_extents(mesh, geo, [LayerExtent("ply", CAP, window, 0.002)])
    for bay in sorted({mesh.bay[i] for i in pieces}):
        covered = sum(_area(mesh, i) * got.layer_shares[i][0] for i in range(len(mesh.elements))
                      if mesh.bay[i] == bay and got.layers[i])
        z = np.linspace(mesh.stations[bay] + 1e-6, mesh.stations[bay + 1] - 1e-6, 65)
        section = trapezoid([_width(geo, float(q)) for q in z], z)
        assert covered / section == pytest.approx(window[1] - window[0], abs=0.03)  # R9.25


def test_a_direction_rule_on_the_cap_gives_its_pieces_the_angle_it_gives_them_hosted_on_the_piece(split_cap):
    geo, mesh, pieces = split_cap
    rule = AlongDirection((0.0, 0.0, 1.0), 0.3)
    on_region = assign_layer_extents(mesh, geo, [LayerExtent("ply", CAP, (0.0, 1.0), 0.002, fibre=rule)])
    names = sorted({mesh.partition[i] for i in pieces})
    on_pieces = assign_layer_extents(mesh, geo, [LayerExtent(f"ply on {n}", n, (0.0, 1.0), 0.002, layer="ply", fibre=rule) for n in names])
    got = np.array([on_region.layer_angles[i][0] for i in pieces])
    assert np.isfinite(got).all()
    assert got == pytest.approx(np.array([on_pieces.layer_angles[i][0] for i in pieces]), abs=1e-12)


def test_a_path_rule_on_the_cap_is_refused_where_the_cap_is_in_pieces(split_cap):
    geo, mesh, _pieces = split_cap
    tows = LayerExtent("tow", CAP, (0.0, 1.0), 0.002, fibre=GeodesicFrom(np.radians(10.0), z0=1.0, n_tows=5))
    with pytest.raises(ValueError, match="not carried across the pieces"):
        assign_layer_extents(mesh, geo, [tows])


def test_the_sections_layer_report_reads_a_layer_on_a_skin_at_its_panels():
    geo = _09_geo("2C-F-PA-0R")
    jet = probe(BladeField(geo), 0.5)
    skin = "skin_suction_surface"
    ex = [LayerExtent("ply", skin, (0.0, 1.0), 0.002)]
    report = jet.layer_assignment(ex)
    panels = [k for k, h in enumerate(report.hosts) if region_of(h) == skin]
    assert len({report.hosts[k] for k in panels}) >= 2
    assert all(report.layers[k] == ("ply",) for k in panels)
    assert all(report.layers[k] == () for k in range(len(report.hosts)) if k not in panels)
    assert jet.point_layers(ex, report.hosts[panels[0]], [0.5]).layers == (("ply",),)
