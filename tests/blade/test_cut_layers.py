"""Layer extents on a section: per mid-surface segment keys and thicknesses (decision 0028), read on the jet."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, host_width, probe
from implicit_geometry_kernel.structure import Inset
from implicit_geometry_kernel.mesh import assign_layer_extents, shell_mesh
from implicit_geometry_kernel.structure import LayerExtent


@pytest.fixture(scope="module")
def geo():
    stations = [Station(0.0, 1.0, Airfoil.naca4("2424"), pitch_axis=0.3),
                Station(5.0, 0.6, Airfoil.naca4("2418"), pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02,
                         shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.fixture(scope="module")
def fld(geo):
    return BladeField(geo)


@pytest.fixture(scope="module")
def extents(geo):
    graph = geo.section_at(2.0).shell_graph()
    out = [LayerExtent(f"shell@{r.name}", r.name, (0.0, 1.0), 0.004, position=1.0, layer="shell")
           for r in graph.loop]
    cap = next(r.name for r in graph.loop if r.name.startswith("spar_cap_suction"))
    # a cap ply over the middle 60 % of the cap host, stopping at z = 3
    out.append(LayerExtent("ud", cap, (0.2, 0.8), 0.010, z_range=(0.0, 3.0), position=0.0))
    out += [LayerExtent(f"web@{r.name}", r.name, (0.0, 1.0), 0.006, layer="web_biax") for r in graph.webs]
    return out, cap


def test_every_skin_segment_carries_the_shell_and_webs_their_own_layer(geo, fld, extents):
    ext, _ = extents
    cut = probe(fld, 2.0)
    a = cut.layer_assignment(ext)
    segs = cut.mid_surface().segments
    assert len(a.layers) == len(segs)
    for seg, keys in zip(segs, a.layers):
        if seg.kind == "web":
            assert keys == ("web_biax",)
        else:
            assert "shell" in keys and "web_biax" not in keys


def test_the_cap_ply_sits_inside_the_shell_and_its_volume_matches_its_band(geo, fld, extents):
    ext, cap = extents
    z = 2.0
    cut = probe(fld, z)
    a = cut.layer_assignment(ext)
    length = cut.mid_surface().length
    on = [i for i, keys in enumerate(a.layers) if "ud" in keys]
    assert on and all(a.hosts[i] == cap for i in on)
    assert all(a.layers[i] == ("ud", "shell") for i in on)
    area = sum(length[i] * a.layer_thicknesses[i][0] for i in on)
    band = 0.6 * float(host_width(geo, cap, z)) * 0.010
    assert area == pytest.approx(band, rel=1e-4)  # R6.2: band area of a polyline mid-surface


def test_the_cap_ply_is_gone_past_its_span_window(geo, fld, extents):
    ext, _ = extents
    cut = probe(fld, 4.0)
    a = cut.layer_assignment(ext)
    assert not any("ud" in keys for keys in a.layers)


def test_a_segment_crossed_by_an_edge_is_flagged_and_carries_its_share(geo, fld, extents):
    ext, _ = extents
    a = probe(fld, 2.0).layer_assignment(ext)
    partial = [s for shares in a.layer_shares for s in shares if s < 1.0 - 1e-9]
    assert a.straddles.any() and partial
    assert all(0.0 < s < 1.0 for s in partial)


def test_the_cut_and_the_mesh_agree_on_the_keys_of_each_host(geo, fld, extents):
    ext, _ = extents
    mesh = shell_mesh(geo, h=0.2, method="partition", sub_partitions=ext)
    m = assign_layer_extents(mesh, geo, ext)
    nodes = np.asarray(mesh.nodes)
    z = 1.5
    a = probe(fld, z).layer_assignment(ext)
    for host in set(a.hosts):
        on_cut = {k for i, h in enumerate(a.hosts) if h == host for k in a.layers[i]}
        rows = [i for i, p in enumerate(mesh.partition) if p == host
                and abs(nodes[list(mesh.elements[i]), 2].mean() - z) < 0.2]
        on_mesh = {k for i in rows for k in m.layers[i]}
        assert on_cut == on_mesh, host



def test_an_inset_extent_whose_span_window_misses_the_section_is_left_out():
    # #288: an Inset end was resolved before the span filter, so a ply that stops
    # inboard of the section raised instead of being left out.
    geo = BladeGeometry([Station(0.0, 1.0, Airfoil.naca4("2424"), pitch_axis=0.3),
                         Station(3.0, 0.7, Airfoil.naca4("2418"), pitch_axis=0.3)],
                        "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02, shear_web_thickness=0.004,
                        pitch_axis=0.3, trailing_edge="pinch")
    h = "spar_cap_suction_surface"
    short = LayerExtent("a", h, (Inset("start", 0.01), Inset("end", 0.01)), 0.001, z_range=(0.0, 1.0), layer="a")
    long_ = LayerExtent("b", h, (0.0, 1.0), 0.001, z_range=(0.0, 3.0), layer="b")
    fld = BladeField(geo)
    inboard = probe(fld, 0.5).layer_assignment([short, long_])
    outboard = probe(fld, 2.0).layer_assignment([short, long_])
    assert any("a" in keys for keys in inboard.layers)
    assert not any("a" in keys for keys in outboard.layers)
    assert any("b" in keys for keys in outboard.layers)
