"""windIO web layers placed as layer extents on the web partitions (decision 0028)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, write_windio
from implicit_geometry_kernel.blade import blade_from_windio, read_windio_outer_shape
from implicit_geometry_kernel.blade.windio_arc import section_arc_loop
from implicit_geometry_kernel.blade.windio_layers import windio_layer_extents
from implicit_geometry_kernel.mesh import assign_layer_extents, shell_mesh
from implicit_geometry_kernel.structure import check_layer_extents

FOIL = Airfoil.naca4("2418")
WEBS = {"fore": 0.25, "aft": 0.60}  # chord fractions of the two webs' feet
SPAN = 6.0


def _outer() -> BladeGeometry:
    stations = [Station(0.0, 2.0, FOIL, pitch_axis=0.3), Station(SPAN, 1.5, FOIL, pitch_axis=0.3)]
    return BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.3)


def _arc_at(geo, z: float, x_target: float, side: str) -> float:
    *_, (x, upper, lower) = geo.interpolate(z)
    pts, arc, i_le = section_arc_loop(np.asarray(x), np.asarray(upper), np.asarray(lower))
    run = slice(0, i_le + 1) if side == "suction" else slice(i_le, len(pts))
    px, s = pts[run, 0], arc[run]
    order = np.argsort(px)
    return float(np.interp(x_target, px[order], s[order]))


def _table(grid, values):
    return {"grid": [float(g) for g in grid], "values": [float(v) for v in values]}


def _layer(name, t, web=None):
    out = {"name": name, "thickness": _table([0, 1], [t, t]),
           "start_nd_arc": _table([0, 1], [0.0, 0.0]), "end_nd_arc": _table([0, 1], [1.0, 1.0])}
    if web:
        out["web"] = web
    return out


@pytest.fixture(scope="module")
def doc() -> dict:
    """A two-web windIO blade (synthetic); each web is a sandwich of three layers."""
    geo = _outer()
    out = write_windio(geo, version="2.0")
    grid = np.linspace(0.0, 1.0, 5)
    webs = [{"name": name,
             "start_nd_arc": _table(grid, [_arc_at(geo, g * SPAN, x, "suction") for g in grid]),
             "end_nd_arc": _table(grid, [_arc_at(geo, g * SPAN, x, "pressure") for g in grid])}
            for name, x in WEBS.items()]
    layers = [_layer("shell", 0.004)]
    for name in WEBS:
        layers += [_layer(f"{name}_skin_a", 0.001, name), _layer(f"{name}_core", 0.010, name),
                   _layer(f"{name}_skin_b", 0.001, name)]
    layers.append(_layer("orphan", 0.001, "no_such_web"))
    out["components"]["blade"]["structure"] = {"webs": webs, "layers": layers}
    return out


@pytest.fixture(scope="module")
def placed(doc):
    geo = blade_from_windio(doc)
    structure = doc["components"]["blade"]["structure"]
    z_of_s = read_windio_outer_shape(doc).z_of_s
    extents, skipped = windio_layer_extents(structure, geo, z_of_s, zs=np.linspace(0.0, SPAN, 7))
    return geo, extents, skipped


def test_each_web_layer_covers_one_web_whole_and_the_webs_differ(placed):
    geo, extents, skipped = placed
    assert skipped == ("orphan",)
    assert check_layer_extents(extents) == []
    webs = {r.name for r in geo.section_at(3.0).shell_graph().webs}
    host = {}
    for e in extents:
        if e.layer == "shell":
            continue
        assert e.host in webs
        host.setdefault(e.layer.split("_")[0], set()).add(e.host)
        t0, t1 = e.t_window(3.0)
        assert (float(t0), float(t1)) == (0.0, 1.0)
    assert all(len(h) == 1 for h in host.values())
    assert host["fore"] != host["aft"]


def test_the_fore_web_layers_sit_on_the_web_farther_from_the_trailing_edge(placed):
    geo, extents, _ = placed
    fore = next(e.host for e in extents if e.layer == "fore_core")
    aft = next(e.host for e in extents if e.layer == "aft_core")
    te = np.asarray(geo.oml_polyline(3.0), float)[0, :2]  # the loop starts at the trailing edge
    d = {r.name: float(np.linalg.norm(np.mean(np.asarray(r.points, float)[:, :2], axis=0) - te))
         for r in geo.section_at(3.0).shell_graph().webs}
    assert d[fore] > d[aft]


def test_on_the_mesh_each_web_element_carries_its_webs_three_layers(placed):
    geo, extents, _ = placed
    mesh = shell_mesh(geo, h=0.4, method="partition", sub_partitions=extents)
    a = assign_layer_extents(mesh, geo, extents)
    on_web = [i for i, s in enumerate(mesh.surface) if s == "web"]
    assert on_web
    for i in on_web:
        keys = a.layers[i]
        assert len(keys) == 3
        assert len({k.split("_")[0] for k in keys}) == 1
        assert sum(a.layer_thicknesses[i]) == pytest.approx(0.012, rel=1e-9)


def _late_web_doc(start: float) -> dict:
    """The two-web blade with the aft web starting at ``start`` of the span (synthetic)."""
    geo = _outer()
    out = write_windio(geo, version="2.0")
    grid = np.linspace(0.0, 1.0, 5)
    webs = []
    for name, x in WEBS.items():
        web = {"name": name,
               "start_nd_arc": _table(grid, [_arc_at(geo, g * SPAN, x, "suction") for g in grid]),
               "end_nd_arc": _table(grid, [_arc_at(geo, g * SPAN, x, "pressure") for g in grid])}
        if name == "aft":
            web["start_nd_span"], web["end_nd_span"] = start, 1.0
        webs.append(web)
    layers = [_layer("shell", 0.004), _layer("aft_core", 0.010, "aft")]
    out["components"]["blade"]["structure"] = {"webs": webs, "layers": layers}
    return out


def test_a_partition_born_between_two_stations_gets_its_layers_from_its_birth():
    """BG-132: the default samples are the blade's stations, here root and tip only."""
    doc = _late_web_doc(0.4)
    geo = blade_from_windio(doc)
    structure = doc["components"]["blade"]["structure"]
    extents, skipped = windio_layer_extents(structure, geo, read_windio_outer_shape(doc).z_of_s)
    assert skipped == ()
    assert check_layer_extents(extents) == []
    inboard = {r.name for r in geo.section_at(1.0).shell_graph().webs}
    outboard = {r.name for r in geo.section_at(5.0).shell_graph().webs}
    (born,) = outboard - inboard
    (e,) = [e for e in extents if e.host == born]
    assert e.layer == "aft_core"
    assert e.z_range == pytest.approx((0.4 * SPAN, SPAN), abs=1e-5)
    mesh = shell_mesh(geo, h=0.4, method="partition", sub_partitions=extents)
    a = assign_layer_extents(mesh, geo, extents)
    on_web = [i for i, p in enumerate(mesh.partition) if p == born]
    assert on_web
    assert all(a.layers[i] == ("aft_core",) for i in on_web)
    skin = [i for i, s in enumerate(mesh.surface) if s == "skin"]
    assert all(a.layers[i] == ("shell",) for i in skin)


def _webs_ending_doc(end: float) -> dict:
    """The two-web blade with both webs ending at ``end`` of the span (synthetic)."""
    geo = _outer()
    out = write_windio(geo, version="2.0")
    grid = np.linspace(0.0, 1.0, 5)
    webs = [{"name": name,
             "start_nd_arc": _table(grid, [_arc_at(geo, g * SPAN, x, "suction") for g in grid]),
             "end_nd_arc": _table(grid, [_arc_at(geo, g * SPAN, x, "pressure") for g in grid]),
             "start_nd_span": 0.0, "end_nd_span": end}
            for name, x in WEBS.items()]
    out["components"]["blade"]["structure"] = {"webs": webs, "layers": [_layer("shell", 0.004)]}
    return out


@pytest.fixture(scope="module")
def webs_ending():
    doc = _webs_ending_doc(0.6)
    geo = blade_from_windio(doc)
    structure = doc["components"]["blade"]["structure"]
    extents, _ = windio_layer_extents(structure, geo, read_windio_outer_shape(doc).z_of_s)
    return geo, extents, shell_mesh(geo, h=0.4, method="partition", sub_partitions=extents)


def test_partitions_that_merge_between_two_stations_keep_their_layers_to_the_merge(webs_ending):
    """BG-132: both webs end at 3.6 m, between the only two stations; every skin
    partition inboard of that once had no layer at all."""
    geo, extents, mesh = webs_ending
    a = assign_layer_extents(mesh, geo, extents)
    skin = [i for i, s in enumerate(mesh.surface) if s == "skin"]
    assert skin
    assert all(a.layers[i] == ("shell",) for i in skin)


def test_an_element_whose_centroid_is_off_its_partition_takes_its_nodes(webs_ending, monkeypatch):
    """BG-136: an element in one station's plane, where partitions merge on a row, has
    its centroid off the mid-surface, so its centroid has no ``t``; its nodes do."""
    from implicit_geometry_kernel.mesh.shell import fields

    geo, extents, mesh = webs_ending
    skin = [i for i, s in enumerate(mesh.surface) if s == "skin"]
    real = fields.element_tz

    def off_centre(m, g):
        t, z = real(m, g)
        t = t.copy()
        t[skin[0]] = np.nan
        return t, z

    monkeypatch.setattr(fields, "element_tz", off_centre)
    a = assign_layer_extents(mesh, geo, extents)
    assert a.layers[skin[0]] == ("shell",)


def _web_layers_end_doc(end: float) -> dict:
    """The two-web blade with the aft web's only layer at zero thickness past ``end`` (synthetic)."""
    geo = _outer()
    out = write_windio(geo, version="2.0")
    grid = np.linspace(0.0, 1.0, 5)
    webs = [{"name": name,
             "start_nd_arc": _table(grid, [_arc_at(geo, g * SPAN, x, "suction") for g in grid]),
             "end_nd_arc": _table(grid, [_arc_at(geo, g * SPAN, x, "pressure") for g in grid])}
            for name, x in WEBS.items()]
    aft = _layer("aft_core", 0.010, "aft")
    aft["thickness"] = _table([0.0, end, end + 0.05, 1.0], [0.010, 0.010, 0.0, 0.0])
    layers = [_layer("shell", 0.004), _layer("fore_core", 0.010, "fore"), aft]
    out["components"]["blade"]["structure"] = {"webs": webs, "layers": layers}
    return out


def test_a_web_ends_where_its_layers_end():
    """BG-142: the aft web's arc tables run to the tip; its layer stops at 0.6 of the span."""
    doc = _web_layers_end_doc(0.6)
    geo = blade_from_windio(doc)
    assert len(geo.section_at(0.5 * SPAN).shell_graph().webs) == 2
    assert len(geo.section_at(0.8 * SPAN).shell_graph().webs) == 1
    structure = doc["components"]["blade"]["structure"]
    assert "end_nd_span" not in structure["webs"][1]  # the file is unchanged
    extents, skipped = windio_layer_extents(structure, geo, read_windio_outer_shape(doc).z_of_s)
    assert skipped == ()
    mesh = shell_mesh(geo, h=0.4, method="partition", sub_partitions=extents)
    a = assign_layer_extents(mesh, geo, extents)
    webs = [i for i, s in enumerate(mesh.surface) if s == "web"]
    assert webs and all(a.layers[i] for i in webs)


def test_a_web_with_no_layers_keeps_its_span():
    from implicit_geometry_kernel.blade.windio_nd import (WEB_END_GAUGE, WEB_END_SHARE,
                                                          end_webs_with_their_layers)

    doc = _web_layers_end_doc(0.6)
    structure = doc["components"]["blade"]["structure"]
    bare = {**structure, "layers": [structure["layers"][0]]}
    assert end_webs_with_their_layers(bare) == bare
    narrowed = end_webs_with_their_layers(structure)
    fore, aft = narrowed["webs"]
    assert "end_nd_span" not in fore
    # the aft layer fades from 10 mm at 0.6 to nothing at 0.65: the web ends where it is
    # the end gauge thick, the smaller of 1 mm and 5 % of its thickest stack (BG-279)
    gauge = min(WEB_END_GAUGE, WEB_END_SHARE * 0.010)
    assert aft["start_nd_span"] == 0.0
    assert aft["end_nd_span"] == pytest.approx(0.6 + 0.05 * (1.0 - gauge / 0.010), rel=1e-12)


@pytest.mark.parametrize("make_doc", [_webs_ending_doc, _web_layers_end_doc])
def test_a_web_end_is_one_mesh_row(make_doc):
    """BG-143: the layers past a web's end once started a solve tolerance after it, so the
    mesh had two rows under a micrometre apart with folded quads between them."""
    doc = make_doc(0.6)
    geo = blade_from_windio(doc)
    structure = doc["components"]["blade"]["structure"]
    extents, _ = windio_layer_extents(structure, geo, read_windio_outer_shape(doc).z_of_s)
    # strict: the row at the end keeps its own section, with the web on it (BG-147)
    mesh = shell_mesh(geo, h=0.4, method="partition", sub_partitions=extents, strict=True)
    rows = np.asarray(mesh.stations)
    # the aft web ends at 0.6 of the span, or (a layer fading to nothing) where it is the end gauge thick
    end = min(w.z1 for w in geo.region_graph.webs)
    assert 0.6 * SPAN <= end < 0.65 * SPAN
    assert np.count_nonzero(np.abs(rows - end) < 1e-3) == 1
    nodes = np.asarray(mesh.nodes, float)
    for quad in (e for e in mesh.elements if len(e) == 4):
        p = nodes[list(quad)]
        normal = np.cross(p[2] - p[0], p[3] - p[1])
        assert min(float(np.cross(p[(k + 1) % 4] - p[k], p[k - 1] - p[k]) @ normal) for k in range(4)) > 0.0
    # the elements past the end are on the partitions there, and carry their layers
    a = assign_layer_extents(mesh, geo, extents)
    past = [i for i, e in enumerate(mesh.elements)
            if mesh.surface[i] == "skin" and nodes[list(e), 2].mean() > 0.6 * SPAN]
    there = {r.name for r in geo.section_at(0.8 * SPAN).shell_graph().loop}
    assert past and {mesh.partition[i] for i in past} <= there
    assert all(a.layers[i] for i in past)


# Linear laws between span samples against the window evaluated at z: the
# panel's edges curve between samples, by about 2e-5 of the loop here.
_WINDOW_TOL = 5e-5


def _part_way_web_with_te_ply():
    """Two webs; the aft one lives from 0.2 to 0.6 of the span, between the only two
    stations, with a trailing-edge ply of fixed arcs beside it."""
    doc = _webs_ending_doc(0.6)
    aft = doc["components"]["blade"]["structure"]["webs"][1]
    aft["start_nd_span"] = 0.2
    ply = {"name": "te_ply", "thickness": _table([0, 1], [0.002, 0.002]),
           "start_nd_arc": _table([0, 1], [0.0, 0.0]), "end_nd_arc": _table([0, 1], [0.08, 0.08])}
    doc["components"]["blade"]["structure"]["layers"].append(ply)
    geo = blade_from_windio(doc)
    structure = doc["components"]["blade"]["structure"]
    extents, _ = windio_layer_extents(structure, geo, read_windio_outer_shape(doc).z_of_s)
    return geo, extents


def test_a_layer_window_jumps_where_a_web_starts_or_ends_part_way():
    """BG-212: the aft web lives from 0.2 to 0.6 of the span, between the only two
    stations. The panel aft of it is one partition on both sides of each change, but
    grows forward where the web is absent, so a trailing-edge ply with fixed arcs covers
    a different share of it there. The ply's window was the inboard one recorded at the
    change and interpolated to the next sample, so it spread over the grown panel."""
    from implicit_geometry_kernel.blade.windio_layers import _windows_on_loop

    geo, extents = _part_way_web_with_te_ply()
    on = [e for e in extents if e.layer == "te_ply"]
    assert on
    # just inside and outside each change, and midway to the stations
    for z in (0.5, 1.15, 1.25, 2.0, 3.55, 3.65, 4.8):
        truth = _windows_on_loop(geo, z, 0.0, 0.08)
        for e in on:
            if e.z_range[0] <= z <= e.z_range[1] and e.host in truth:
                assert tuple(float(v) for v in e.t_window(z)) == pytest.approx(truth[e.host], abs=_WINDOW_TOL), (z, e.host)


def test_a_layer_beside_a_part_way_web_gives_one_mesh_row_at_each_change():
    """BG-212: the window's jump keeps a sample either side of the change inside its
    laws, but its span ends are at the change. Ends at the two samples, a solve
    tolerance apart, made two mesh rows under a micrometre apart with mesh_lines="span"
    (folded cells on a published blade)."""
    import dataclasses

    geo, extents = _part_way_web_with_te_ply()
    span = [dataclasses.replace(e, mesh_lines="span") for e in extents]
    mesh = shell_mesh(geo, h=0.4, method="partition", sub_partitions=span)
    rows = np.asarray(mesh.stations)
    for change in (0.2 * SPAN, 0.6 * SPAN):
        assert np.count_nonzero(np.abs(rows - change) < 1e-3) == 1, change
    assert np.min(np.diff(np.sort(rows))) > 1e-3


@pytest.mark.parametrize("start, end", [([0.0, 0.0], [0.5, 0.5]), ([0.0, 0.2], [1.0, 1.0]), ([1.0, 1.0], [0.5, 0.0])])
def test_a_layer_on_part_of_a_web_is_refused_by_name(start, end):
    """BG-290: it was placed on the whole web, and the web's wall counted it whole."""
    from implicit_geometry_kernel.blade.windio_blade import windio_gauges

    def structure(start, end):
        table = [{"grid": [0.0, 1.0], "values": v} for v in (start, end)]
        web = {"name": "web", "anchors": [{"name": "part", "start_nd_arc": table[0], "end_nd_arc": table[1]}]}
        layer = {"name": "web_skin", "web": "web", "thickness": {"grid": [0.0, 1.0], "values": [0.004, 0.004]},
                 **{h: {"anchor": {"name": "part", "handle": h}} for h in ("start_nd_arc", "end_nd_arc")}}
        return {"webs": [web], "layers": [layer]}

    span = np.array([[0.0, 0.0], [1.0, 10.0]])
    with pytest.raises(ValueError, match="'web_skin' on 'web'"):
        windio_gauges(structure(start, end), span)
    for whole in (([0.0, 0.0], [1.0, 1.0]), ([1.0, 1.0], [0.0, 0.0])):
        assert windio_gauges(structure(*whole), span)["shear_web_thickness"](5.0) == pytest.approx(0.004)
