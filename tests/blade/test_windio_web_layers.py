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
