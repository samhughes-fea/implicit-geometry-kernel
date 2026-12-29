"""BG-275: a windIO web's gauge is its own layers summed, its sandwich core included.

All blades here are synthetic (a NACA 2418 planform written by ``write_windio``).
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, write_windio
from implicit_geometry_kernel.blade import blade_from_windio, read_windio_outer_shape
from implicit_geometry_kernel.blade.windio_arc import section_arc_loop
from implicit_geometry_kernel.blade.windio_blade import windio_gauges
from implicit_geometry_kernel.blade.windio_layers import windio_layer_extents

FOIL = Airfoil.naca4("2418")
SPAN = 6.0
WEBS = {"fore": 0.25, "aft": 0.60}  # chord fractions of the two webs' feet
# each web a sandwich: two glass skins on a foam core, the fore web's core the thicker
STACKS = {"fore": {"fore_skin_a": 0.001, "fore_foam": 0.020, "fore_skin_b": 0.001},
          "aft": {"aft_skin_a": 0.001, "aft_foam": 0.010, "aft_skin_b": 0.001}}


def _outer() -> BladeGeometry:
    stations = [Station(0.0, 2.0, FOIL, pitch_axis=0.3), Station(SPAN, 1.5, FOIL, pitch_axis=0.3)]
    return BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.3)


def _table(grid, values):
    return {"grid": [float(g) for g in grid], "values": [float(v) for v in values]}


def _arc_at(geo, z: float, x_target: float, side: str) -> float:
    *_, (x, upper, lower) = geo.interpolate(z)
    pts, arc, i_le = section_arc_loop(np.asarray(x), np.asarray(upper), np.asarray(lower))
    run = slice(0, i_le + 1) if side == "suction" else slice(i_le, len(pts))
    px, s = pts[run, 0], arc[run]
    order = np.argsort(px)
    return float(np.interp(x_target, px[order], s[order]))


def _layer(name, t, web=None):
    out = {"name": name, "thickness": _table([0, 1], [t, t]),
           "start_nd_arc": _table([0, 1], [0.0, 0.0]), "end_nd_arc": _table([0, 1], [1.0, 1.0])}
    if web:
        out["web"] = web
    return out


def _doc(*, aft_listed_first: bool = False, fore_start: float | None = None) -> dict:
    geo = _outer()
    out = write_windio(geo, version="2.0")
    grid = np.linspace(0.0, 1.0, 5)
    webs = []
    for name, x in WEBS.items():
        web = {"name": name,
               "start_nd_arc": _table(grid, [_arc_at(geo, g * SPAN, x, "suction") for g in grid]),
               "end_nd_arc": _table(grid, [_arc_at(geo, g * SPAN, x, "pressure") for g in grid])}
        if name == "fore" and fore_start is not None:
            web["start_nd_span"], web["end_nd_span"] = fore_start, 1.0
        webs.append(web)
    if aft_listed_first:
        webs.reverse()
    layers = [_layer("shell", 0.004)]
    for web, stack in STACKS.items():
        layers += [_layer(name, t, web) for name, t in stack.items()]
    layers.append(_layer("orphan_foam", 0.050, "no_such_web"))
    out["components"]["blade"]["structure"] = {"webs": webs, "layers": layers}
    return out


def _blade(doc):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)  # no cap layer: 5 mm placeholder caps
        return blade_from_windio(doc)


@pytest.mark.parametrize("aft_listed_first", [False, True])
def test_each_web_gauge_is_its_own_layers_core_included_leading_edge_first(aft_listed_first):
    structure = _doc(aft_listed_first=aft_listed_first)["components"]["blade"]["structure"]
    gauge = windio_gauges(structure, np.array([[0.0, 0.0], [1.0, SPAN]]))["shear_web_thickness"]
    fore, aft = (sum(STACKS[w].values()) for w in ("fore", "aft"))
    # leading to trailing edge whatever the file's order; the layer on a web the file
    # does not list counts nowhere
    assert gauge(3.0) == pytest.approx((fore, aft), abs=1e-12)


def test_the_web_walls_are_as_thick_as_the_layers_placed_on_them():
    """The fault: 2 mm webs in the geometry under 22 mm and 12 mm of layers."""
    doc = _doc()
    geo = _blade(doc)
    structure = doc["components"]["blade"]["structure"]
    extents, _ = windio_layer_extents(structure, geo, read_windio_outer_shape(doc).z_of_s)
    z = 3.0
    runs = geo.section_at(z).shell_graph().webs
    assert len(runs) == 2
    for run in runs:
        on = [e for e in extents if e.host == run.name]
        stacked = sum(float(e.thickness_at(0.5, z)) for e in on)
        assert stacked > 0.0
        assert float(np.mean(run.thickness)) == pytest.approx(stacked, rel=1e-9)


def test_a_station_without_one_web_gives_the_other_its_own_gauge():
    geo = _blade(_doc(fore_start=0.4))
    inboard = geo.section_at(0.2 * SPAN).shell_graph().webs
    outboard = geo.section_at(0.8 * SPAN).shell_graph().webs
    assert len(outboard) == 2
    assert sorted(float(np.mean(r.thickness)) for r in outboard) == pytest.approx(
        sorted(sum(s.values()) for s in STACKS.values()))
    # inboard the fore web is not there; whatever the station builds, the 22 mm fore
    # gauge is not given to a web that is (and a station of no web builds)
    for r in inboard:
        assert float(np.mean(r.thickness)) == pytest.approx(sum(STACKS["aft"].values()))


def test_with_a_concept_every_web_takes_the_thickest_file_web():
    from implicit_geometry_kernel.blade import BladeConcept

    geo = _blade_with_concept(_doc(), BladeConcept.from_key("2D-F-LC-0R"))
    assert np.ndim(geo._web(3.0)) == 0
    assert geo._web(3.0) == pytest.approx(sum(STACKS["fore"].values()))


def _blade_with_concept(doc, concept):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return blade_from_windio(doc, concept=concept)


def test_a_cut_at_a_web_end_takes_its_last_row_not_the_floor():
    """BG-275 follow-up: with a gauge for each web, a cut on the row where a web's layers
    end, which z -> s puts a round-off past that row, gave the web the 4 mm floor in place
    of its layers (the thickest web's gauge, used before, hid it while another web went on)."""
    structure = _doc()["components"]["blade"]["structure"]
    for layer in structure["layers"]:
        if layer.get("web") == "aft":
            layer["thickness"] = _table([0.0, 0.5], [layer["thickness"]["values"][0]] * 2)
    gauge = windio_gauges(structure, np.array([[0.0, 0.0], [1.0, SPAN]]))["shear_web_thickness"]
    end = 0.5 * SPAN + 1e-12  # a round-off past the row
    assert float(np.interp(end, [0.0, SPAN], [0.0, 1.0])) > 0.5
    assert gauge(end)[1] == pytest.approx(sum(STACKS["aft"].values()), abs=1e-12)
