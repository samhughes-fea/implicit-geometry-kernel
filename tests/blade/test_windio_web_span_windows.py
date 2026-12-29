"""BG-280: each web index names its own web where another web is outside its span window.

All blades here are synthetic (a NACA 2418 planform written by ``write_windio``).
"""

from __future__ import annotations

import warnings

import numpy as np

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, write_windio
from implicit_geometry_kernel.blade import blade_from_windio
from implicit_geometry_kernel.blade.windio_arc import section_arc_loop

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


def test_a_live_web_aft_of_a_web_that_starts_later_is_built_bg280():
    """BG-280: the fore web starts at 40 % of the span; inboard the aft web was dropped
    in its place, by the fore web's index, and the section had no web at all."""
    geo = _blade(_doc(fore_start=0.4))
    names = {int(w.index): w.name for w in geo.region_graph.webs}
    assert names == {0: "fore", 1: "aft"}
    inboard = geo.section_at(0.2 * SPAN).shell_graph().webs
    assert [r.name for r in inboard] == ["shear_web_1"]  # the aft web, under its own name
    regions = {str(r.name) for r in geo.section_at(0.2 * SPAN).solid_regions()}
    assert "shear_web_1" in regions and "shear_web_0" not in regions
