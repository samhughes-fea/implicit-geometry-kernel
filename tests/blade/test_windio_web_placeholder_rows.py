"""BG-314: a windIO web holds its place past its last good arc row.

A constant section and a web at constant arcs, so its feet must not move. Its plane runs over
0.2 to 0.8 of the span; the arc rows outside it hold a placeholder. Made up (from the
validation thread's repro).
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from implicit_geometry_kernel.blade import blade_from_windio

LENGTH = 20.0


def _flat(v):
    return {"grid": [0.0, 1.0], "values": [v, v]}


def _document(case: str) -> dict:
    a = np.linspace(0.0, 2.0 * np.pi, 201)
    x, y = 0.5 + 0.5 * np.cos(a), 0.15 * np.sin(a)  # an ellipse
    grid = [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]

    def good(real, held):
        return {"grid": grid, "values": [real if 0.2 <= g <= 0.8 else held for g in grid]}

    anchor = {"name": "web", "start_nd_arc": good(0.30, 0.45), "end_nd_arc": good(0.70, 0.55),
              "plane_intersection": {"side": "both", "defines": ["start_nd_arc", "end_nd_arc"],
                                     "plane_type1": {"anchor_curve": "reference_axis",
                                                     "anchors_nd_grid": [0.0, 1.0], "rotation": 0.0},
                                     "offset": {"grid": [0.2, 0.8], "values": [0.0, 0.0]}}}

    def ref(h):
        return {"anchor": {"name": "web", "handle": h}}

    thick = {"past": _flat(0.02),
             "fade": {"grid": grid, "values": [0.0, 0.0, 0.02, 0.02, 0.02, 0.0, 0.0]}}[case]
    skin = {"name": "skin", "material": "g", "start_nd_arc": _flat(0.0), "end_nd_arc": _flat(1.0),
            "thickness": _flat(0.01)}
    layer = {"name": "web_skin", "web": "web", "material": "g", "start_nd_arc": _flat(0.0),
             "end_nd_arc": _flat(1.0), "thickness": thick}
    return {"windIO_version": "2.1",
            "airfoils": [{"name": "e", "rthick": 0.3, "coordinates": {"x": x.tolist(), "y": y.tolist()}}],
            "materials": [{"name": "g", "orth": 0}],
            "components": {"blade": {
                "reference_axis": {"x": _flat(0.0), "y": _flat(0.0),
                                   "z": {"grid": [0.0, 1.0], "values": [0.0, LENGTH]}},
                "outer_shape": {"airfoils": [{"name": "e", "spanwise_position": s} for s in (0.0, 1.0)],
                                "chord": _flat(2.0), "twist": _flat(0.0), "section_offset_y": _flat(1.0),
                                "rthick": _flat(0.3)},
                "structure": {"anchors": [anchor],
                              "webs": [{"name": "web", "start_nd_arc": ref("start_nd_arc"),
                                        "end_nd_arc": ref("end_nd_arc")}],
                              "layers": [skin, layer]}}}}


@pytest.mark.parametrize("case", ["past", "fade"])
def test_a_web_holds_its_place_past_its_last_good_row(case):
    """``past``: layers on every row, so the web runs to its plane's ends, 5 % of the span past
    its last good row; a foot moved 218 mm. ``fade``: layers fade over the last row, and BG-279
    runs the web on to its end gauge, past the last good row."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        geo = blade_from_windio(_document(case), arc_convention="surface")
    feet = geo.inputs["web_positions"]
    home = np.array(feet(0.5 * LENGTH)[0], float)
    live = [s for s in np.linspace(0.0, 1.0, 401) if feet(s * LENGTH)]
    # the web runs past its last good rows (0.25 and 0.75), to its plane or its end gauge
    assert min(live) < 0.25 and max(live) > 0.75
    worst = max(float(np.abs(np.array(feet(s * LENGTH)[0]) - home).max()) for s in live)
    assert worst <= 1e-9
