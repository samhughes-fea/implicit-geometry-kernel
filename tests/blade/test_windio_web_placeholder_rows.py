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


def test_a_web_with_a_plane_reads_every_row_its_plane_covers():
    """A web's arc table can be coarser than its layers' table: rows at 0.2, 0.5 and 0.8 under
    a plane over 0.2 to 0.8, layers 0 at 0.2 and 0.8. The rule of rows with layers alone kept
    only 0.5, and the web stood still over its whole length."""
    doc = _document("fade")
    s = doc["components"]["blade"]["structure"]
    grid = [0.2, 0.5, 0.8]
    s["anchors"][0]["start_nd_arc"] = {"grid": grid, "values": [0.30, 0.32, 0.34]}
    s["anchors"][0]["end_nd_arc"] = {"grid": grid, "values": [0.70, 0.68, 0.66]}
    s["layers"][1]["thickness"] = {"grid": [0.0, 0.2, 0.3, 0.7, 0.8, 1.0], "values": [0, 0, 0.02, 0.02, 0, 0]}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        geo = blade_from_windio(doc, arc_convention="surface")
    feet = geo.inputs["web_positions"]
    # the feet still lean from row to row, through the rows where the layers are thin
    assert abs(feet(0.25 * LENGTH)[0][0] - feet(0.75 * LENGTH)[0][0]) > 1e-3


def test_dropping_a_row_without_a_plane_is_reported():
    from implicit_geometry_kernel.blade.windio_nd import end_webs_with_their_layers
    from implicit_geometry_kernel.provenance import capture_events

    s = _document("fade")["components"]["blade"]["structure"]
    del s["anchors"][0]["plane_intersection"]
    with capture_events() as record:
        end_webs_with_their_layers(s)
    event, = [e for e in record if e.kind == "fallback" and e.data.get("web") == "web"]
    # the rows at 0.1 and 0.9 lie in the web's taper, outside its rows with layers
    assert event.data["rows"] == pytest.approx([0.1, 0.9])


def _feet_and_events(arc_grid, held_ends, thick_grid, thick):
    """A web at arcs 0.30 / 0.70 under a plane over 0.2 to 0.8, the placeholder 0.45 / 0.55 on
    arc rows outside it at the ends in ``held_ends``; its layers ``thick`` on ``thick_grid``."""
    from implicit_geometry_kernel.provenance import capture_events

    doc = _document("past")
    s = doc["components"]["blade"]["structure"]

    def row(real, held, g):
        outside = (g < 0.2 and "root" in held_ends) or (g > 0.8 and "tip" in held_ends)
        return held if outside else real

    s["anchors"][0]["start_nd_arc"] = {"grid": arc_grid, "values": [row(0.30, 0.45, g) for g in arc_grid]}
    s["anchors"][0]["end_nd_arc"] = {"grid": arc_grid, "values": [row(0.70, 0.55, g) for g in arc_grid]}
    s["layers"][1]["thickness"] = {"grid": thick_grid, "values": thick}
    with warnings.catch_warnings(), capture_events() as record:
        warnings.simplefilter("ignore")
        geo = blade_from_windio(doc, arc_convention="surface")
    return geo.inputs["web_positions"], record


FINE = [0.0, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 1.0]
COARSE = [0.0, 0.2, 0.8, 1.0]


@pytest.mark.parametrize("held_ends", [("root",), ("tip",), ("root", "tip")])
@pytest.mark.parametrize("arc_grid, thick_grid", [(COARSE, FINE), (FINE, COARSE), (FINE, FINE)],
                         ids=["arcs coarser", "layers coarser", "same rows"])
def test_the_web_stands_still_whatever_the_rows(arc_grid, thick_grid, held_ends):
    """The web never moves, whichever table is the coarser and at whichever end the placeholders
    are; it stands over its plane, and the layers running past the plane are reported."""
    thick = [0.0 if g in (0.0, 1.0) else 0.02 for g in thick_grid]
    feet, record = _feet_and_events(arc_grid, held_ends, thick_grid, thick)
    home = np.array(feet(0.5 * LENGTH)[0], float)
    live = [g for g in np.linspace(0.0, 1.0, 201) if feet(g * LENGTH)]
    step = 0.005                                              # the sampling cannot tell the ends closer than this
    assert abs(min(live) - 0.2) < 1.1 * step and abs(max(live) - 0.8) < 1.1 * step
    assert max(float(np.abs(np.array(feet(g * LENGTH)[0]) - home).max()) for g in live) <= 1e-9
    assert any(e.kind == "clamp" and "run past the span" in e.message for e in record)
