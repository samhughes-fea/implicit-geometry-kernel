"""blade_from_windio chooses caps with ``cap_id`` and the skin gauge with ``skin_id`` (issue #256)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, write_windio
from implicit_geometry_kernel.blade import blade_from_windio
from implicit_geometry_kernel.blade.windio_blade import windio_gauges
from implicit_geometry_kernel.blade.topology import WallRegionGraph
from implicit_geometry_kernel.blade.windio_arc import cap_layer_sides_from_windio_structure

FOIL = Airfoil.naca4("4418")
SPAN = 6.0


def _outer() -> BladeGeometry:
    stations = [Station(0.0, 2.0, FOIL, pitch_axis=0.3), Station(SPAN, 1.5, FOIL, pitch_axis=0.3)]
    return BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.3)


def _table(values) -> dict:
    return {"grid": [0.0, 1.0], "values": [float(v) for v in values]}


def _loop(name: str, t: float) -> dict:
    return {"name": name, "thickness": _table([t, t]),
            "start_nd_arc": _table([0.0, 0.0]), "end_nd_arc": _table([1.0, 1.0])}


def _band(name: str, t: float, lo: float, hi: float, material: str = "glass_ud") -> dict:
    return {"name": name, "material": material, "thickness": _table([t, t]),
            "start_nd_arc": _table([lo, lo]), "end_nd_arc": _table([hi, hi])}


#: a unidirectional ply (E1 about three times E2), a triaxial one and a core: the spar-box
#: rule of ``cap_id="between_webs"`` tells a cap by its material (BG-208)
MATERIALS = [
    {"name": "glass_ud", "orth": 1, "E": [41.6e9, 14.9e9, 14.9e9]},
    {"name": "glass_triax", "orth": 1, "E": [21.8e9, 14.7e9, 14.7e9]},
    {"name": "foam", "orth": 0, "E": 5.0e7},
]


def _doc() -> dict:
    """Caps named by place (``box_ud_*``), a whole-loop gelcoat, skin and lining, and a
    trailing-edge core band that is neither."""
    doc = write_windio(_outer(), version="2.0")
    doc["materials"] = MATERIALS
    doc["components"]["blade"]["structure"] = {
        "webs": [
            {"name": "fore", "start_nd_arc": _table([0.36, 0.36]), "end_nd_arc": _table([0.64, 0.64])},
            {"name": "aft", "start_nd_arc": _table([0.20, 0.20]), "end_nd_arc": _table([0.80, 0.80])},
        ],
        "layers": [
            _loop("gelcoat", 0.0005),
            _loop("skin", 0.002),
            _band("box_ud_suction", 0.015, 0.22, 0.34),
            _band("box_ud_pressure", 0.012, 0.66, 0.78),
            _band("te_core_suction", 0.010, 0.02, 0.18, material="foam"),
            _loop("lining", 0.0008),
            {"name": "fore_biax", "web": "fore", "thickness": _table([0.004, 0.004]),
             "start_nd_arc": _table([0.0, 0.0]), "end_nd_arc": _table([1.0, 1.0])},
        ],
    }
    return doc


def _structure() -> dict:
    return {**_doc()["components"]["blade"]["structure"], "materials": MATERIALS}


def test_caps_not_named_as_caps_are_missed_by_the_name_rule():
    # and the reader says so: the placeholders are not the file's caps (BG-208)
    with pytest.warns(UserWarning, match="5 mm placeholders.*BG-208"):
        geo = blade_from_windio(_doc())
    assert geo._cap_windows_fn is None
    assert geo._inputs["spar_cap_thickness"](3.0) == pytest.approx((0.005, 0.005))  # CAP_FLOOR, a pair (BG-181)


def test_between_webs_keeps_the_place_named_caps_and_each_side():
    z_of_s = np.array([[0.0, 0.0], [1.0, SPAN]])
    sides = cap_layer_sides_from_windio_structure(_structure(), _outer(), z_of_s,
                                                  cap_id="between_webs")
    assert sides == {"box_ud_suction": "suction", "box_ud_pressure": "pressure"}


def test_cap_id_sets_the_gauge_windows_graph_and_layout_together():
    geo = blade_from_windio(_doc(), cap_id="between_webs")
    # each side its own caps, not both sides summed nor the thicker for both (BG-181)
    assert geo._inputs["spar_cap_thickness"](3.0) == pytest.approx((0.015, 0.012))
    windows = geo._cap_windows_fn(3.0)
    assert set(windows) == {"suction", "pressure"}
    rule = geo.spec.cap_placement
    assert rule.side_windows is not None
    assert rule.side_windows[0] == pytest.approx(geo._cap_windows_fn(3.0)["suction"], abs=1e-9)
    assert {a.name for a in geo.region_graph.anchors} >= {"cap_lo", "cap_hi"}
    named = blade_from_windio(_doc(), cap_id=("box_ud_suction", "box_ud_pressure"))
    assert named._cap_windows_fn(3.0)["suction"] == pytest.approx(windows["suction"])


@pytest.mark.filterwarnings("ignore:the file has webs but no layer named")
def test_skin_whole_loop_counts_every_full_loop_layer_but_caps_and_cores():
    by_name = blade_from_windio(_doc())._inputs["skin_thickness"](3.0)
    whole = blade_from_windio(_doc(), skin_id="whole_loop")._inputs["skin_thickness"](3.0)
    assert by_name == pytest.approx(0.002)  # "skin" alone
    assert whole == pytest.approx(0.0005 + 0.002 + 0.0008)
    listed = windio_gauges(_structure(), np.array([[0.0, 0.0], [1.0, SPAN]]),
                           skin_id=("skin", "lining"))["skin_thickness"](3.0)
    assert listed == pytest.approx(0.0028)


def test_a_layer_covers_the_loop_only_where_its_arcs_do():
    structure = _structure()
    structure["layers"].append({"name": "root_wrap", "thickness": _table([0.001, 0.001]),
                                "start_nd_arc": _table([0.0, 0.3]), "end_nd_arc": _table([1.0, 0.7])})
    gauge = windio_gauges(structure, np.array([[0.0, 0.0], [1.0, SPAN]]),
                          skin_id="whole_loop")["skin_thickness"]
    assert gauge(0.0) == pytest.approx(0.0043)
    assert gauge(SPAN) == pytest.approx(0.0033)


def test_an_unknown_skin_rule_is_refused():
    with pytest.raises(ValueError, match="skin_id"):
        windio_gauges(_structure(), np.array([[0.0, 0.0], [1.0, SPAN]]), skin_id="outer")


def test_the_graph_needs_sections_for_between_webs():
    with pytest.raises(ValueError, match="pass geo"):
        WallRegionGraph.from_windio_structure(_structure(), cap_id="between_webs")
    graph = WallRegionGraph.from_windio_structure(_structure(),
                                                  cap_id=("box_ud_suction", "box_ud_pressure"))
    assert {a.name for a in graph.anchors} >= {"cap_lo", "cap_hi"}


def test_a_wall_thinner_than_the_floor_keeps_its_own_gauge():
    """The floors stand in for walls the file gives no layer; a 1 mm skin stays 1 mm."""
    structure = {"webs": [], "layers": [_loop("skin", 0.001)]}
    z_of_s = np.array([[0.0, 0.0], [1.0, SPAN]])
    gauges = windio_gauges(structure, z_of_s)
    assert gauges["skin_thickness"](3.0) == pytest.approx(0.001)
    assert gauges["spar_cap_thickness"](3.0) == pytest.approx((0.005, 0.005))  # no cap layer: CAP_FLOOR
    structure["layers"].append({"name": "tip_skin", "thickness": {"grid": [0.0, 0.5, 1.0],
                                                                  "values": [0.0, 0.0, 0.002]},
                                "start_nd_arc": _table([0.0, 0.0]), "end_nd_arc": _table([1.0, 1.0])})
    only_tip = windio_gauges({"webs": [], "layers": structure["layers"][1:]}, z_of_s)
    assert only_tip["skin_thickness"](0.0) == pytest.approx(0.0025)  # no layer there: SKIN_FLOOR
