"""``cap_id="between_webs"`` finds a keypoint-named file's spar caps by the spar box (BG-208).

The option took any one-sided layer lying between the outermost web feet at any station,
over its whole span, and added the thickness of every such layer. With a third web near
the trailing edge, and caps wider than the box between the spar webs, it took the aft
sandwich panels and the triaxial plies over the cap, and missed a cap. A cap is now a
unidirectional layer in the web box that holds the most unidirectional thickness on both
sides, at every station; where the file cannot say, the reader raises.
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, write_windio
from implicit_geometry_kernel.blade import blade_from_windio
from implicit_geometry_kernel.blade.windio_arc import (cap_layer_sides_from_windio_structure,
                                                      web_feet_fn_from_windio_structure)
from implicit_geometry_kernel.blade.windio_nd import end_webs_with_their_layers

FOIL = Airfoil.naca4("4418")
SPAN = 6.0
#: the cap's and the triaxial ply's thicknesses, and the aft panel's skins and core
CAP, TRIAX, PANEL_UD, CORE = 0.030, 0.002, 0.006, 0.020
MATERIALS = [
    {"name": "glass_ud", "orth": 1, "E": [41.6e9, 14.9e9, 14.9e9]},
    {"name": "glass_triax", "orth": 1, "E": [21.8e9, 14.7e9, 14.7e9]},
    {"name": "balsa", "orth": 0, "E": 5.0e7},
]


def _outer() -> BladeGeometry:
    stations = [Station(0.0, 2.0, FOIL, pitch_axis=0.3), Station(SPAN, 1.5, FOIL, pitch_axis=0.3)]
    return BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.3)


def _table(values) -> dict:
    return {"grid": [0.0, 1.0], "values": [float(v) for v in values]}


def _band(name, material, t, lo, hi) -> dict:
    return {"name": name, "material": material, "thickness": _table([t, t]),
            "start_nd_arc": _table([lo, lo]), "end_nd_arc": _table([hi, hi])}


def _panel(prefix, lo, hi, ud=PANEL_UD):
    return [_band(f"{prefix}_uniax", "glass_ud", ud, lo, hi),
            _band(f"{prefix}_triax", "glass_triax", TRIAX, lo, hi),
            _band(f"{prefix}_balsa", "balsa", CORE, lo, hi)]


def _doc(pressure_aft_ud=PANEL_UD, materials=True) -> dict:
    """Three webs; the caps, wider than the box of the two spar webs, and the aft panels
    are named by keypoint pair, as a file drawn from keypoints names them."""
    doc = write_windio(_outer(), version="2.0")
    if materials:
        doc["materials"] = MATERIALS
    web = lambda name, a, b: {"name": name, "start_nd_arc": _table([a, a]),  # noqa: E731
                              "end_nd_arc": _table([b, b])}
    doc["components"]["blade"]["structure"] = {
        "webs": [web("fore", 0.40, 0.60), web("rear", 0.25, 0.75), web("te", 0.10, 0.90)],
        "layers": [
            _band("kp_a_b_uniax", "glass_ud", CAP, 0.22, 0.43),
            _band("kp_a_b_triax", "glass_triax", TRIAX, 0.22, 0.43),
            _band("kp_c_d_uniax", "glass_ud", CAP, 0.57, 0.78),
            _band("kp_c_d_triax", "glass_triax", TRIAX, 0.57, 0.78),
            *_panel("kp_e_a", 0.05, 0.22),
            *_panel("kp_d_f", 0.78, 0.95, ud=pressure_aft_ud),
        ],
    }
    return doc


def test_the_caps_are_the_unidirectional_layers_of_the_spar_box():
    structure = {**_doc()["components"]["blade"]["structure"], "materials": MATERIALS}
    sides = cap_layer_sides_from_windio_structure(
        structure, _outer(), np.array([[0.0, 0.0], [1.0, SPAN]]), cap_id="between_webs")
    # neither the triaxial ply over the cap nor the aft panels, which lie between the
    # outermost webs too
    assert sides == {"kp_a_b_uniax": "suction", "kp_c_d_uniax": "pressure"}


def test_the_gauge_and_windows_are_the_caps_alone():
    geo = blade_from_windio(_doc(), cap_id="between_webs")
    assert geo._inputs["spar_cap_thickness"](3.0) == pytest.approx((CAP, CAP))
    windows = geo._cap_windows_fn(3.0)
    named = blade_from_windio(_doc(), cap_id=("kp_a_b_uniax", "kp_c_d_uniax"))
    for side in ("suction", "pressure"):
        assert windows[side] == pytest.approx(named._cap_windows_fn(3.0)[side])


def test_sides_in_different_boxes_raise_and_say_what_was_found():
    # the pressure side's aft panel now holds more unidirectional thickness than its cap
    with pytest.raises(ValueError, match=r"different web boxes.*suction: box 0: kp_a_b_uniax.*cap_id=\["):
        blade_from_windio(_doc(pressure_aft_ud=2 * CAP), cap_id="between_webs")


def test_without_materials_the_reader_asks_for_the_cap_names():
    with pytest.raises(ValueError, match=r"needs the file's materials.*cap_id=\["):
        blade_from_windio(_doc(materials=False), cap_id="between_webs")


def test_no_cap_found_between_the_webs_warns():
    # BG-219: with isotropic materials alone no layer passes for a spar cap, and the
    # reader built placeholder caps without a word
    doc = _doc()
    doc["materials"] = [{"name": m["name"], "orth": 0, "E": 7.0e10} for m in MATERIALS]
    with pytest.warns(UserWarning, match=r'cap_id="between_webs" found no spar cap.*cap_id=\['):
        blade_from_windio(doc, cap_id="between_webs")


def test_caps_found_between_the_webs_do_not_warn(recwarn):
    blade_from_windio(_doc(), cap_id="between_webs")
    assert not [w for w in recwarn if "found no spar cap" in str(w.message)]


def _te_web_with_placeholder_rows() -> dict:
    """The three-web file with the trailing-edge web's layers tapering from nothing at the
    root row, where its arc tables hold a placeholder inside the spar box, as a file
    written by a tool that lists every web on every row."""
    doc = _doc()
    s = doc["components"]["blade"]["structure"]
    grid = [0.0, 0.2, 1.0]
    s["webs"][2] = {"name": "te", "start_nd_arc": {"grid": grid, "values": [0.35, 0.10, 0.10]},
                    "end_nd_arc": {"grid": grid, "values": [0.65, 0.90, 0.90]}}
    s["layers"].append({"name": "te_web_balsa", "material": "balsa", "web": "te",
                        "thickness": {"grid": grid, "values": [0.0, CORE, CORE]}})
    for layer in s["layers"]:
        if layer["name"].startswith(("kp_a_b", "kp_c_d")):
            # rows inside the web's taper, where the cap check looks at the webs
            for key in ("start_nd_arc", "end_nd_arc", "thickness"):
                v = layer[key]["values"][0]
                layer[key] = {"grid": [0.0, 0.05, 0.1, 1.0], "values": [v] * 4}
    return doc


def test_a_web_in_its_taper_stands_where_its_layers_put_it():
    """BG-279 regression: a web kept to its end gauge stood, in its taper, between its last
    row with layers and a row where the file gives it none, so its feet were drawn towards
    that row's placeholder, into the spar box, and the caps changed box (BG-208 refused the
    file). A web's position is read only from its rows with layers."""
    doc = _te_web_with_placeholder_rows()
    structure = end_webs_with_their_layers(doc["components"]["blade"]["structure"])
    feet = web_feet_fn_from_windio_structure(structure, _outer(), np.array([[0.0, 0.0], [1.0, SPAN]]))
    # the web stands in its taper (from 1 % of the span), at its first row's place
    assert len(feet(0.02 * SPAN)) == 3
    assert feet(0.05 * SPAN)[-1] == pytest.approx(feet(0.2 * SPAN)[-1], abs=1e-12)
    geo = blade_from_windio(doc, cap_id="between_webs")
    assert geo._inputs["spar_cap_thickness"](3.0) == pytest.approx((CAP, CAP))
