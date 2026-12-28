"""A windIO blade's cap gauge is each side's own caps, not the two sides added (BG-181).

A file gives a suction and a pressure cap as separate layers. Each side's gauge is
that side's cap layers added (a cap of two materials is still their sum), the two
sides are kept apart where they differ, and a layer counts only over its own grid.
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, write_windio
from implicit_geometry_kernel.blade import blade_from_windio
from implicit_geometry_kernel.blade.windio_blade import CAP_FLOOR, windio_gauges

FOIL = Airfoil.naca4("4418")
Z_MID = 3.0
Z_OF_S = np.array([[0.0, 0.0], [1.0, 6.0]])


def _table(values, grid=(0.0, 1.0)) -> dict:
    return {"grid": [float(g) for g in grid], "values": [float(v) for v in values]}


def _cap(name, t, lo, hi, grid=(0.0, 1.0)) -> dict:
    return {"name": name, "thickness": _table([t] * len(grid), grid),
            "start_nd_arc": _table([lo, lo]), "end_nd_arc": _table([hi, hi])}


def _doc(*caps) -> dict:
    outer = BladeGeometry([Station(0.0, 2.0, FOIL, pitch_axis=0.3), Station(6.0, 1.5, FOIL, pitch_axis=0.3)],
                          "0A-LC-0R", 0.004, pitch_axis=0.3)
    doc = write_windio(outer, version="2.0")
    doc["components"]["blade"]["structure"] = {
        "webs": [{"name": "fore", "start_nd_arc": _table([0.36, 0.36]), "end_nd_arc": _table([0.64, 0.64])},
                 {"name": "aft", "start_nd_arc": _table([0.20, 0.20]), "end_nd_arc": _table([0.80, 0.80])}],
        "layers": [{"name": "skin", "thickness": _table([0.004, 0.004]),
                    "start_nd_arc": _table([0.0, 0.0]), "end_nd_arc": _table([1.0, 1.0])}, *caps],
    }
    return doc


def _cap_walls(geo, z):
    return {w.side: w.thickness for w in geo.section_at(z).walls_of("cap")}


def test_the_gauge_is_one_side_not_the_two_sides_added():
    doc = _doc(_cap("Spar_Cap_SS", 0.012, 0.22, 0.34), _cap("Spar_Cap_PS", 0.012, 0.66, 0.78))
    assert blade_from_windio(doc)._cap(Z_MID) == pytest.approx((0.012, 0.012))
    structure = doc["components"]["blade"]["structure"]
    assert windio_gauges(structure, Z_OF_S)["spar_cap_thickness"](Z_MID) == pytest.approx((0.012, 0.012))
    named = blade_from_windio(doc, cap_id=["Spar_Cap_SS", "Spar_Cap_PS"])
    assert named._cap(Z_MID) == pytest.approx((0.012, 0.012))


def test_a_cap_of_two_layers_on_one_side_is_their_sum():
    doc = _doc(_cap("Spar_Cap_SS_carbon", 0.008, 0.22, 0.34), _cap("Spar_Cap_SS_glass", 0.004, 0.22, 0.34),
               _cap("Spar_Cap_PS", 0.012, 0.66, 0.78))
    assert blade_from_windio(doc)._cap(Z_MID) == pytest.approx((0.012, 0.012))


def test_sides_that_differ_keep_their_own_gauge():
    doc = _doc(_cap("Spar_Cap_SS", 0.012, 0.22, 0.34), _cap("Spar_Cap_PS", 0.008, 0.66, 0.78))
    assert _cap_walls(blade_from_windio(doc), Z_MID) == pytest.approx({"suction": 0.012, "pressure": 0.008})
    structure = doc["components"]["blade"]["structure"]
    assert windio_gauges(structure, Z_OF_S)["spar_cap_thickness"](Z_MID) == pytest.approx((0.012, 0.008))


def test_a_layer_counts_only_over_its_own_grid():
    late = (0.5, 1.0)
    structure = _doc(_cap("Spar_Cap_SS", 0.012, 0.22, 0.34, late),
                     _cap("Spar_Cap_PS", 0.012, 0.66, 0.78, late))["components"]["blade"]["structure"]
    gauge = windio_gauges(structure, Z_OF_S)["spar_cap_thickness"]
    assert gauge(0.25 * 6.0) == (CAP_FLOOR, CAP_FLOOR)
    assert gauge(0.75 * 6.0) == pytest.approx((0.012, 0.012))
    # a skin layer that ends inboard is not carried to the tip
    structure["layers"].append({"name": "skin_root", "thickness": _table([0.002, 0.002], (0.0, 0.3)),
                                "start_nd_arc": _table([0.0, 0.0]), "end_nd_arc": _table([1.0, 1.0])})
    skin = windio_gauges(structure, Z_OF_S)["skin_thickness"]
    assert skin(0.1 * 6.0) == pytest.approx(0.006)
    assert skin(0.75 * 6.0) == pytest.approx(0.004)


def test_the_gauge_is_a_pair_everywhere_and_a_given_thickness_stays_one_number():
    one_side = _doc(_cap("Spar_Cap_SS", 0.012, 0.22, 0.34))["components"]["blade"]["structure"]
    gauge = windio_gauges(one_side, Z_OF_S)["spar_cap_thickness"]
    assert gauge(Z_MID) == pytest.approx((0.012, CAP_FLOOR))  # the floor stands in for no layer
    neither = _doc()["components"]["blade"]["structure"]
    assert windio_gauges(neither, Z_OF_S)["spar_cap_thickness"](Z_MID) == (CAP_FLOOR, CAP_FLOOR)
    given = BladeGeometry([Station(0.0, 2.0, FOIL), Station(6.0, 1.5, FOIL)], "2D-F-LC-0R", 0.004,
                          spar_cap_thickness=0.01, shear_web_thickness=0.004, pitch_axis=0.3)
    assert given._cap(Z_MID) == 0.01


@pytest.mark.xfail(strict=True, reason="BG-183 (#582): a section cannot hold a cap on one side only")
def test_no_cap_on_the_side_the_file_gives_none():
    doc = _doc(_cap("Spar_Cap_SS", 0.012, 0.22, 0.34), _cap("Spar_Cap_PS", 0.012, 0.66, 0.78, (0.5, 1.0)))
    assert set(_cap_walls(blade_from_windio(doc), 0.25 * 6.0)) == {"suction"}
