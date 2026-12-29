"""Web tables of a windIO file against its web planes: a warning where another reading fits better, on made-up files."""

from __future__ import annotations

import copy
import warnings
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import yaml

from implicit_geometry_kernel.blade import BladeGeometry, blade_from_windio, read_windio_outer_shape
from implicit_geometry_kernel.blade.loft import side_curves
from implicit_geometry_kernel.blade.windio_blade import SKIN_FLOOR
from implicit_geometry_kernel.blade.windio_planes import web_plane_evidence

MADE_UP = Path(__file__).parents[1] / "data" / "windio_made_up" / "blade.yaml"
SAYS = "do not describe the same webs"


def _written(sign: int, side: str, rows: int = 10, decimals: int = 5) -> dict:
    """The made-up blade with web ``web_f`` as a file writer would give it that leans the plane by ``sign * twist`` and
    counts the arcs from ``side``'s trailing edge. The feet are where the plane cuts the outline's own points."""
    doc = yaml.safe_load(MADE_UP.read_text())
    shape = read_windio_outer_shape(doc)
    blade = BladeGeometry(shape.stations, "0A-LC-0R", SKIN_FLOOR, **shape.span_tables(), twist_sense="nose_down",
                          trailing_edge="pinch")
    grid = np.linspace(0.2, 0.8, rows)
    feet = []
    for z in np.interp(grid, shape.z_of_s[:, 0], shape.z_of_s[:, 1]):
        _chord, twist, _pa, _off, surfaces = blade.interpolate(round(float(z), 9))
        x, upper, x_lo, lower = side_curves(surfaces)
        lengths, at = [], []
        for u, v in ((x, upper), (x_lo, lower)):
            s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(u), np.diff(v)))])   # from the leading edge
            aft = np.asarray(u) - 0.4 - np.asarray(v) * np.tan(np.radians(sign * twist))
            lengths.append(s[-1])
            at.append(float(np.interp(0.0, aft, s)))
        start, end = (lengths[0] - at[0]) / sum(lengths), (lengths[0] + at[1]) / sum(lengths)
        feet.append((start, end) if side == "suction" else (1.0 - end, 1.0 - start))
    structure = doc["components"]["blade"]["structure"]
    anchor = next(a for a in structure["anchors"] if a["name"] == "web_f")
    next(a for a in structure["anchors"] if a["name"] == "web_r").pop("plane_intersection")   # one web, one writer
    for handle, values in zip(("start_nd_arc", "end_nd_arc"), np.round(np.transpose(feet), decimals)):
        anchor[handle] = {"grid": grid.tolist(), "values": values.tolist()}
    return doc


def _warned(doc) -> list[str]:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        blade_from_windio(doc, cap_id="between_webs", arc_convention="surface")
    return [str(w.message) for w in caught if SAYS in str(w.message)]


def test_tables_that_follow_their_planes_are_read_in_silence():
    assert _warned(_written(1, "suction")) == []


@pytest.mark.parametrize("sign, side, says", [
    (-1, "suction", ("sign turned",)),
    (1, "pressure", ("pressure side's trailing edge",)),
    (-1, "pressure", ("pressure side's trailing edge", "sign turned")),
])
def test_tables_written_another_way_are_named_as_an_inference(sign, side, says):
    (message,) = _warned(_written(sign, side))
    assert "'web_f'" in message and "fit this file's planes better if" in message and "inferred" in message
    for text in ("pressure side's trailing edge", "sign turned"):
        assert (text in message) == (text in says)


def test_nothing_is_said_where_there_is_too_little_to_go_by():
    assert _warned(_written(-1, "suction", rows=3)) == []
    turned = _written(-1, "suction")
    for anchor in turned["components"]["blade"]["structure"]["anchors"]:
        if "plane_intersection" in anchor:
            anchor["plane_intersection"]["plane_type1"]["rotation"] = 5.0   # a plane that is not fixed at the twist
    assert _warned(turned) == []


def test_the_warning_changes_nothing_that_is_read():
    doc = _written(-1, "pressure")
    without = copy.deepcopy(doc)
    for anchor in without["components"]["blade"]["structure"]["anchors"]:
        if "plane_intersection" in anchor:
            anchor["plane_intersection"]["plane_type1"]["rotation"] = 5.0
    a, b = (blade_from_windio(d, cap_id="between_webs", arc_convention="surface").section_at(10.0).shell_graph()
            for d in (doc, without))
    assert [r.name for r in a.loop] == [r.name for r in b.loop]
    assert all(np.array_equal(p.points, q.points) for p, q in zip(a.loop, b.loop))


def test_the_misfit_must_exceed_what_the_blend_between_aerofoils_makes_of_the_lean():
    doc = _written(-1, "suction")
    shape = read_windio_outer_shape(doc)
    blade = BladeGeometry(shape.stations, "0A-LC-0R", SKIN_FLOOR, **shape.span_tables(), twist_sense="nose_down",
                          trailing_edge="pinch")
    found = web_plane_evidence(doc["components"]["blade"]["structure"], (blade,), shape.z_of_s, arc_convention="surface")
    assert found.best == (-1, "suction") and found.disagrees and found.blend == 0.0
    assert not replace(found, blend=found.misfit[1, "suction"] / 2.0).disagrees
