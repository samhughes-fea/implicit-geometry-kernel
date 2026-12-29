"""The windIO reader against WISDEM 4.3.0 on a made-up blade: a code-to-code check.

Neither code is a measurement, so agreement says that two independent readers take the same
meaning from the file. The stored values and the script that wrote them are in
``tests/data/windio_made_up``; WISDEM is not needed here.

The two are compared at the rows of the file's own tables. Between rows windIO gives no rule:
WISDEM fits a PCHIP and the kernel draws straight lines, so they differ there by design. A missing
value and a span position given twice have no second reader (WISDEM refuses both), so those two
cases are checked against the file itself.
"""

import copy
import json
import pathlib

import numpy as np
import pytest

yaml = pytest.importorskip("yaml")

from implicit_geometry_kernel.blade import blade_from_windio, layer_extents_from_windio  # noqa: E402
from implicit_geometry_kernel.blade.windio_blade import read_windio_outer_shape  # noqa: E402
from implicit_geometry_kernel.blade.windio_layers import windio_layer_extents  # noqa: E402

DATA = pathlib.Path(__file__).parents[1] / "data" / "windio_made_up"

#: Both codes copy a table's value at its own row: a few roundings, and the store's twelve decimals.
ROUNDING = 1e-11
#: Arc fraction. The kernel's edge is on the skin's mid-line and is put back on the outline at its nearest
#: point. Along the outline that is off by at most the skin's half thickness (17 mm where the skins and the
#: root build-up are thickest) times the turn of the outline over it, and the outline is over 1.6 m long.
ON_THE_OUTLINE = 2e-3


@pytest.fixture(scope="module")
def read():
    """The file, WISDEM's values, the blade and its layer extents."""
    doc = yaml.safe_load((DATA / "blade.yaml").read_text())
    blade = blade_from_windio(doc, trailing_edge="pinch")
    extents, skipped = layer_extents_from_windio(doc, blade)
    assert skipped == ()
    return doc, json.loads((DATA / "wisdem.json").read_text()), blade, extents


def _structure(doc):
    return doc["components"]["blade"]["structure"]


def _at_rows(span, table):
    """Where the sampled span positions are rows of a windIO table."""
    return np.isclose(np.asarray(span)[:, None], np.asarray(table["grid"], float)[None], atol=1e-12).any(axis=1)


def test_the_outer_shape_is_wisdems_at_the_files_rows(read):
    doc, wisdem, _, _ = read
    outer, axis = (doc["components"]["blade"][k] for k in ("outer_shape", "reference_axis"))
    shape, s = read_windio_outer_shape(doc), np.asarray(wisdem["span"])
    z = np.interp(s, *shape.z_of_s.T)
    chord = np.interp(z, *shape.chord)
    offset = np.asarray(shape.offset[1])
    for ours, theirs, table in (
        (chord, wisdem["chord_m"], outer["chord"]),
        (np.interp(z, *shape.twist), wisdem["twist_deg"], outer["twist"]),
        (np.interp(z, *shape.pitch_axis) * chord, wisdem["section_offset_y_m"], outer["section_offset_y"]),
        (np.interp(z, shape.offset[0], offset[:, 1]), [row[0] for row in wisdem["reference_axis_m"]], axis["x"]),
        (np.interp(z, shape.offset[0], offset[:, 0]), [row[1] for row in wisdem["reference_axis_m"]], axis["y"]),
        (z, [row[2] for row in wisdem["reference_axis_m"]], axis["z"]),
    ):
        rows = _at_rows(s, table)
        assert rows.sum() >= 2
        assert np.allclose(np.asarray(ours)[rows], np.asarray(theirs)[rows], rtol=0.0, atol=ROUNDING)


def _thickness(extents, z):
    return max((float(e.thickness_at(0.5 * sum(e.t_window(z)), z)) for e in extents if e.z_range[0] <= z <= e.z_range[1]),
               default=0.0)


def test_every_layer_has_wisdems_thickness_at_its_own_rows(read):
    """Where the layer has a width: WISDEM keeps the thickness of one whose edges have crossed."""
    doc, wisdem, _, extents = read
    for layer in _structure(doc)["layers"]:
        name, theirs = layer["name"], wisdem["layers"][layer["name"]]
        mine = [e for e in extents if e.layer == name]
        wide = np.subtract(theirs["end_nd_arc"], theirs["start_nd_arc"]) > 0.0
        rows = _at_rows(wisdem["span"], layer["thickness"]) & (wide | bool(layer.get("web")))
        for s, t in zip(np.asarray(wisdem["span"])[rows], np.asarray(theirs["thickness_m"])[rows]):
            assert _thickness(mine, 40.0 * s) == pytest.approx(t, abs=ROUNDING), (name, s)


def _span(extents, name):
    mine = [e.z_range for e in extents if e.layer == name]
    return min(a for a, _ in mine) / 40.0, max(b for _, b in mine) / 40.0


def test_a_layer_is_there_at_the_same_rows_as_in_wisdem(read):
    doc, wisdem, _, extents = read
    s = np.asarray(wisdem["span"])
    for layer in _structure(doc)["layers"]:
        theirs = wisdem["layers"][layer["name"]]
        there = np.asarray(theirs["thickness_m"]) > 0.0
        if not layer.get("web"):
            there &= np.subtract(theirs["end_nd_arc"], theirs["start_nd_arc"]) > 1e-9
        first, last = _span(extents, layer["name"])
        assert first <= s[there].min() + 1e-9 and last >= s[there].max() - 1e-9, layer["name"]
        gone = s[~there]
        assert not np.any((gone > first + 1e-9) & (gone < last - 1e-9)), layer["name"]


def _outline_arc(points, q):
    """The arc fraction of the outline's nearest point to ``q``; ``points`` run from corner to corner."""
    step = np.diff(points, axis=0)
    u = np.clip(((q - points[:-1]) * step).sum(1) / np.maximum((step * step).sum(1), 1e-30), 0.0, 1.0)
    k = int(np.argmin(((points[:-1] + u[:, None] * step - q) ** 2).sum(1)))
    length = np.hypot(*step.T)
    return float((length[:k].sum() + u[k] * length[k]) / length.sum())


EDGES = ["spar_cap_ss", "spar_cap_ps", "te_strip_ss", "te_strip_ps", "te_core_ss", "te_core_ps", "one_row_patch", "closing_patch"]


def _check_edges(read, name, s):
    """The layer's edges at the span position ``s`` against WISDEM's, or ``False`` where one of the two has no layer.

    Both are fractions of the arc from corner to corner, the base left out, as both codes read this file.
    """
    _, wisdem, blade, extents = read
    i, z = wisdem["span"].index(s), 40.0 * s
    want = {side: wisdem["layers"][name][f"{side}_nd_arc"][i] for side in ("start", "end")}
    mine = [e for e in extents if e.layer == name and e.z_range[0] <= z <= e.z_range[1]]
    if not mine or want["end"] - want["start"] < 0.01:
        return False
    outline = np.asarray(blade.oml_polyline(z), float)[:, :2]   # a ring: its last piece is the base where that is open
    *_, (_x, upper, lower) = blade.interpolate(z)
    outline = outline[:-1] if upper[-1] - lower[-1] > 1e-9 else outline
    runs = {r.name: np.asarray(r.points, float)[:, :2] for r in blade.section_at(z).shell_graph().loop}
    ends, to_the_edge = [], set()
    for e in mine:
        p = runs[e.host]
        along = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
        for t in map(float, e.t_window(z)):
            if (e.host, t) in (("skin_suction_surface:trailing_edge", 1.0), ("skin_pressure_surface:trailing_edge", 0.0)):
                to_the_edge.add("start" if t else "end")   # the trailing edge itself, arc 0 or 1
            else:
                ends.append(_outline_arc(outline, np.array([np.interp(t * along[-1], along, p[:, j]) for j in (0, 1)])))
    assert to_the_edge == {side for side, arc in (("start", 0.0), ("end", 1.0)) if want[side] == arc}, s
    if "start" not in to_the_edge:
        assert min(ends) == pytest.approx(want["start"], abs=ON_THE_OUTLINE), s
    if "end" not in to_the_edge:
        assert max(ends) == pytest.approx(want["end"], abs=ON_THE_OUTLINE), s
    return True


@pytest.mark.parametrize("name", EDGES)
def test_a_layers_edges_are_wisdems_at_the_blades_rows(read, name):
    """At the rows of the chord table, where the two outlines are the same."""
    doc, wisdem, _, _ = read
    rows = _at_rows(wisdem["span"], doc["components"]["blade"]["outer_shape"]["chord"])
    seen = [_check_edges(read, name, s) for s, row in zip(wisdem["span"], rows)
            if row and not (name.startswith("te_strip") and s == 1.0)]   # BG-289, below
    assert any(seen)


@pytest.mark.parametrize("name", ["te_strip_ss", "te_strip_ps"])
@pytest.mark.xfail(strict=True, reason="BG-289: the edge crosses into the next partition between two samples")
def test_a_strip_that_grows_past_the_cap_keeps_its_width_at_the_tip(read, name):
    _check_edges(read, name, 1.0)


def test_the_tapers_and_the_late_web_run_where_the_file_says(read):
    """Against the file: the last rows of zero thickness, the row where a panel opens, where two edges meet."""
    _, _, _, extents = read
    for name, span in {"root_build_up": (0.0, 0.25), "spar_cap_ss": (0.0, 1.0), "te_strip_ss": (0.1, 1.0),
                       "te_core_ss": (0.1, 0.8 + 0.2 * 0.07 / 0.21), "one_row_patch": (0.4, 0.6),
                       "closing_patch": (0.0, 0.5), "web_r_skin": (0.3, 0.6)}.items():
        assert np.allclose(_span(extents, name), span, rtol=0.0, atol=1e-6), name


def test_a_missing_value_and_a_position_given_twice(read):
    """No second reader: WISDEM refuses both. A layer stops beside a missing value, and steps at a position given twice."""
    doc, _, blade, _ = read
    structure = copy.deepcopy(_structure(doc))
    layers = {layer["name"]: layer for layer in structure["layers"]}
    layers["skin_outer"]["thickness"] = {"grid": [0.0, 0.3, 0.5, 0.7, 1.0], "values": [0.004, 0.004, None, 0.002, 0.002]}
    layers["skin_inner"]["thickness"] = {"grid": [0.0, 0.4, 0.4, 1.0], "values": [0.004, 0.004, 0.002, 0.002]}
    structure["layers"] = [layers["skin_outer"], layers["skin_inner"]]
    extents, skipped = windio_layer_extents(structure, blade, read_windio_outer_shape(doc).z_of_s)
    assert skipped == ()
    outer, inner = ([e for e in extents if e.layer == name] for name in ("skin_outer", "skin_inner"))
    assert [_thickness(outer, 40.0 * s) for s in (0.2, 0.299, 0.4, 0.5, 0.6, 0.701, 0.9)] == \
        pytest.approx([0.004, 0.004, 0.0, 0.0, 0.0, 0.002, 0.002], abs=ROUNDING)
    assert [_thickness(inner, 40.0 * s) for s in (0.2, 0.399, 0.401, 0.9)] == \
        pytest.approx([0.004, 0.004, 0.002, 0.002], abs=ROUNDING)
