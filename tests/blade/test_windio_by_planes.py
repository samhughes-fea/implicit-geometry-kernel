"""Webs and caps placed by a windIO file's planes (``anchor_source="planes"``, R3 Section 3.11), on made-up blades."""

from __future__ import annotations

import copy
import warnings
from pathlib import Path

import numpy as np
import pytest
import yaml

from implicit_geometry_kernel import archive
from implicit_geometry_kernel.blade import blade_from_windio, layer_extents_from_windio, read_windio_outer_shape
from implicit_geometry_kernel.blade import windio_layers
from implicit_geometry_kernel.blade.loft import side_curves
from implicit_geometry_kernel.blade.windio_blade import _oml_blade
from implicit_geometry_kernel.blade.windio_planes import arcs_from_planes

MADE_UP = Path(__file__).parents[1] / "data" / "windio_made_up" / "blade.yaml"
Y_AXIS = ([0.0, 0.4, 1.0], [0.0, -0.3, 0.6])   # the reference axis swept off a straight line, metres
LENGTH, RADIUS, TWIST = 30.0, 1.25, 12.0


def _plane(offset, side="both", rotation=0.0, defines=None):
    if defines is None:
        defines = ["start_nd_arc", "end_nd_arc"] if side == "both" else ["midpoint_nd_arc"]
    return {"side": side, "defines": defines, "offset": {"grid": offset[0], "values": offset[1]},
            "plane_type1": {"anchor_curve": "reference_axis", "anchors_nd_grid": [0.0, 1.0], "rotation": rotation}}


def _flat(value):
    return {"grid": [0.0, 1.0], "values": [value, value]}


def _tube(twist=TWIST, sweep=Y_AXIS, facets=720):
    """The outer shape of a tube of ``RADIUS`` whose sections are turned by ``twist`` and follow a swept axis."""
    a = np.linspace(0.0, 2.0 * np.pi, facets + 1)
    foil = {"name": "round", "rthick": 1.0,
            "coordinates": {"x": (0.5 + 0.5 * np.cos(a)).tolist(), "y": (0.5 * np.sin(a)).tolist()}}
    outer = {"airfoils": [{"name": "round", "spanwise_position": s} for s in (0.0, 1.0)], "chord": _flat(2.0 * RADIUS),
             "twist": _flat(twist), "section_offset_y": _flat(RADIUS), "rthick": _flat(1.0)}
    axis = {"x": _flat(0.0), "y": {"grid": sweep[0], "values": sweep[1]}, "z": {"grid": [0.0, 1.0], "values": [0.0, LENGTH]}}
    return {"windIO_version": "2.1", "airfoils": [foil],
            "components": {"blade": {"reference_axis": axis, "outer_shape": outer, "structure": {"anchors": []}}}}


def _placed(doc, anchors, points=721):
    shape = read_windio_outer_shape(doc)
    out = arcs_from_planes({"anchors": anchors}, _oml_blade(shape, n_airfoil_points=points), shape.z_of_s,
                           arc_convention="surface")
    return {a["name"]: a for a in out["anchors"]}


def _at(table, s):
    return np.interp(s, table["grid"], table["values"])


@pytest.mark.parametrize("rotation", [0.0, 7.0, -20.0])
@pytest.mark.parametrize("twist", [0.0, TWIST])
def test_a_plane_through_a_twisted_swept_tube_gives_the_exact_arcs(twist, rotation):
    """Equations: the plane is ``y = y0 + m z + d sqrt(1 + m^2)`` in the root's frame, the section a circle, so the feet are at
    the angles ``+-acos((y - y_axis) / R)`` from the trailing edge's direction, less the twist, plus the rotation.

    The tolerance is the outline's own polygon (720 sides, a sagitta of ``R (pi / 720)^2 / 2``), over the slope at which the
    plane meets it, and the ``1.3e-5`` of the length to which rows are added."""
    offsets = ([0.1, 0.5, 0.9], [-0.5, 0.2, 0.7])
    web = _placed(_tube(twist), [{"name": "w", "plane_intersection": _plane(offsets, rotation=rotation)}])["w"]
    s = np.linspace(0.12, 0.88, 39)
    turn = np.radians(rotation)
    m = Y_AXIS[1][-1] * np.cos(turn) / LENGTH                                 # slope of the line between the axis' ends
    grid = np.linspace(0.1, 0.9, 8001)                                        # the offset is along the plane's normal,
    z_plane = grid * LENGTH - np.interp(grid, *offsets) * m / np.hypot(1, m)  # so it moves a point along z as well
    y_plane = m * grid * LENGTH + np.interp(grid, *offsets) / np.hypot(1, m)
    reach = np.interp(s * LENGTH, z_plane, y_plane) - np.interp(s, *Y_AXIS) * np.cos(turn)
    phi = np.arccos(reach / RADIUS)
    shift = np.radians(twist) - turn
    exact = (phi - shift) / (2 * np.pi), 1.0 - (phi + shift) / (2 * np.pi)
    sagitta = 0.5 * (np.pi / 720) ** 2 / np.sin(phi).min()
    for handle, arcs in zip(("start_nd_arc", "end_nd_arc"), exact):
        assert np.abs(_at(web[handle], s) - arcs).max() < 1.3e-5 + sagitta / (2 * np.pi)
    assert (web["start_nd_arc"]["grid"][0], web["start_nd_arc"]["grid"][-1]) == (0.1, 0.9)


@pytest.mark.parametrize("side", ["suction", "pressure"])
def test_a_cap_is_its_width_wide_with_its_middle_on_the_plane(side):
    """Equations: on the tube the middle is at the plane's angle, and the ends half the width away along the circle."""
    width = ([0.2, 0.5, 0.8], [0.6, 1.0, 0.0])
    row = {"name": "cap", "width": {"grid": width[0], "values": width[1], "defines": ["start_nd_arc", "end_nd_arc"]},
           "plane_intersection": _plane(([0.0, 1.0], [0.3, 0.3]), side)}
    cap = _placed(_tube(sweep=([0.0, 1.0], [0.0, 0.0])), [row])["cap"]
    s = np.linspace(0.2, 0.8, 31)
    start, end = _at(cap["start_nd_arc"], s), _at(cap["end_nd_arc"], s)
    sign = 1.0 if side == "suction" else -1.0
    middle = (sign * np.arccos(0.3 / RADIUS) - np.radians(TWIST)) / (2 * np.pi) % 1.0
    np.testing.assert_allclose(0.5 * (start + end), middle, atol=1e-5)
    np.testing.assert_allclose((end - start) * 2 * np.pi * RADIUS, np.interp(s, *width), atol=2e-5 * 2 * np.pi * RADIUS)
    assert cap["start_nd_arc"]["grid"][0] == 0.2 and cap["start_nd_arc"]["grid"][-1] == 0.8   # where it has a width


# ---------------------------------------------------------------- the whole reader, on the made-up blade
WEB_OFFSETS = {"web_f": ([0.2, 0.5, 0.8], [-0.30, -0.22, -0.10]), "web_r": ([0.3, 0.6], [0.32, 0.24])}
CAP_OFFSETS = {"spar_ss": ([0.0, 0.5, 1.0], [0.0, 0.02, 0.05]), "spar_ps": ([0.0, 1.0], [0.0, 0.05])}


def _made_up() -> dict:
    """The made-up blade with a plane for each web and cap, and arcs that say something else (its own)."""
    doc = yaml.safe_load(MADE_UP.read_text())
    for anchor in doc["components"]["blade"]["structure"]["anchors"]:
        if anchor["name"] in WEB_OFFSETS:
            anchor["plane_intersection"] = _plane(WEB_OFFSETS[anchor["name"]])
        elif anchor["name"] in CAP_OFFSETS:
            anchor["plane_intersection"] = _plane(CAP_OFFSETS[anchor["name"]], "suction" if anchor["name"] == "spar_ss" else "pressure")
            anchor["width"] = {"grid": [0.0, 0.5, 1.0], "values": [0.5, 0.45, 0.12], "defines": ["start_nd_arc", "end_nd_arc"]}
    return doc


def _read(doc, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return blade_from_windio(doc, arc_convention="surface", **kwargs)


@pytest.fixture(scope="module")
def by_planes():
    doc = _made_up()
    return doc, _read(doc, anchor_source="planes")


def _root_y(geo, z, side, chord_fraction):
    """windIO's ``y`` in the root's frame of the outline point at ``chord_fraction`` on ``side``, written out by hand."""
    chord, twist, pitch, (sweep, _prebend), surfaces = geo.interpolate(z)
    xu, upper, xl, lower = side_curves(surfaces)
    y = np.interp(chord_fraction, *((xu, upper) if side == 0 else (xl, lower)))
    t = np.radians(twist)   # windIO's twist takes the trailing edge towards the suction side
    return sweep + chord * ((chord_fraction - pitch) * np.cos(t) - y * np.sin(t))


@pytest.mark.parametrize("name, index", [("web_f", 0), ("web_r", 1)])
def test_a_web_of_the_blade_lies_in_its_plane_between_the_rows_too(by_planes, name, index):
    """Equations: both feet of the web in the blade read are on the plane, to the 1.3e-5 of the outline's length (at most 3.2
    chords) to which rows are added."""
    doc, geo = by_planes
    feet = geo.inputs["web_positions"]
    grid, offset = WEB_OFFSETS[name]
    m = 0.4 / 40.0   # the axis' two ends
    for s in np.linspace(grid[0] + 0.003, grid[-1] - 0.003, 23):
        z = 40.0 * s
        live = feet(z)
        pair = live[index if len(live) == 2 else 0]
        fine = np.linspace(grid[0], grid[-1], 4001)
        d = np.interp(fine, grid, offset)
        want = np.interp(z, 40.0 * fine - d * m / np.hypot(1, m), m * 40.0 * fine + d / np.hypot(1, m))
        length = 3.2 * geo.interpolate(z)[0]
        for side in (0, 1):
            assert _root_y(geo, z, side, pair[side]) == pytest.approx(want, abs=1.3e-5 * length)


def test_the_answer_does_not_depend_on_the_arcs_of_the_file(by_planes):
    """Numerics: arcs written from the other trailing edge, or with the twist turned, give the same blade bit for bit."""
    doc, geo = by_planes
    other = copy.deepcopy(doc)
    for anchor in other["components"]["blade"]["structure"]["anchors"]:
        if "plane_intersection" in anchor:
            a, b = anchor["start_nd_arc"], anchor["end_nd_arc"]
            anchor["start_nd_arc"], anchor["end_nd_arc"] = ({"grid": t["grid"], "values": [1.0 - v for v in t["values"]]} for t in (b, a))
    again = _read(other, anchor_source="planes")
    for z in (6.3, 14.0, 31.0):
        one, two = (g.section_at(z).shell_graph() for g in (geo, again))
        assert [r.name for r in (*one.loop, *one.webs)] == [r.name for r in (*two.loop, *two.webs)]
        assert all(np.array_equal(p.points, q.points) for p, q in zip((*one.loop, *one.webs), (*two.loop, *two.webs)))


def test_layers_follow_the_blade_they_are_placed_on(by_planes):
    """Equations: the file measures a cap's width on the outline. The layer lies on the wall's mid-line, half a gauge inside,
    so it is shorter by half the gauge times the angle the wall turns through. The tolerance is the 1.3e-5 of the outline's
    length (at most 3.2 chords) to which rows are added, at both ends."""
    doc, geo = by_planes
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        extents, skipped = layer_extents_from_windio(doc, geo, arc_convention="surface")
    assert not {"spar_cap_ss", "spar_cap_ps", "te_core_ss", "te_core_ps"} & set(skipped)
    z = 14.0
    runs = {r.name: r for r in geo.section_at(z).shell_graph().loop}
    for layer, host in (("spar_cap_ss", "spar_cap_suction_surface"), ("spar_cap_ps", "spar_cap_pressure_surface")):
        found = [e for e in extents if e.layer == layer and e.z_range[0] <= z <= e.z_range[1]]
        steps = {e.host: np.diff(np.asarray(runs[e.host].points)[:, :2], axis=0) for e in found}
        width = sum(np.ptp(e.t_window(z)) * np.hypot(*steps[e.host].T).sum() for e in found)
        turn = np.ptp(np.unwrap(np.arctan2(steps[host][:, 1], steps[host][:, 0])))
        want = np.interp(z / 40.0, [0.0, 0.5, 1.0], [0.5, 0.45, 0.12]) - 0.5 * runs[host].thickness * turn
        assert abs(width - want) < 2 * 1.3e-5 * 3.2 * geo.interpolate(z)[0], (layer, width, want)


def test_the_layers_source_is_the_blades_unless_it_is_given(by_planes, monkeypatch):
    doc, geo = by_planes
    seen = []
    monkeypatch.setattr(windio_layers, "windio_layer_extents", lambda structure, *_a, **_k: seen.append(structure) or ([], []))
    for blade, source in ((geo, None), (geo, "planes"), (geo, "arcs"), (_read(doc), None)):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            layer_extents_from_windio(doc, blade, arc_convention="surface", anchor_source=source)
    ends = [next(a for a in s["anchors"] if a["name"] == "web_f")["start_nd_arc"]["values"] for s in seen]
    assert ends[0] == ends[1] != ends[2] == ends[3]


def test_the_default_is_the_arcs_whatever_the_planes_say():
    doc = _made_up()
    plain = copy.deepcopy(doc)
    for anchor in plain["components"]["blade"]["structure"]["anchors"]:
        if "plane_intersection" in anchor:
            anchor["plane_intersection"]["offset"]["values"] = [0.0 for _ in anchor["plane_intersection"]["offset"]["values"]]
    a, b, c = _read(doc), _read(plain), _read(doc, anchor_source="arcs")
    for z in (6.3, 14.0, 31.0):
        runs = [[r.points for r in (*g.section_at(z).shell_graph().loop, *g.section_at(z).shell_graph().webs)] for g in (a, b, c)]
        assert all(np.array_equal(p, q) and np.array_equal(p, r) for p, q, r in zip(*runs))


def test_an_archive_keeps_the_choice_and_a_default_blade_its_digest(by_planes, tmp_path):
    """Numerics: the recipe of a blade read by its arcs has no word of the option, so archives and digests made before it
    still match; one read by its planes comes back the same."""
    doc, geo = by_planes
    default, asked = _read(doc), _read(doc, anchor_source="arcs")
    assert set(default._door["kwargs"]) == {"concept", "arc_convention", "cap_id", "skin_id"}
    assert archive.recipe_digest(default) == archive.recipe_digest(asked) != archive.recipe_digest(geo)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        back = archive.load(archive.save(tmp_path / "blade.igk", blade=geo)).blade
    assert back.inputs["web_positions"](14.0) == geo.inputs["web_positions"](14.0)


# ---------------------------------------------------------------- what is refused, and what is said
def _anchor(doc, name):
    return next(a for a in doc["components"]["blade"]["structure"]["anchors"] if a["name"] == name)


def test_a_file_with_no_planes_is_refused():
    doc = yaml.safe_load(MADE_UP.read_text())
    for anchor in doc["components"]["blade"]["structure"]["anchors"]:
        anchor.pop("plane_intersection", None)
    with pytest.raises(ValueError, match="needs a plane_intersection in the file, and it has none"):
        _read(doc, anchor_source="planes")


def test_a_web_or_cap_without_a_plane_keeps_its_arcs_and_is_named():
    doc = _made_up()
    for name in ("web_r", "spar_ps"):
        _anchor(doc, name).pop("plane_intersection")
    with pytest.warns(UserWarning, match="no plane .plane_intersection. for 'web_r', 'spar_cap_ps', so their arcs"):
        geo = blade_from_windio(doc, arc_convention="surface", anchor_source="planes")
    default = _read(doc)
    z = 20.0
    assert geo.inputs["web_positions"](z)[1] == default.inputs["web_positions"](z)[1]
    assert geo.inputs["web_positions"](z)[0] != default.inputs["web_positions"](z)[0]
    assert geo.inputs["cap_windows"](z)["pressure"] == default.inputs["cap_windows"](z)["pressure"]


@pytest.mark.parametrize("spoil, says", [
    (lambda a: a["web_f"]["plane_intersection"].update(offset={"grid": [0.1, 0.9], "values": [-0.3, -9.0]}), "'web_f' meets the section at"),
    (lambda a: a["web_f"]["plane_intersection"].update(plane_type2=a["web_f"]["plane_intersection"].pop("plane_type1")), "no plane_type1"),
    (lambda a: a["web_f"]["plane_intersection"]["plane_type1"].update(anchor_curve="LE"), "hangs on the curve 'LE'"),
    (lambda a: a["web_f"]["plane_intersection"].pop("offset"), "no offset table"),
    (lambda a: a["web_f"]["plane_intersection"].update(side="suction"), "a plane meets each side once"),
    (lambda a: a["web_f"]["plane_intersection"]["plane_type1"].update(anchors_nd_grid=[0.5, 0.5]), "not one above the other"),
    (lambda a: a["spar_ss"].pop("width"), "whose width in metres the file does not give"),
])
def test_a_plane_that_gives_no_arcs_is_refused_by_name(spoil, says):
    doc = _made_up()
    spoil({a["name"]: a for a in doc["components"]["blade"]["structure"]["anchors"]})
    with pytest.raises(ValueError, match=says):
        _read(doc, anchor_source="planes")


def test_an_unknown_source_is_refused():
    with pytest.raises(ValueError, match="anchor_source must be one of 'arcs', 'planes'"):
        _read(_made_up(), anchor_source="plane")
