"""windIO arcs on a blunt trailing edge: the two conventions, detection and the import report (decision 0033, BG-080)."""

from __future__ import annotations

import copy
import warnings

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, write_windio
from implicit_geometry_kernel.blade import (
    blade_from_windio,
    detect_arc_convention,
    read_windio_outer_shape,
    windio_import_report,
)
from implicit_geometry_kernel.blade.loft.loft_tables import side_curves
from implicit_geometry_kernel.blade.windio_arc import _arc_lengths, _te_corner_arcs, resolve_arc_widths, section_arc_loop
from implicit_geometry_kernel.blade.windio_layers import windio_layer_extents

#: A flatback: the base is 10 % of the chord, so the conventions differ by about 5 % of arc.
FLATBACK = Airfoil.cst([0.30, 0.35, 0.30], [-0.15, -0.10, -0.05], te_thickness=0.10, name="FB")
SHARP = Airfoil.naca4("2418")
WEB_X = 0.5  # chord fraction of the web feet the file means
CAP = (0.30, 0.45)  # suction cap window the file means, chord fractions


def _outer() -> BladeGeometry:
    stations = [Station(0.0, 2.0, FLATBACK, pitch_axis=0.3), Station(6.0, 1.5, FLATBACK, pitch_axis=0.3)]
    return BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.3)


def _arc_at(geo, z: float, x_target: float, side: str, convention: str) -> float:
    """Arc fraction of the point at chord fraction ``x_target`` on ``side``, under ``convention``."""
    *_, surfaces = geo.interpolate(z)
    x, upper, xl, lower = side_curves(surfaces)
    pts, arc, i_le = section_arc_loop(np.asarray(x), np.asarray(upper), np.asarray(lower),
                                      arc_convention=convention, x_lower=xl)
    run = slice(0, i_le + 1) if side == "suction" else slice(i_le, len(pts))
    px, s = pts[run, 0], arc[run]
    order = np.argsort(px)
    return float(np.interp(x_target, px[order], s[order]))


def _length(geo, z: float, convention: str) -> float:
    """Arc length in metres of the section at ``z`` under ``convention``."""
    chord, *_rest, surfaces = geo.interpolate(z)
    x, upper, xl, lower = side_curves(surfaces)
    pts, _arc, _ = section_arc_loop(np.asarray(x), np.asarray(upper), np.asarray(lower),
                                    arc_convention=convention, x_lower=xl)
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    return float(seg.sum()) * float(chord)


def _table(grid, values):
    return {"grid": [float(g) for g in grid], "values": [float(v) for v in values]}


def _doc(convention: str, *, widths: bool = True) -> dict:
    """A windIO document of the flatback blade whose arcs are measured under ``convention``."""
    geo = _outer()
    doc = write_windio(geo, version="2.0")
    grid = np.linspace(0.0, 1.0, 5)
    zs = grid * 6.0
    web_su = [_arc_at(geo, z, WEB_X, "suction", convention) for z in zs]
    web_pr = [_arc_at(geo, z, WEB_X, "pressure", convention) for z in zs]
    cap_lo = [_arc_at(geo, z, CAP[1], "suction", convention) for z in zs]
    cap_hi = [_arc_at(geo, z, CAP[0], "suction", convention) for z in zs]
    cap = {"name": "spar_cap_ss", "start_nd_arc": _table(grid, cap_lo), "end_nd_arc": _table(grid, cap_hi)}
    if widths:
        cap["width"] = _table(grid, [(b - a) * _length(geo, z, convention)
                                     for a, b, z in zip(cap_lo, cap_hi, zs)])
    doc["components"]["blade"]["structure"] = {
        "anchors": [
            {"name": "web0", "start_nd_arc": _table(grid, web_su), "end_nd_arc": _table(grid, web_pr)},
            cap,
        ],
        "webs": [{"name": "web0",
                  "start_nd_arc": {"anchor": {"name": "web0", "handle": "start_nd_arc"}},
                  "end_nd_arc": {"anchor": {"name": "web0", "handle": "end_nd_arc"}}}],
        "layers": [
            {"name": "shell", "thickness": _table([0, 1], [0.004, 0.004]),
             "start_nd_arc": _table([0, 1], [0.0, 0.0]), "end_nd_arc": _table([0, 1], [1.0, 1.0])},
            {"name": "spar_cap_ss", "thickness": _table([0, 1], [0.02, 0.02]),
             "start_nd_arc": {"anchor": {"name": "spar_cap_ss", "handle": "start_nd_arc"}},
             "end_nd_arc": {"anchor": {"name": "spar_cap_ss", "handle": "end_nd_arc"}}},
            {"name": "web0_biax", "web": "web0", "thickness": _table([0, 1], [0.004, 0.004]),
             "start_nd_arc": _table([0, 1], [0.0, 0.0]), "end_nd_arc": _table([0, 1], [1.0, 1.0])},
        ],
    }
    return doc


# --- the arc itself ---------------------------------------------------------------------------

def test_with_base_starts_the_arc_at_the_mid_point_of_an_open_base():
    *_, (x, upper, lower) = _outer().interpolate(3.0)
    pts, arc, _ = section_arc_loop(np.asarray(x), np.asarray(upper), np.asarray(lower),
                                   arc_convention="with_base")
    mid = 0.5 * (np.array([x[-1], upper[-1]]) + np.array([x[-1], lower[-1]]))
    assert pts[0] == pytest.approx(mid) and pts[-1] == pytest.approx(mid)
    assert arc[0] == 0.0 and arc[-1] == 1.0
    # half the base sits before the suction corner
    base = float(upper[-1] - lower[-1])
    total = float(np.linalg.norm(np.diff(pts, axis=0), axis=1).sum())
    assert arc[1] == pytest.approx(0.5 * base / total, rel=1e-9)


def test_on_a_closed_sharp_section_the_two_conventions_agree():
    stations = [Station(0.0, 1.0, SHARP, pitch_axis=0.3), Station(2.0, 1.0, SHARP, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.3)
    *_, (x, upper, lower) = geo.interpolate(1.0)
    a = section_arc_loop(np.asarray(x), np.asarray(upper), np.asarray(lower), arc_convention="surface")
    b = section_arc_loop(np.asarray(x), np.asarray(upper), np.asarray(lower), arc_convention="with_base")
    assert np.allclose(a[0], b[0]) and np.allclose(a[1], b[1])


def test_an_unknown_convention_is_refused():
    *_, (x, upper, lower) = _outer().interpolate(3.0)
    with pytest.raises(ValueError, match="arc_convention"):
        section_arc_loop(np.asarray(x), np.asarray(upper), np.asarray(lower), arc_convention="midpoint")


# --- detection ----------------------------------------------------------------------------------

@pytest.mark.parametrize("convention", ["surface", "with_base"])
def test_the_widths_in_metres_tell_the_convention(convention):
    doc = _doc(convention)
    shape = read_windio_outer_shape(doc)
    found = detect_arc_convention(doc["components"]["blade"]["structure"], _outer(), shape.z_of_s)
    assert found.convention == convention
    assert found.detected
    assert found.samples and all(len(row) == 5 for row in found.samples)


def test_without_widths_the_default_is_surface_and_says_so():
    doc = _doc("with_base", widths=False)
    report = windio_import_report(doc)
    assert report.arc.convention == "surface" and not report.arc.detected
    assert "no anchor gives a width" in report.arc.reason


@pytest.mark.parametrize("convention", ["surface", "with_base"])
def test_a_file_that_does_not_show_its_convention_is_read_with_a_warning_bg287(convention):
    """The base is 0.2 m high at the root (2 m chord), 0.15 m at the tip: the root's is as large a share of its arc."""
    with pytest.warns(UserWarning, match=r"arc_convention='surface' is assumed.*up to half a base, 100 mm at z = 0 m"):
        blade_from_windio(_doc(convention, widths=False))


@pytest.mark.parametrize("case", ["widths show it", "the caller says it", "sharp trailing edge", "base under a thousandth"])
def test_no_warning_where_the_convention_is_known_or_makes_no_difference_bg287(case):
    doc = _doc("with_base", widths=case == "widths show it")
    if case == "sharp trailing edge" or "base" in case:
        x = 0.5 * (1.0 + np.cos(np.linspace(0.0, np.pi, 60)))
        half = 0.0 if case == "sharp trailing edge" else 0.0005   # a base of 0.001 chord, 0.0005 of the arc
        up, lo = SHARP.surface("upper", x) + half * x, SHARP.surface("lower", x) - half * x
        foil = {"x": [*x, *x[-2::-1]], "y": [*up, *lo[-2::-1]]}
        for entry in doc["airfoils"]:
            entry["coordinates"] = {k: [float(v) for v in vs] for k, vs in foil.items()}
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        blade_from_windio(doc, **({"arc_convention": "with_base"} if case == "the caller says it" else {}))


# --- placement (BG-080) -------------------------------------------------------------------------

def test_web_feet_land_where_a_with_base_file_means_them_bg080():
    doc = _doc("with_base")
    geo = blade_from_windio(doc)
    for z in (0.0, 3.0, 6.0):
        feet = geo._web_feet_at(z)
        assert len(feet) == 1
        assert feet[0] == pytest.approx((WEB_X, WEB_X), abs=1e-5)
    # read as surface-only, the same file puts the feet a few per cent of chord off
    wrong = blade_from_windio(doc, arc_convention="surface")._web_feet_at(3.0)[0]
    assert abs(wrong[0] - WEB_X) > 0.01


def test_a_surface_file_is_placed_as_before():
    doc = _doc("surface")
    auto = blade_from_windio(doc)._web_feet_at(3.0)
    forced = blade_from_windio(doc, arc_convention="surface")._web_feet_at(3.0)
    assert np.allclose(np.asarray(auto), np.asarray(forced), atol=1e-12)
    assert np.asarray(auto[0]) == pytest.approx([WEB_X, WEB_X], abs=1e-5)


def test_layer_extents_follow_the_convention():
    doc = _doc("with_base")
    structure = doc["components"]["blade"]["structure"]
    geo = blade_from_windio(doc)
    z_of_s = read_windio_outer_shape(doc).z_of_s
    zs = np.linspace(0.0, 6.0, 4)
    base, _ = windio_layer_extents(structure, geo, z_of_s, zs=zs, arc_convention="with_base")
    surf, _ = windio_layer_extents(structure, geo, z_of_s, zs=zs, arc_convention="surface")
    on_cap_b = [e for e in base if e.layer == "spar_cap_ss" and e.host == "spar_cap_suction_surface"]
    on_cap_s = [e for e in surf if e.layer == "spar_cap_ss" and e.host == "spar_cap_suction_surface"]
    assert on_cap_b and on_cap_s
    # Read in the file's own convention the cap layer fills its region; read
    # surface-only it stops short of the region's trailing-edge side.
    t0, t1 = on_cap_b[0].t_window(3.0)
    assert float(t1) - float(t0) == pytest.approx(1.0, abs=1e-9)
    t0, t1 = on_cap_s[0].t_window(3.0)
    assert float(t1) - float(t0) < 0.95


# --- the import report --------------------------------------------------------------------------

def test_the_report_names_point_order_rescaling_and_a_listed_base():
    doc = _doc("with_base")
    foil = doc["airfoils"][0]
    x, y = np.asarray(foil["coordinates"]["x"]), np.asarray(foil["coordinates"]["y"])
    flipped = copy.deepcopy(doc)
    flipped["airfoils"][0]["coordinates"] = {"x": list(x[::-1]), "y": list(y[::-1])}
    report = windio_import_report(flipped)
    notes = {a.name: a for a in report.airfoils}
    assert notes[foil["name"]].point_order == "pressure_first"
    assert notes[foil["name"]].trailing_edge == "open"
    assert any("pressure side first" in line for line in report.notes())

    short = copy.deepcopy(doc)
    short["airfoils"][0]["coordinates"]["x"] = list(0.98 * x)
    note = windio_import_report(short).airfoils[0]
    assert note.rescaled and note.x_range[1] == pytest.approx(0.98 * x.max())

    # a base listed as points: close the loop through the base
    listed = copy.deepcopy(doc)
    xs = [float(x[0])] + list(x) + [float(x[0])]
    ys = [0.5 * (y[0] + y[-1])] + list(y) + [0.5 * (y[0] + y[-1])]
    listed["airfoils"][0]["coordinates"] = {"x": xs, "y": ys}
    assert windio_import_report(listed).airfoils[0].trailing_edge == "listed"


def test_a_forced_convention_is_reported_as_set_by_the_caller():
    report = windio_import_report(_doc("with_base"), arc_convention="surface")
    assert report.arc.convention == "surface" and report.arc.reason == "set by the caller"


# --- the corner of a blunt base (BG-298) --------------------------------------------------------

def _tail(*last, half=0.065):
    """One surface from the leading edge to a tail ``half`` high, ending in the points ``last``."""
    x = np.linspace(0.0, 0.999, 60)
    return np.vstack([np.column_stack([x, np.interp(x, [0.0, 0.3, 1.0], [0.0, 0.15, half])]), last])


def _corner(side):
    """Height at which the reader sees the base of a section with the surface ``side`` above and below start; 0 without a base."""
    x, y = side.T
    pts, arc, _ = section_arc_loop(x, y, -y, arc_convention="with_base")
    suction, pressure = _te_corner_arcs(x, y, -y)
    assert suction == pytest.approx(1.0 - pressure)
    return float(np.interp(suction, arc, pts[:, 1]))


@pytest.mark.parametrize("drop", [0.0, 5e-5, 1e-4, 2e-4, 1e-3, 0.01])
def test_a_short_last_piece_does_not_hide_the_corner_of_a_base(drop):
    """BG-298: the piece before the base is 4e-5 of the chord long and drops by ``drop``; from 2e-4 on the turn into
    the base was looked for behind it only, and the corner was put in the middle of the base."""
    side = _tail((0.99996, 0.065), (1.0, 0.065 - drop), (1.0, 0.0))
    assert 0.065 - drop - 1e-12 <= _corner(side) <= 0.065 + 1e-12
    # one arc convention leaves out what the other counts, all of the base and nothing else
    surface, with_base = _arc_lengths(side[:, 0], side[:, 1], -side[:, 1])
    assert 2.0 * (0.065 - drop) - 1e-12 <= with_base - surface <= 2.0 * 0.0651


@pytest.mark.parametrize("points", [12, 40, 400])
def test_a_round_end_has_no_corner_however_finely_it_is_drawn(points):
    a = np.linspace(0.5 * np.pi, 0.0, points)
    assert _corner(_tail(*np.column_stack([0.999 + 0.065 * np.cos(a), 0.065 * np.sin(a)]))) == 0.0


def test_a_sharp_end_and_a_tail_that_slopes_in_have_no_corner():
    assert _corner(_tail((1.0, 0.0), half=0.0)) == 0.0
    # most of the tail's height is in the sloping pieces, not in the last one
    assert _corner(_tail((0.9994, 0.045), (0.9998, 0.02), (1.0, 0.0))) == 0.0


def test_a_strip_keeps_its_width_where_blended_outlines_end_in_a_short_piece():
    """BG-298: beside a section with an upright base, one whose base leans leaves a very short steep piece before the
    base of every section between them. The strip lost half the base's height there."""
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 60)))
    y = np.interp(x, [0.0, 0.05, 0.3, 1.0], [0.0, 0.07, 0.15, 0.065])
    foils = []
    for corner in (1.0, 0.99995):
        up = np.vstack([np.column_stack([x[x < 0.999], y[x < 0.999]]), (corner, 0.065), (1.0, 0.0)])
        foils.append(Airfoil(np.vstack([up[::-1], up[1:] * (1.0, -1.0)])))
    chord, width = 2.0, 0.3
    short_piece = chord * 1e-4  # the reader may take either end of the short piece as the corner
    blade = BladeGeometry([Station(z, chord, foil, pitch_axis=0.3) for z, foil in zip((0.0, 10.0), foils)],
                          "0A-LC-0R", 0.004, pitch_axis=0.3, trailing_edge="pinch")
    band = {"name": "te", "start_nd_arc": {"grid": [0.0, 1.0], "values": [0.0, 0.0]},
            "width": {"defines": ["end_nd_arc"], "grid": [0.0, 0.05, 0.1, 0.2, 1.0], "values": [width] * 5}}
    (got,) = resolve_arc_widths({"anchors": [band]}, blade, np.array([[0.0, 0.0], [1.0, 10.0]]),
                                arc_convention="with_base")["anchors"]
    for g, end in zip(got["end_nd_arc"]["grid"], got["end_nd_arc"]["values"]):
        x_up, upper, x_lo, lower = side_curves(blade.interpolate(10.0 * g)[-1])
        length = chord * _arc_lengths(x_up, upper, lower, x_lo)[1]
        assert end * length - width == pytest.approx(chord * 0.065, abs=short_piece)  # half the base, then the width
