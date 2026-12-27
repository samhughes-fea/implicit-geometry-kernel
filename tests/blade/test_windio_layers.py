"""windIO layers placed as layer extents (decision 0028)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.windio_layers import windio_layer_extents
from implicit_geometry_kernel.mesh import apply_layer_extents, assign_layer_extents, shell_mesh
from implicit_geometry_kernel.structure import check_layer_extents, drop_stations

Z_OF_S = np.array([[0.0, 0.0], [1.0, 5.0]])


@pytest.fixture(scope="module")
def geo():
    stations = [
        Station(0.0, 1.0, Airfoil.naca4("2424"), twist=0.0, pitch_axis=0.3),
        Station(5.0, 0.6, Airfoil.naca4("2418"), twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02,
                         shear_web_thickness=0.004, pitch_axis=0.3)


def _table(grid, values):
    return {"grid": list(grid), "values": list(values)}


STRUCTURE = {
    "layers": [
        {"name": "shell_triax", "material": "glass_triax", "thickness": _table([0, 1], [0.002, 0.002]),
         "start_nd_arc": _table([0, 1], [0.0, 0.0]), "end_nd_arc": _table([0, 1], [1.0, 1.0])},
        {"name": "spar_cap_ss", "material": "carbon_ud",
         "thickness": _table([0.0, 0.6, 0.6001, 1.0], [0.02, 0.02, 0.0, 0.0]),
         "start_nd_arc": _table([0, 1], [0.20, 0.22]), "end_nd_arc": _table([0, 1], [0.32, 0.34])},
        {"name": "web_biax", "web": "fore_web", "thickness": _table([0, 1], [0.004, 0.004]),
         "start_nd_arc": _table([0, 1], [0.0, 0.0]), "end_nd_arc": _table([0, 1], [1.0, 1.0])},
    ],
}


@pytest.fixture(scope="module")
def placed(geo):
    return windio_layer_extents(STRUCTURE, geo, Z_OF_S, zs=np.linspace(0.0, 5.0, 11))


def test_a_web_layer_whose_web_the_file_lacks_is_skipped(placed):
    extents, skipped = placed
    assert skipped == ("web_biax",)
    assert {e.layer for e in extents} == {"shell_triax", "spar_cap_ss"}
    assert check_layer_extents(extents) == []


def test_the_full_loop_layer_covers_every_loop_partition_whole(geo, placed):
    extents, _ = placed
    shell = [e for e in extents if e.layer == "shell_triax"]
    hosts = {r.name for r in geo.section_at(2.5).shell_graph().loop}
    assert hosts <= {e.host for e in shell}
    for e in shell:
        t0, t1 = e.t_window(2.5)
        assert float(t0) == pytest.approx(0.0, abs=1e-8) and float(t1) == pytest.approx(1.0, abs=1e-8)


def test_outer_first_gives_the_outer_layer_the_higher_position(placed):
    extents, _ = placed
    pos = {e.layer: e.position for e in extents}
    assert pos["shell_triax"] > pos["spar_cap_ss"]


def test_the_cap_layer_stops_where_its_thickness_does(placed):
    extents, _ = placed
    cap = [e for e in extents if e.layer == "spar_cap_ss"]
    assert cap
    assert max(e.z_range[1] for e in cap) == pytest.approx(3.0, abs=1e-6)
    assert 3.0 in [pytest.approx(z) for z in drop_stations(extents, 0.0, 5.0)]


def test_on_the_mesh_the_cap_layer_is_suction_side_and_inside_the_shell(geo, placed):
    extents, _ = placed
    mesh = shell_mesh(geo, h=0.25, method="partition", sub_partitions=extents)
    a = assign_layer_extents(mesh, geo, extents)
    assert not a.straddles.any()
    with_cap = [i for i in range(len(mesh.elements)) if "spar_cap_ss" in a.layers[i]]
    assert with_cap
    assert {mesh.side[i] for i in with_cap} == {"suction_surface"}
    for i in with_cap:
        assert a.layers[i] == ("spar_cap_ss", "shell_triax")
    out = apply_layer_extents(mesh, geo, extents)
    skin = [i for i, s in enumerate(mesh.surface) if s == "skin"]
    assert all(a.covered[i] for i in skin)
    assert all("shell_triax" in out.layers[i] for i in skin)


def test_layer_extents_from_a_written_file(geo):
    from implicit_geometry_kernel.blade import layer_extents_from_windio, write_windio

    doc = write_windio(geo, version="2.0")
    doc.setdefault("components", {}).setdefault("blade", {})["structure"] = STRUCTURE
    back = BladeGeometry.from_windio(doc)
    extents, skipped = layer_extents_from_windio(doc, back)
    assert {e.layer for e in extents} == {"shell_triax", "spar_cap_ss"}
    assert "web_biax" in skipped


def test_a_zero_width_window_places_nothing_there(geo):
    # A cap whose window closes to zero width at the root: start == end there.
    structure = {"layers": [
        {"name": "cap", "material": "carbon_ud", "thickness": _table([0, 1], [0.02, 0.02]),
         "start_nd_arc": _table([0.0, 0.2, 1.0], [0.25, 0.20, 0.22]),
         "end_nd_arc": _table([0.0, 0.2, 1.0], [0.25, 0.32, 0.34])},
    ]}
    extents, skipped = windio_layer_extents(structure, geo, Z_OF_S, zs=np.linspace(0.0, 5.0, 11))
    assert skipped == ()
    assert extents and check_layer_extents(extents) == []
    # Not a wrap of the whole loop at the root: no extent reaches z = 0.
    assert min(e.z_range[0] for e in extents) == pytest.approx(0.5)
    for e in extents:
        t0, t1 = e.t_window(2.5)
        assert float(t1) - float(t0) < 1.0


def test_a_window_whose_start_passes_its_end_has_closed(geo):
    """BG-130: a filler that narrows to nothing is not read as a wrap of the rest of the loop."""
    structure = {"layers": [
        {"name": "le_filler", "material": "foam", "thickness": _table([0, 1], [0.01, 0.01]),
         "start_nd_arc": _table([0.0, 1.0], [0.40, 0.46]),
         "end_nd_arc": _table([0.0, 1.0], [0.60, 0.44])},
    ]}
    extents, skipped = windio_layer_extents(structure, geo, Z_OF_S, zs=np.linspace(0.0, 5.0, 21))
    assert skipped == () and extents
    # start and end meet at grid 10/11 (z = 4.55 m): past it the window is closed
    assert max(e.z_range[1] for e in extents) < 4.55
    for e in extents:
        for z in np.linspace(*e.z_range, 5):
            t0, t1 = e.t_window(float(z))
            assert float(t1) - float(t0) < 1.0 or e.host.endswith("leading_edge")


def test_a_wrap_that_starts_at_arc_one_places_nothing_on_the_far_side(geo):
    """BG-131: the wrap's empty piece from arc 1 to arc 1 is no sliver on the pressure side."""
    structure = {"layers": [
        {"name": "te_panel", "material": "glass_triax", "thickness": _table([0, 1], [0.002, 0.002]),
         "start_nd_arc": _table([0, 1], [1.0, 1.0]), "end_nd_arc": _table([0, 1], [0.15, 0.15])},
    ]}
    extents, skipped = windio_layer_extents(structure, geo, Z_OF_S, zs=np.linspace(0.0, 5.0, 11))
    assert skipped == () and extents
    assert all("suction" in e.host for e in extents)


def test_near_a_small_tip_a_suction_window_stays_off_the_pressure_skin():
    """BG-135: where the section is small, a run's trailing-edge end lands on the other
    surface; the pressure skin then took a sliver of a suction-side window."""
    from implicit_geometry_kernel.blade.windio_layers import _windows_on_loop

    stations = [Station(0.0, 1.0, Airfoil.naca4("2424"), pitch_axis=0.3),
                Station(5.0, 0.05, Airfoil.naca4("2412"), pitch_axis=0.3)]
    tip = BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.3, trailing_edge="pinch")
    on = _windows_on_loop(tip, 5.0, 0.2, 0.4)
    assert set(on) == {"skin_suction_surface"}
    whole = _windows_on_loop(tip, 5.0, 0.0, 1.0)
    assert set(whole.values()) == {(0.0, 1.0)}


def _te_band_structure(width: float) -> dict:
    """A suction trailing-edge band ``width`` metres wide, its end a placeholder 1 (synthetic)."""
    band = {"name": "te_band", "start_nd_arc": _table([0, 1], [0.0, 0.0]),
            "end_nd_arc": _table([0, 1], [1.0, 1.0]),
            "width": {"defines": ["end_nd_arc"], **_table([0, 0.5, 1], [width, width, width])}}
    ref = {h: {"anchor": {"name": "te_band", "handle": h}} for h in ("start_nd_arc", "end_nd_arc")}
    return {"anchors": [band],
            "layers": [{"name": "te_ud", "material": "glass_ud",
                        "thickness": _table([0, 1], [0.003, 0.003]), **ref}]}


def test_an_anchor_arc_given_as_a_width_is_that_width_along_the_surface(geo):
    """BG-139: the file's own end table is a placeholder; the width in metres defines it.

    Checked where the width is given; between those samples the arc is linear.
    """
    from implicit_geometry_kernel.blade import layer_extents_from_windio, write_windio
    from implicit_geometry_kernel.blade.loft.loft_tables import side_curves
    from implicit_geometry_kernel.blade.windio_arc import _arc_lengths, resolve_arc_widths

    width = 0.25
    structure = _te_band_structure(width)
    resolved = resolve_arc_widths(structure, geo, Z_OF_S)
    (band,) = resolved["anchors"]
    assert structure["anchors"][0]["end_nd_arc"]["values"] == [1.0, 1.0]  # input untouched
    for z in (0.0, 2.5, 5.0):
        chord, _tw, _pa, _off, surfaces = geo.interpolate(z)
        x, upper, xl, lower = side_curves(surfaces)  # each side's own curve (BG-184)
        surface = _arc_lengths(np.asarray(x), np.asarray(upper), np.asarray(lower), xl)[0]  # unit chord
        end = float(np.interp(z / 5.0, band["end_nd_arc"]["grid"], band["end_nd_arc"]["values"]))
        assert end * surface * chord == pytest.approx(width, rel=1e-9)

    doc = write_windio(geo, version="2.0")
    doc["components"]["blade"]["structure"] = structure
    back = BladeGeometry.from_windio(doc)
    extents, skipped = layer_extents_from_windio(doc, back)
    assert skipped == ()
    hosts = {e.host for e in extents}
    assert hosts and not any("leading_edge" in h or "pressure" in h for h in hosts)


def test_a_layer_is_not_there_past_the_ends_of_its_thickness_table():
    """BG-227: a cap whose table runs from 20 to 80 % span was held to the root and the tip."""
    from implicit_geometry_kernel.blade.windio_layers import _thickness_at

    foil = Airfoil.naca4("2430").with_te_thickness(0.06, spacing="cosine")
    blade = BladeGeometry([Station(0.0, 2.0, foil, pitch_axis=0.35), Station(5.0, 2.0, foil, pitch_axis=0.35)],
                          "0A-LC-0R", 0.006, pitch_axis=0.35, trailing_edge="medial")
    cap = {"name": "cap", "material": "carbon_ud", "thickness": _table([0.2, 0.6, 0.8], [0.03, 0.05, 0.02]),
           "start_nd_arc": _table([0, 1], [0.2, 0.2]), "end_nd_arc": _table([0, 1], [0.3, 0.3])}
    (placed,), skipped = windio_layer_extents({"layers": [cap]}, blade, Z_OF_S)
    assert skipped == () and placed.z_range == pytest.approx((1.0, 4.0), abs=1e-6)
    # a table of one value has no ends
    assert _thickness_at(3.0, np.array([0.0]), np.array([0.01])) == 0.01


@pytest.mark.parametrize("own_table", [False, True])
@pytest.mark.parametrize("handle", ["end_nd_arc", "start_nd_arc"])
def test_a_width_beside_a_blunt_trailing_edge_starts_at_its_corner(own_table, handle):
    """BG-226: arc 0 is the middle of the base, and the width was measured from there."""
    from implicit_geometry_kernel.blade.windio_arc import _arc_lengths, resolve_arc_widths

    chord, width = 2.0, 0.2
    foil = Airfoil.naca4("2430").with_te_thickness(0.15, spacing="cosine")
    blade = BladeGeometry([Station(0.0, chord, foil, pitch_axis=0.35), Station(5.0, chord, foil, pitch_axis=0.35)],
                          "0A-LC-0R", 0.006, pitch_axis=0.35, trailing_edge="medial")
    x, upper, lower = (np.asarray(v, float) for v in blade.interpolate(2.5)[-1])
    surface, with_base = (chord * v for v in _arc_lengths(x, upper, lower))
    half_base = 0.5 * (with_base - surface)  # the open base's two halves, either side of arc 0
    assert half_base > 0.05 * chord
    for convention, corner, length in (("with_base", half_base, with_base), ("surface", 0.0, surface)):
        edge = (corner + width) / length
        if handle == "start_nd_arc":
            edge = 1.0 - edge
        fixed, placeholder = (0.0, 1.0) if handle == "end_nd_arc" else (1.0, 0.0)
        own = edge if own_table else placeholder
        other = "start_nd_arc" if handle == "end_nd_arc" else "end_nd_arc"
        band = {"name": "te", other: _table([0, 1], [fixed, fixed]), handle: _table([0, 1], [own, own]),
                "width": {"defines": [handle], **_table([0, 1], [width, width])}}
        (got,) = resolve_arc_widths({"anchors": [band]}, blade, Z_OF_S, arc_convention=convention)["anchors"]
        assert got[handle]["values"] == pytest.approx([edge] * len(got[handle]["values"]), abs=1e-9)
        band["width"]["values"] = [0.0, 0.0]
        (got,) = resolve_arc_widths({"anchors": [band]}, blade, Z_OF_S, arc_convention=convention)["anchors"]
        assert set(got[handle]["values"]) == {fixed}  # no width, no band


def test_a_partition_that_goes_and_comes_back_between_two_samples_is_seen(geo, monkeypatch):
    """BG-141: a sliver bay gone over part of the span, with the same partitions at both samples."""
    from implicit_geometry_kernel.blade import windio_layers

    def hosts(_geo, z):
        return frozenset({"skin"} if 2.0 <= z < 3.0 else {"skin", "sliver"})

    monkeypatch.setattr(windio_layers, "_hosts", hosts)
    changes = windio_layers._partition_changes(geo, [0.0, 5.0])
    assert [(round(a, 4), round(b, 4)) for a, b in changes] == [(2.0, 2.0), (3.0, 3.0)]
    assert all(b - a <= windio_layers._EVENT_SIDE for a, b in changes)


@pytest.mark.parametrize("convention", ["surface", "with_base"])
def test_the_trailing_edge_panel_takes_only_the_layers_that_reach_it(convention):
    """BG-151: the panel's two ends lie either side of the seam, near arc 0 and arc 1, and it
    was read as the whole loop: every layer of the section had a piece on it."""
    foil = Airfoil.naca4("2430").with_te_thickness(0.06, spacing="cosine")
    blade = BladeGeometry([Station(0.0, 2.0, foil, pitch_axis=0.35), Station(5.0, 1.6, foil, pitch_axis=0.35)],
                          "0A-LC-0R", 0.006, pitch_axis=0.35, trailing_edge="medial")
    arcs = {"skin": (0.0, 1.0), "cap_ss": (0.3, 0.4), "cap_ps": (0.6, 0.7), "te_ss": (0.0, 0.1),
            "te_ps": (0.9, 1.0), "round_te": (0.95, 0.05)}
    layers = [{"name": n, "material": "m", "thickness": _table([0, 1], [0.002, 0.002]),
               "start_nd_arc": _table([0, 1], [a, a]), "end_nd_arc": _table([0, 1], [b, b])}
              for n, (a, b) in arcs.items()]
    extents, skipped = windio_layer_extents({"layers": layers}, blade, Z_OF_S, arc_convention=convention)
    on = {e.layer: tuple(float(t) for t in e.t_window(2.0)) for e in extents if e.host == "trailing_edge_closure"}
    assert skipped == () and set(on) == {"skin", "te_ss", "te_ps", "round_te"}
    assert on["skin"] == (0.0, 1.0) and on["round_te"] == pytest.approx((0.0, 1.0))
    # the suction side's band runs from the suction skin to the middle, the pressure side's from there on
    (start, seam), (seam_ps, end) = on["te_ss"], on["te_ps"]
    assert start == pytest.approx(0.0) and end == pytest.approx(1.0) and seam == pytest.approx(seam_ps)
    assert 0.4 < seam < 0.6


def test_a_width_that_defines_one_arc_is_not_evidence_of_the_arc_convention():
    """BG-226: only an anchor whose width spans both of its arcs measures the arc length;
    a trailing-edge band, whose other table may be a placeholder, must not decide it."""
    from implicit_geometry_kernel.blade.windio_arc import _arc_lengths, detect_arc_convention

    chord = 2.0
    foil = Airfoil.naca4("2430").with_te_thickness(0.15, spacing="cosine")
    blade = BladeGeometry([Station(0.0, chord, foil, pitch_axis=0.35), Station(5.0, chord, foil, pitch_axis=0.35)],
                          "0A-LC-0R", 0.006, pitch_axis=0.35, trailing_edge="medial")
    x, upper, lower = (np.asarray(v, float) for v in blade.interpolate(2.5)[-1])
    surface, with_base = (chord * v for v in _arc_lengths(x, upper, lower))
    cap = {"name": "cap", "start_nd_arc": _table([0, 1], [0.25, 0.25]), "end_nd_arc": _table([0, 1], [0.35, 0.35]),
           "width": {"defines": ["start_nd_arc", "end_nd_arc"], **_table([0, 1], [0.1 * with_base] * 2)}}
    for end in (1.0, (0.5 * (with_base - surface) + 0.2) / with_base):  # placeholder, then the file's own
        band = {"name": "te", "start_nd_arc": _table([0, 1], [0.0, 0.0]), "end_nd_arc": _table([0, 1], [end, end]),
                "width": {"defines": ["end_nd_arc"], **_table([0, 1], [0.2, 0.2])}}
        evidence = detect_arc_convention({"anchors": [cap, band]}, blade, Z_OF_S)
        assert evidence.convention == "with_base" and evidence.detected
        assert {row[0] for row in evidence.samples} == {"cap"}


def test_a_rib_without_a_thickness_takes_only_the_skin_layers_at_the_tip():
    """BG-227: a skin layer that ends before the tip is not part of the tip's skin gauge."""
    from implicit_geometry_kernel.blade.windio import transverse_members_from_windio

    structure = {"layers": [
        {"name": "shell_triax", "thickness": _table([0, 1], [0.002, 0.002])},
        {"name": "skin_root_uniax", "thickness": _table([0.0, 0.5, 0.8], [0.01, 0.005, 0.001])}],
        "ribs": [{"name": "rib", "nd_span": 0.5}]}
    (rib,) = transverse_members_from_windio(structure, Z_OF_S)
    assert rib.thickness == pytest.approx(0.002)
