"""windIO layers placed as layer extents (decision 0028)."""

from dataclasses import replace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.windio_layers import windio_layer_extents
from implicit_geometry_kernel.mesh import apply_layer_extents, assign_layer_extents, shell_mesh
from implicit_geometry_kernel.structure import LayerExtent, TableLaw, check_layer_extents, drop_stations

#: A band placed on the skin's mid-line, half a skin inside the outer line its arcs are measured on:
#: 2 mm in from a nose of 36 mm radius, and flat elements on it.
BAND_ON_THE_MID_LINE = 0.05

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
    # It opens at the root, so it starts there with the narrowest window (BG-284), not as a wrap of the whole loop.
    assert min(e.z_range[0] for e in extents) == 0.0
    for e in extents:
        if e.z_range[0] == 0.0:
            t0, t1 = e.t_window(0.0)
            assert 0.0 < float(t1) - float(t0) < 1.01e-4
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


def test_a_width_in_metres_holds_at_the_rows_of_the_chord():
    """BG-286: the arc a width gives was worked out at the aerofoil positions, not where the chord bends between them."""
    from implicit_geometry_kernel.blade.loft.loft_tables import side_curves
    from implicit_geometry_kernel.blade.windio_arc import _arc_lengths, resolve_arc_widths

    foil = Airfoil.naca4("2418")
    blade = BladeGeometry([Station(0.0, 2.0, foil), Station(5.0, 1.0, foil)], "2D-F-LC-0R", 0.004,
                          chord=([0.0, 2.0, 5.0], [2.0, 3.0, 1.0]), pitch_axis=0.3)
    (band,) = resolve_arc_widths(_te_band_structure(0.25), blade, Z_OF_S)["anchors"]
    for z in (0.0, 2.0, 5.0):
        chord, _tw, _pa, _off, surfaces = blade.interpolate(z)
        x, upper, xl, lower = side_curves(surfaces)
        around = chord * _arc_lengths(np.asarray(x), np.asarray(upper), np.asarray(lower), xl)[0]
        assert float(np.interp(z / 5.0, *(band["end_nd_arc"][k] for k in ("grid", "values")))) * around == pytest.approx(0.25, rel=1e-9)


def test_a_layer_is_not_there_past_the_ends_of_its_thickness_table():
    """BG-227: a cap whose table runs from 20 to 80 % span was held to the root and the tip."""
    from implicit_geometry_kernel.blade.windio_layers import _live_pieces, _thickness_at

    foil = Airfoil.naca4("2430").with_te_thickness(0.06, spacing="cosine")
    blade = BladeGeometry([Station(0.0, 2.0, foil, pitch_axis=0.35), Station(5.0, 2.0, foil, pitch_axis=0.35)],
                          "0A-LC-0R", 0.006, pitch_axis=0.35, trailing_edge="medial")
    cap = {"name": "cap", "material": "carbon_ud", "thickness": _table([0.2, 0.6, 0.8], [0.03, 0.05, 0.02]),
           "start_nd_arc": _table([0, 1], [0.2, 0.2]), "end_nd_arc": _table([0, 1], [0.3, 0.3])}
    (placed,), skipped = windio_layer_extents({"layers": [cap]}, blade, Z_OF_S)
    assert skipped == () and placed.z_range == pytest.approx((1.0, 4.0), abs=1e-6)
    # a table of one value has no ends
    (piece,) = _live_pieces(np.array([0.0]), np.array([0.01]))
    assert _thickness_at(3.0, *piece) == 0.01


def _patch(grid, thickness, start=(0.45, 0.45), end=(0.55, 0.55), arc_grid=(0, 1)):
    return {"layers": [{"name": "patch", "material": "m", "thickness": _table(grid, thickness),
                        "start_nd_arc": _table(arc_grid, start), "end_nd_arc": _table(arc_grid, end)}]}


@pytest.fixture(scope="module")
def prism():
    foil = Airfoil.naca4("2418")
    return BladeGeometry([Station(0.0, 1.0, foil), Station(5.0, 1.0, foil)], "2D-F-LC-0R", 0.004,
                         spar_cap_thickness=0.008, shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.fixture
def few_probes(monkeypatch):
    """The prism's partitions never change, so a few probes along the span see all there is."""
    from implicit_geometry_kernel.blade import windio_layers

    monkeypatch.setattr(windio_layers, "_PROBES", 4)


RAMPS = ([0.0, 0.2, 0.4, 0.6, 0.8, 1.0], [0.0, 0.0, 0.002, 0.002, 0.0, 0.0])


@pytest.mark.parametrize("grid, thickness, spans", [
    (*RAMPS, [(1.0, 4.0)]),                                                               # it fades to the zero rows
    ([0.0, 0.3, 0.5, 0.7, 1.0], [0.002, 0.002, 0.0, 0.002, 0.002], [(0.0, 2.5), (2.5, 5.0)]),    # to nothing and back
    ([0.0, 0.2, 0.2, 0.6, 0.6, 1.0], [0.0, 0.0, 0.002, 0.002, 0.0, 0.0], [(1.0, 3.0)]),   # a position given twice: a step
    ([0.0, 0.6, 0.6001, 1.0], [0.02, 0.02, 0.0, 0.0], [(0.0, 3.0)]),                      # 20 mm gone within 0.5 mm: a step
    ([0.2, 0.8], [0.002, 0.002], [(1.0, 4.0)]),                                           # the table's own ends
    ([0.0, 0.2, 0.4, 0.6, 1.0], [0.002, 0.002, None, 0.002, 0.002], [(0.0, 1.0), (3.0, 5.0)]),   # a missing value
])
def test_a_layer_reaches_the_row_where_its_thickness_is_zero(prism, few_probes, grid, thickness, spans):
    """BG-273: it began at its first row with thickness and ended at its last."""
    extents, skipped = windio_layer_extents(_patch(grid, thickness), prism, Z_OF_S)
    assert skipped == ()
    for host in {e.host for e in extents}:
        mine = sorted(e.z_range for e in extents if e.host == host)
        assert np.allclose(mine, spans, rtol=0.0, atol=1e-7)
    known = [(5.0 * g, t) for g, t in zip(grid, thickness) if t]
    for z, t in known:
        assert max(float(e.thickness_at(0.5, z)) for e in extents
                   if e.z_range[0] - 1e-7 <= z <= e.z_range[1] + 1e-7) == pytest.approx(t)


TWICE = ([0.0, 0.5, 0.5, 1.0], [0.004, 0.004, 0.002, 0.002])


def test_a_thickness_step_at_a_position_given_twice_has_both_values(prism, few_probes):
    """BG-273: the first value of the two was not read, so the layer thinned all the way from the row before."""
    extents, _ = windio_layer_extents(_patch(*TWICE), prism, Z_OF_S)
    for host in {e.host for e in extents}:
        inboard, outboard = sorted((e for e in extents if e.host == host), key=lambda e: e.z_range)
        assert np.allclose([inboard.z_range, outboard.z_range], [(0.0, 2.5), (2.5, 5.0)], rtol=0.0, atol=1e-7)
        assert (inboard.thickness, outboard.thickness) == (0.004, 0.002)


@pytest.mark.parametrize("zs", [None, [0.0, 1.0, 2.3, 2.8, 4.0, 5.0]])
def test_a_blade_whose_skin_thickness_steps_at_a_position_given_twice(prism, few_probes, zs):
    """The section, the mesh's wall and its layers all have the step the file gives, and the mesh a row on it (BG-273)."""
    from implicit_geometry_kernel import write_windio
    from implicit_geometry_kernel.blade import BladeField, blade_from_windio, layer_extents_from_windio, probe
    from implicit_geometry_kernel.mesh import section_solid_mesh

    doc = write_windio(prism, version="2.0")
    skin = {"name": "shell", "thickness": _table(*TWICE), "start_nd_arc": _table([0, 1], [0.0, 0.0]),
            "end_nd_arc": _table([0, 1], [1.0, 1.0])}
    doc["components"]["blade"]["structure"] = {"webs": [], "layers": [skin]}
    blade = blade_from_windio(doc)
    for z, wall in ((1.0, 0.004), (2.49, 0.004), (2.5, 0.002), (4.0, 0.002)):
        assert blade.section_at(z).shell_graph().loop[0].layer_thicknesses_m[0] == pytest.approx(wall)
    extents, _ = layer_extents_from_windio(doc, blade)
    mesh = shell_mesh(blade, h=0.5, sub_partitions=extents, **({} if zs is None else {"zs": zs}))
    layered = apply_layer_extents(mesh, blade, extents)
    for i, surface in enumerate(mesh.surface):
        z = np.asarray(mesh.nodes)[list(mesh.elements[i]), 2]
        assert z.max() < 2.5 + 1e-6 or z.min() > 2.5 - 1e-6
        if surface == "skin":
            wall = 0.004 if z.mean() < 2.5 else 0.002
            assert np.allclose(mesh.thickness[i], wall, rtol=1e-6, atol=0.0)
            assert layered.layers[i] == ("shell",) and layered.layer_thicknesses[i] == pytest.approx((wall,))
    if zs is None:
        # on the step itself a section has the layer once, with the wall of the bay that begins there
        cut = probe(BladeField(blade), 2.5)
        assert {k for k in cut.layer_assignment(extents).layers} == {("shell",)}
        assert np.allclose(cut.layer_assignment(extents).layer_thicknesses, 0.002, rtol=1e-6, atol=0.0)
        solid = section_solid_mesh(cut, element_size=0.05, extents=extents)
        assert set(map(str, solid.layer)) - {k for k in map(str, solid.layer) if "core" in k} == {"shell"}


def test_a_layer_whose_width_closes_with_its_thickness_reaches_the_zero_row(prism, few_probes):
    """BG-273: the file closes a band's window on the row where its thickness is zero."""
    arcs = [0.5, 0.5, 0.45, 0.45, 0.5, 0.5], [0.5, 0.5, 0.55, 0.55, 0.5, 0.5]
    extents, skipped = windio_layer_extents(_patch(*RAMPS, *arcs, RAMPS[0]), prism, Z_OF_S)
    assert skipped == () and {e.host.split(":")[0] for e in extents} == {"skin_suction_surface", "skin_pressure_surface"}
    for e in extents:
        assert np.allclose(e.z_range, (1.0, 4.0), rtol=0.0, atol=1e-7)
        for z in e.z_range:
            t0, t1 = (float(v) for v in e.t_window(z))
            assert 0.0 < t1 - t0 < 1.01e-4 and float(e.thickness_at(t0, z)) == 0.0


EDGES = {   # rows of the thickness, start and end arcs; the span the layer has; its opening's integral over s
    "closes between two rows": ([0.0, 1.0], ([0, 1], [0.05, 0.35]), ([0, 1], [0.2, 0.2]), (0.0, 2.5), 0.0375),
    "opens between two rows": ([0.0, 0.25, 0.5, 0.75, 1.0], ([0, 1], [0.35, 0.05]), ([0, 1], [0.2, 0.2]), (2.5, 5.0), 0.0375),
    "is open at one row only": ([0.0, 1.0], ([0, 1], [0.06, 0.06]), ([0, 0.4, 0.5, 0.6, 1], [0.02, 0.02, 0.18, 0.02, 0.02]),
                                (2.125, 2.875), 0.009),
    "bends at a row of its own": ([0.0, 1.0], ([0, 1], [0.02, 0.02]), ([0, 0.5, 1], [0.05, 0.18, 0.05]), (0.0, 5.0), 0.095),
    "closes in a step": ([0.0, 1.0], ([0, 1], [0.06, 0.06]), ([0, 0.5, 0.5001, 1], [0.18, 0.18, 0.03, 0.03]), (0.0, 2.5), 0.06),
}


@pytest.mark.parametrize("case", EDGES)
def test_a_layers_edges_follow_their_own_rows_and_meet_where_the_file_says(prism, few_probes, case):
    """A layer stopped at the last sample where it was open (BG-284), and a bend between two samples was missed (BG-286)."""
    grid, start, end, span, opening = EDGES[case]
    structure = _patch(grid, [0.002] * len(grid))
    structure["layers"][0] |= {"start_nd_arc": _table(*start), "end_nd_arc": _table(*end)}
    extents, skipped = windio_layer_extents(structure, prism, Z_OF_S)
    assert skipped == ()
    assert np.allclose((min(e.z_range[0] for e in extents), max(e.z_range[1] for e in extents)), span, rtol=0.0, atol=1e-7)
    length = {run.name: np.linalg.norm(np.diff(np.asarray(run.points)[:, :2], axis=0), axis=1).sum()
              for run in prism.section_at(1.0).shell_graph().loop}
    area = sum(length[e.host] * np.trapezoid([np.ptp(e.t_window(z)) for z in zs], zs)
               for e in extents for zs in [np.linspace(*e.z_range, 401)])
    outline = np.linalg.norm(np.diff(np.asarray(prism.oml_polyline(1.0))[:, :2], axis=0), axis=1).sum()
    assert area == pytest.approx(opening * 5.0 * outline, rel=BAND_ON_THE_MID_LINE)


@pytest.mark.parametrize("end, there", [
    (([0, 0.4, 0.4, 1], [1.0, 1.0, 0.7, 0.7]), {0.3: 0.006, 0.45: 0.0}),   # the loop opens in a step, between two rows of the thickness
    (([0, 1], [1.0, 1.0]), {0.3: 0.006, 0.45: 0.006}),
])
def test_the_skin_gauge_reads_a_layers_arcs_at_their_own_rows(end, there):
    """BG-286: whether a layer goes all round was asked at its thickness's rows alone."""
    from implicit_geometry_kernel.blade.windio_blade import _whole_loop_table

    layer = {"name": "skin", "thickness": _table([0, 1], [0.006, 0.006]),
             "start_nd_arc": _table([0, 1], [0.0, 0.0]), "end_nd_arc": _table(*end)}
    table = _whole_loop_table(layer, {})
    for s, thickness in there.items():
        assert np.interp(s, table["grid"], table["values"]) == pytest.approx(thickness, abs=1e-9)


def _with_base(extra):
    base = {"name": "base", "material": "m", "thickness": _table([0, 1], [0.004, 0.004]),
            "start_nd_arc": _table([0, 1], [0.0, 0.0]), "end_nd_arc": _table([0, 1], [1.0, 1.0])}
    return {"layers": [base, *extra["layers"]]}


@pytest.mark.parametrize("lines", ["all", "span"])
def test_the_mesh_has_the_ramps_volume_and_no_layer_of_no_thickness(prism, few_probes, lines):
    """The patch's volume on the shell is the file's: linear between its rows, two thirds of the full length's (BG-273)."""
    extents, _ = windio_layer_extents(_with_base(_patch(*RAMPS)), prism, Z_OF_S)
    extents = [replace(e, mesh_lines=lines) for e in extents]
    mesh = apply_layer_extents(shell_mesh(prism, h=0.5, sub_partitions=extents), prism, extents)
    x = np.asarray(mesh.nodes)
    volume = dict.fromkeys([*(e.layer for e in extents)], 0.0)
    for element, layers, thick in zip(mesh.elements, mesh.layers, mesh.layer_thicknesses):
        assert all(t > 0.0 for t in thick)
        if "base" not in layers:
            continue  # a web's own wall
        p = x[list(element)]
        area = 0.5 * np.linalg.norm(sum(np.cross(a, b) for a, b in zip(p, np.roll(p, -1, axis=0))))
        for key, t in zip(layers, thick):
            volume[key] += t * area
    # The band is a tenth of the outer line, the base all of the mid-line; the full thickness is 1 m long, each ramp 1 m.
    outline = np.asarray(prism.oml_polyline(2.5))[:, :2]
    band = 0.1 * np.linalg.norm(np.diff(outline, axis=0), axis=1).sum()
    assert volume["patch"] == pytest.approx(band * 0.002 * 2.0, rel=BAND_ON_THE_MID_LINE)


def test_no_section_lists_a_layer_where_its_thickness_is_zero(prism, few_probes):
    """A cut on the row where a layer has faded to nothing does not have it (BG-273)."""
    from implicit_geometry_kernel.blade import BladeField, probe
    from implicit_geometry_kernel.mesh import section_solid_mesh

    extents, _ = windio_layer_extents(_with_base(_patch(*RAMPS)), prism, Z_OF_S)
    host = next(e.host for e in extents if e.layer == "patch" and "suction" in e.host)
    for z, there in ((1.0, False), (1.5, True), (4.0, False)):
        cut = probe(BladeField(prism), z)
        segments = cut.layer_assignment(extents)
        assert any("patch" in keys for keys in segments.layers) == there
        assert all(t > 0.0 for thick in segments.layer_thicknesses for t in thick)
        (point,) = cut.point_layers(extents, host, [0.1]).layers
        assert ("patch" in point) == there
        solid = section_solid_mesh(cut, element_size=0.05, extents=extents)
        assert ("patch" in set(map(str, solid.layer))) == there


def test_an_element_does_not_have_a_layer_of_no_thickness(prism):
    """An extent whose thickness is zero over a stretch of its span is not listed there (BG-273)."""
    host = "skin_suction_surface:leading_edge"
    extents = [LayerExtent("base", host, (0.0, 1.0), 0.004, position=1),
               LayerExtent("fade", host, (0.0, 1.0), TableLaw([0.0, 2.0, 3.0, 5.0], [0.002, 0.0, 0.0, 0.002]), (0.0, 5.0))]
    mesh = shell_mesh(prism, h=0.5, sub_partitions=extents)
    found = assign_layer_extents(mesh, prism, extents)
    z = np.array([np.asarray(mesh.nodes)[list(e), 2].mean() for e in mesh.elements])
    for i, keys in enumerate(found.layers):
        if "base" in keys:
            assert ("fade" in keys) == (not 2.0 < z[i] < 3.0)
        assert all(t > 0.0 for t in found.layer_thicknesses[i])


def test_a_gauge_table_with_a_position_given_twice_keeps_its_step():
    """A cap's gauge from the file has both values of a step (BG-273)."""
    from implicit_geometry_kernel.blade.windio_blade import _gauge_law, _sum_tables

    gauge = _gauge_law(_sum_tables([_table([0.0, 0.6, 0.6, 1.0], [0.02, 0.02, 0.01, 0.01])]), Z_OF_S, 0.005)
    assert [gauge(z) for z in (1.0, 2.99, 3.0, 4.0)] == pytest.approx([0.02, 0.02, 0.01, 0.01])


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


def test_a_gauge_beside_the_row_where_it_fades_to_nothing_is_the_floor():
    """A round-off past the zero row the wall would be picometres thick, and the section cannot be built (BG-273)."""
    from implicit_geometry_kernel.blade.windio_blade import _gauge_law, _sum_tables

    gauge = _gauge_law(_sum_tables([_table([0.2, 0.4, 1.0], [0.0, 0.004, 0.004])]), Z_OF_S, 0.005)
    assert gauge(1.0) == gauge(1.0 + 1e-10) == 0.005
    assert gauge(1.5) == pytest.approx(0.002)


def test_a_cut_where_two_extents_of_one_layer_meet_has_the_one_that_begins():
    """The section cut and the section solid keep the same extents at a layer's step (BG-273)."""
    from implicit_geometry_kernel.blade import hosts
    from implicit_geometry_kernel.mesh import extent_checks

    skin = [LayerExtent("in", "skin", (0.0, 1.0), 0.004, (0.0, 2.5), layer="shell"),
            LayerExtent("out", "skin", (0.0, 1.0), 0.002, (2.5, 5.0), layer="shell"),
            LayerExtent("ends", "skin", (0.0, 1.0), 0.001, (0.0, 2.5), layer="other"),
            LayerExtent("whole", "skin", (0.0, 1.0), 0.001)]
    for extents_at in (hosts.extents_at, extent_checks.extents_at):
        assert [e.name for e in extents_at(skin, 2.5)] == ["out", "ends", "whole"]
        assert [e.name for e in extents_at(skin, 1.0)] == ["in", "ends", "whole"]
        assert [e.name for e in extents_at(skin, 5.0)] == ["out", "whole"]


@pytest.mark.parametrize("trailing_edge", ["pinch", "medial"])
@pytest.mark.parametrize("arc_convention", ["surface", "with_base"])
def test_a_strip_on_an_open_base_is_reported_with_its_area_bg292(trailing_edge, arc_convention):
    """A base 0.12 m high all along a 10 m blade, two strips that meet it and a skin all round.

    Together the strips cover the base's mid-line, 1.2 m2 less a skin's thickness or so: with ``"pinch"``
    the suction strip has it all, with ``"medial"`` each has its part. ``"with_base"`` arcs give each side's
    strip half of it."""
    from implicit_geometry_kernel.provenance import capture_events

    skin = 0.004
    foil = Airfoil.cst([0.30, 0.35, 0.30], [-0.15, -0.10, -0.05], te_thickness=0.06)
    geo = BladeGeometry([Station(z, 2.0, foil, twist=0.0, pitch_axis=0.3) for z in (0.0, 10.0)],
                        "0A-LC-0R", skin, pitch_axis=0.3, trailing_edge=trailing_edge)
    table = {"grid": [0.0, 1.0]}
    layers = [{"name": name, "material": "ud", "thickness": {**table, "values": [0.006, 0.006]},
               "start_nd_arc": {**table, "values": [a, a]}, "end_nd_arc": {**table, "values": [b, b]}}
              for name, a, b in (("ss", 0.0, 0.1), ("ps", 0.9, 1.0), ("skin", 0.0, 1.0), ("nose", 0.45, 0.55))]
    z_of_s = np.array([[0.0, 0.0], [1.0, 10.0]])
    with capture_events() as events:
        extents, _ = windio_layer_extents({"layers": layers}, geo, z_of_s, arc_convention=arc_convention)
    found = {e.data["layer"]: e.data for e in events if e.where == "blade.windio_layers.base"}
    assert set(found) == ({"ss"} if trailing_edge == "pinch" else {"ss", "ps"})
    assert all(d["side"] == {"ss": "suction", "ps": "pressure"}[n] for n, d in found.items())
    base = 10.0 * 0.12
    ends = 2.0 * skin * 10.0  # the area is measured on the wall's mid-line, which passes each corner a skin inside
    assert sum(d["area"] for d in found.values()) == pytest.approx(base, abs=ends)
    in_file = sum(d["area_in_file"] for d in found.values())
    assert in_file == 0.0 if arc_convention == "surface" else 0.0 < in_file <= 0.5 * base * len(found)
    # nothing is measured, and nothing moves, where nobody listens
    assert extents == windio_layer_extents({"layers": layers}, geo, z_of_s, arc_convention=arc_convention)[0]


def _layer_widths(geo, extents, zs) -> dict[tuple[str, float], float]:
    """Each layer's width in metres on the skin loop at ``zs``: its window of every partition times the wall's length."""
    out: dict[tuple[str, float], float] = {}
    for z in zs:
        length = {r.name: float(np.linalg.norm(np.diff(np.asarray(r.points, float)[:, :2], axis=0), axis=1).sum())
                  for r in geo.section_at(z).shell_graph().loop}
        for e in extents:
            if e.host in length and e.z_range[0] <= z <= e.z_range[1]:
                out[e.layer, z] = out.get((e.layer, z), 0.0) + length[e.host] * float(np.ptp(e.t_window(z)))
    return out


#: What a layer's width may change by, in outline lengths, between two numbers of aerofoil points. Both outlines have
#: their points on the same curve, so they differ by the chord error of the coarser: 1 / 24 of a piece's turn squared,
#: 1.6e-5 of the length for a circle drawn with 161 cosine points a side. A width has two edges and the wall's own length.
POINTS_TOL = 5e-5


@pytest.mark.parametrize("points", [241, pytest.param(481, marks=pytest.mark.xfail(
    strict=True, reason="BG-301 (#712): the flatback's base goes to the other side's wall"))])
def test_layer_widths_do_not_depend_on_the_number_of_aerofoil_points(points):
    """BG-298, BG-300: from a round root to a flatback, strips from the trailing edge and layers all round."""
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 90)))
    circle = Airfoil(np.vstack([np.column_stack([x[::-1], np.sqrt(x * (1.0 - x))[::-1]]),
                                np.column_stack([x[1:], -np.sqrt(x * (1.0 - x))[1:]])]))
    foils = [circle, circle, Airfoil.naca4("2430").with_te_thickness(0.10, spacing="cosine"), Airfoil.naca4("2421")]
    zs = (0.0, 2.0, 6.0, 10.0)
    arcs = {"te_ss": (0.0, 0.08), "cap_ss": (0.27, 0.4), "nose": (0.42, 0.57), "cap_ps": (0.6, 0.7), "te_ps": (0.92, 1.0)}
    layers = [{"name": n, "material": "m", "thickness": _table([0, 1], [0.002, 0.002]),
               "start_nd_arc": _table([0, 1], [a, a]), "end_nd_arc": _table([0, 1], [b, b])} for n, (a, b) in arcs.items()]
    z_of_s = np.array([[0.0, 0.0], [1.0, 10.0]])
    widths, around = [], 0.0
    for n in (161, points):
        geo = BladeGeometry([Station(z, 2.0, f, pitch_axis=0.35) for z, f in zip(zs, foils)], "0A-LC-0R", 0.006,
                            pitch_axis=0.35, trailing_edge="pinch", span_interp="linear", n_airfoil_points=n)
        extents, _ = windio_layer_extents({"layers": layers}, geo, z_of_s, arc_convention="surface")
        widths.append(_layer_widths(geo, extents, (0.5, 1.7, 2.6, 3.9, 5.5, 7.3)))
        around = float(np.linalg.norm(np.diff(geo.oml_polyline(0.5), axis=0), axis=1).sum())
    assert widths[0].keys() == widths[1].keys() and {n for n, _z in widths[0]} == set(arcs)
    worst = max(widths[0], key=lambda k: abs(widths[0][k] - widths[1][k]))
    assert widths[0][worst] == pytest.approx(widths[1][worst], abs=POINTS_TOL * around), worst


@pytest.mark.parametrize("points", [61, 161])
@pytest.mark.parametrize("te_gap", [0.0, 0.1])
def test_a_layer_is_read_on_both_surfaces_to_their_ends_and_not_on_the_base(points, te_gap):
    """BG-300: the last piece of a closed outline's pressure side was dropped as if it were an open one's base."""
    from implicit_geometry_kernel.blade.windio_layers import _oml_arc

    foil = Airfoil.naca4("0099").with_te_thickness(te_gap, spacing="cosine") if te_gap else Airfoil.naca4("0099")
    blade = BladeGeometry([Station(z, 2.0, foil, pitch_axis=0.5) for z in (0.0, 5.0)],
                          "0A-LC-0R", 0.006, pitch_axis=0.5, trailing_edge="pinch", n_airfoil_points=points)
    x, upper, lower = blade.interpolate(2.0)[-1]
    p, arc = _oml_arc(blade, 2.0)
    sides = sum(np.linalg.norm(np.diff(np.column_stack([x, y]), axis=0), axis=1).sum() for y in (upper, lower))
    assert np.linalg.norm(np.diff(p, axis=0), axis=1).sum() == pytest.approx(2.0 * sides, rel=1e-12)
    assert np.linalg.norm(p[0] - p[-1]) == pytest.approx(2.0 * te_gap, abs=1e-12) and arc[-1] == 1.0
