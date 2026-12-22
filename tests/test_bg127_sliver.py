"""BG-127 regression: narrow TE strip at web seed/termination events."""
from collections import Counter
from importlib import import_module
from types import SimpleNamespace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.trailing_edge import BOND_NAME, CLOSURE_NAME
from implicit_geometry_kernel.contract import InfeasibleSectionGeometry
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.quality.jacobian import ACCEPTABLE
from implicit_geometry_kernel.mesh.shell import stations
from implicit_geometry_kernel.mesh.shell import aft_patch
from implicit_geometry_kernel.provenance import capture_events
from tests.test_shell_topology import _09_geo


def test_event_bracket_preserves_narrow_strip_widths():
    row = [("cap", 0.0), ("seam", 0.0001)]
    args = ([0.0, 0.08], [SimpleNamespace(length=1.0)] * 2, [row, row],
            np.ones((2, 1), int), [True], [set(), set()], [set(), set()],
            [{}, {}], [True, True], 0.08)
    event = SimpleNamespace(kind="cap_closure_contact", bracket=(0.01, 0.011))
    rows = aft_patch._narrow_strip_rows(*args)
    assert rows
    assert aft_patch._narrow_strip_rows(*args, topology_events=[event]) == rows


def test_web_events_inside_one_defining_interval():
    web = SimpleNamespace(index=0, z0=None, z1=None)
    geo = SimpleNamespace(region_graph=SimpleNamespace(webs=[web]),
                          stations=[SimpleNamespace(z=z) for z in (0.0, 1.0)])

    def section(z):
        return SimpleNamespace(dropped_web_indices=() if 0.2 <= z < 0.4 else (0,))

    geo.section_at = section
    assert stations._drop_stations(geo) == pytest.approx([0.2, 0.4], abs=1e-7)
    seed, termination = stations._web_events(geo)
    assert (seed.feature, seed.change) == ("shear_web_0", "seed")
    assert (termination.feature, termination.change) == ("shear_web_0", "termination")
    assert termination.bracket[0] < 0.4 <= termination.bracket[1]


def test_alignment_requires_a_unique_interior_event():
    requested = (0.0, 0.25, 0.5, 0.75, 1.0)
    anchors = (0.0001, 0.2501, 0.4999, 0.5002, 0.75, 0.9999)
    with capture_events() as events:
        aligned = stations._align_requested_stations(requested, anchors, 0.0005)
    assert aligned == [0.0, 0.2501, 0.5, 0.75, 1.0]
    event, = events
    assert event.kind == "station_alignment"
    assert event.data == {"requested_z": 0.25, "aligned_z": 0.2501, "tolerance": 0.0005}


def test_prescribed_row_can_align_to_the_exact_cap_separation():
    geo = _09_geo("5D-F-PA-10R")
    requested = np.linspace(0, 12, 41)
    baseline = shell_mesh(geo, h=0.12, zs=requested, strict=True)
    mesh = shell_mesh(geo, h=0.12, zs=requested, strict=True, station_align_tol=0.0005)
    row = requested[7]
    event, = [z for z in baseline.stations if 2.10018 < z < 2.10019]
    assert set(requested) <= set(baseline.stations)
    assert set(requested) - {row} <= set(mesh.stations)
    assert row not in mesh.stations and event in mesh.stations
    assert mesh.build is not None
    record, = [e for e in mesh.build.events if e.kind == "station_alignment"]
    assert record.data == {"requested_z": row, "aligned_z": event, "tolerance": 0.0005}

    def suction_aspect(candidate):
        ids = [i for i, (z0, z1, side, s) in enumerate(zip(
            candidate.z0, candidate.z1, candidate.side, candidate.surface,
        )) if requested[6] <= z0 < z1 <= requested[8] and side == "suction_surface" and s == "skin"]
        assert ids and all(len(candidate.elements[i]) == 4 for i in ids)
        return candidate.element_quality["aspect"][ids].max()

    assert suction_aspect(mesh) < suction_aspect(baseline)


def test_aft_foot_guides_cover_each_inactive_interval_before_a_seed(monkeypatch):
    """The second seed sets the x/c on its own gap even after an earlier exit."""
    stable = {("junction", "fore", 0): 0.3, ("junction", "fore", 1): 0.7}
    a, b = (("junction", "aft", end) for end in (0, 1))
    real = [stable, stable | {a: 0.15, b: 0.85}, stable, stable,
            stable | {a: 0.10, b: 0.90}]
    lines = [row | {a: 0.12, b: 0.88} for row in real]
    u = np.linspace(0, 1, 11)
    xy = np.column_stack((2 * abs(u - 0.5), np.zeros_like(u)))
    loops = [SimpleNamespace(u=u, points=xy)] * len(real)
    geo = SimpleNamespace(section_at=lambda z: z)
    monkeypatch.setattr(aft_patch, "_chord_fracs", lambda cut, points: points[:, 0])
    guides = aft_patch._inboard_foot_guides(geo, range(len(real)), loops, ("fore", "aft"),
                                           real, lines, {}, False)
    for j, lo in ((0, 0.15), (2, 0.10), (3, 0.10)):
        assert guides[j] == pytest.approx({a: lo, b: 1 - lo})
    assert guides[1] == guides[4] == {}


def test_coincident_web_exits_use_their_own_verified_live_cut(monkeypatch):
    fore, aft = "shear_web_0", "shear_web_1"
    geo = SimpleNamespace(
        region_graph=SimpleNamespace(webs=(fore, aft)),
        _mesh_web_events=(
            stations.ShellEvent(1.0, "web_intersection", fore, "termination", bracket=(0.99, 1.0)),
            stations.ShellEvent(1.0, "web_intersection", aft, "termination", bracket=(0.98, 1.0)),
        ),
    )
    mesher = import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")

    def graph_at(geo, z):
        runs = tuple(SimpleNamespace(name=name, sampled_z=z) for name in (fore, aft))
        return SimpleNamespace(webs=runs, branches=())

    monkeypatch.setattr(mesher, "shell_graph_at", graph_at)
    exact = {(0, name): (SimpleNamespace(name=name), None) for name in (fore, aft)}
    bays, sources = mesher._member_intervals(geo, [0.0, 1.0], (fore, aft), exact)
    assert bays == {fore: {0}, aft: {0}}
    assert sources[1, fore][0].sampled_z == 0.99
    assert sources[1, aft][0].sampled_z == 0.98


def test_coincident_key_crossings_keep_their_sides():
    graph = SimpleNamespace(evaluate_anchors=lambda z: (("cap_hi", z), ("web_0", 1 - z)))
    events = stations._crossing_events(SimpleNamespace(region_graph=graph), (0.0, 1.0))
    assert [(event.z, event.side, event.feature) for event in events] == [
        (0.5, "pressure", "cap_hi|web_0"), (0.5, "suction", "cap_hi|web_0"),
    ]


@pytest.mark.parametrize("use_chord_table", [False, True])
def test_short_geometry_live_window_keeps_its_two_events(use_chord_table):
    foil = Airfoil.naca4("0024")
    peak = 0.537
    chord_rows = ((0, 1), (peak - 0.0003, 1), (peak, 2), (peak + 0.0003, 1), (1, 1))
    station_rows = (chord_rows[0], chord_rows[-1]) if use_chord_table else chord_rows
    defining = [Station(z, chord, foil, pitch_axis=0.3) for z, chord in station_rows]
    geo = BladeGeometry(defining, "2D-F-LC-0R", 0.004, pitch_axis=0.3,
                        spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        web_offsets=(0.4, 1.2),
                        chord=tuple(zip(*chord_rows)) if use_chord_table else None)
    entry, exit_ = stations._drop_stations(geo)
    assert entry < peak < exit_
    assert exit_ - entry < 0.001
    result = stations.mesh_stations(geo, h=0.1)
    assert entry in result and exit_ in result
    assert (entry, exit_) == stations._anchor_stations(geo, defining=False)[1:-1]


def test_web_event_does_not_use_a_displaced_cut():
    web = SimpleNamespace(index=0, z0=None, z1=None)
    geo = SimpleNamespace(region_graph=SimpleNamespace(webs=[web]),
                          stations=[SimpleNamespace(z=z) for z in (0.0, 1.0)])

    def section(z):
        if z == 0.375:
            raise InfeasibleSectionGeometry("unresolved transition section")
        return SimpleNamespace(z=z, dropped_web_indices=() if z >= 0.375 else (0,))

    geo.section_at = section
    assert stations._drop_stations(geo) == ()


def test_closure_contacts_inside_one_defining_interval():
    def section(z):
        on_cap = 0.2 <= z < 0.4
        closure = SimpleNamespace(name="trailing_edge_closure")
        suction = SimpleNamespace(kind="skin")
        pressure = SimpleNamespace(kind="cap" if on_cap else "skin")
        graph = SimpleNamespace(loop=(closure, suction, pressure), webs=(),
                                _aft_face_clipped=on_cap, _aft_face_vertex=(0, 0))
        return SimpleNamespace(shell_graph=lambda **_: graph)

    geo = SimpleNamespace(region_graph=SimpleNamespace(webs=()), section_at=section,
                          stations=[SimpleNamespace(z=z) for z in (0.0, 1.0)])
    assert stations._closure_contacts(geo, ()) == pytest.approx((0.2, 0.4), abs=1e-8)
    entering, leaving = stations._closure_events(geo, ())
    assert (entering.side, entering.change) == ("pressure", "contact")
    assert (leaving.side, leaving.change) == ("pressure", "separation")


@pytest.mark.parametrize("key", ["4D-F-PA-10R", "5D-F-PA-10R"])
def test_pressure_skin_opens_at_cap_closure_contact_with_four_webs_live(key):
    """Isolate the BG-127 strip birth on the section, independent of mesh spacing."""
    geo = _09_geo(key)
    pressure_skin = "skin_pressure_surface:trailing_edge"
    cuts = [geo.section_at(z).shell_graph() for z in (1.19750, 1.19751, 1.2)]
    webs = {w.name for w in cuts[0].webs}
    assert len(webs) == 4
    assert all({w.name for w in cut.webs} == webs for cut in cuts[1:])

    def length_mm(run):
        return 1000 * np.linalg.norm(np.diff(run.points, axis=0), axis=1).sum()

    runs = [{r.name: r for r in cut.loop} for cut in cuts]
    assert all(length_mm(row["trailing_edge_closure"]) > 500 for row in runs)
    assert pressure_skin not in runs[0]
    assert 0 < length_mm(runs[1][pressure_skin]) < 0.01
    assert length_mm(runs[2][pressure_skin]) == pytest.approx(0.512, abs=0.002)

    # The exposed skin joins the fourth web's foot to one end of the closure.
    # Match both ends by coordinates, independent of the direction of the run.
    web = next(w for w in cuts[2].webs if w.name == "shear_web_3")
    skin_ends = np.asarray(runs[2][pressure_skin].points)[[0, -1]]
    web_ends = np.asarray(web.points)[[0, -1]]
    face_ends = np.asarray(runs[2]["trailing_edge_closure"].points)[[0, -1]]
    foot_end = np.linalg.norm(skin_ends[:, None] - web_ends, axis=2).min(axis=1)
    assert foot_end.min() < 1e-8
    assert np.linalg.norm(skin_ends[1 - foot_end.argmin()] - face_ends, axis=1).min() < 1e-8


@pytest.mark.parametrize("key", ["4D-F-PA-10R", "5D-F-PA-10R"])
def test_pressure_te_patch_after_contact(key):
    geo = _09_geo(key)
    mesh = shell_mesh(geo, h=0.12, strict=True)
    zs = np.array(mesh.stations)
    contacts = zs[(1.19750 < zs) & (zs < 1.19751)]
    assert len(contacts) == 1
    te_elements = [
        i for i, (part, surface, z) in enumerate(zip(mesh.partition, mesh.surface, mesh.z0))
        if surface == "skin" and part == "skin_pressure_surface:trailing_edge" and contacts[0] <= z < 1.5
    ]
    assert te_elements
    assert all(len(mesh.elements[i]) == 4 for i in te_elements)
    quality = mesh.element_quality[te_elements]
    assert quality["aspect"].max() < 100.0
    assert min(quality["angle_min"].min(), 180 - quality["angle_max"].max()) > 30

    if key == "5D-F-PA-10R":
        foot = next(line for line in mesh.skeleton if line.key == ("junction", "shear_web_4", 1))
        seed_row = next(j for j, (nid, held) in enumerate(zip(foot.node, foot.held)) if nid >= 0 and not held)
        seed = zs[seed_row]
        assert seed == pytest.approx(1.887148, abs=2e-6)
        for part, interval in (("trailing_edge_closure", mesh.z1), ("spar_cap_pressure_surface", mesh.z0)):
            quads = [
                i for i, (name, z, elem) in enumerate(zip(mesh.partition, interval, mesh.elements))
                if name == part and z == seed and len(elem) == 4 and foot.node[seed_row] in elem
            ]
            assert quads, part
            q = mesh.element_quality[quads]
            assert q["aspect"].max() < 50
            assert min(q["angle_min"].min(), 180 - q["angle_max"].max()) > 55


def _exterior(mesh, *windows):
    return Counter(
        (mesh.name[i], mesh.layers[i], mesh.owner_z[i], float(mesh.thickness[i]), float(mesh.eccentricity[i]),
         tuple(tuple(mesh.nodes[n]) for n in e))
        for i, e in enumerate(mesh.elements) if not any(a <= mesh.z0[i] < mesh.z1[i] <= b for a, b in windows)
    )


@pytest.mark.parametrize("key", ["4D-F-PA-10R", "5D-F-PA-10R"])
def test_prescribed_aft_repair_preserves_the_exterior(key):
    geo = _09_geo(key)
    requested = np.linspace(0, 12, 41)
    mesher = import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")
    baseline = mesher._partition_mesh(
        geo, h=0.12, zs=requested, polygon_size=None, sub_partitions=(),
        junction_refine=None, section_curve="polyline", section_rtol=1e-3,
        section_sampling="raise", refine_prescribed=False,
    )
    mesh = shell_mesh(geo, h=0.12, zs=requested, strict=True)
    lo, hi = requested[4:6]
    added = set(mesh.stations) - set(baseline.stations)
    assert added and all(lo < z < hi for z in added)
    assert set(baseline.stations) <= set(mesh.stations)

    assert _exterior(mesh, (lo, hi)) == _exterior(baseline, (lo, hi))
    strip = [i for i, part in enumerate(mesh.partition)
             if part == "skin_pressure_surface:trailing_edge" and lo <= mesh.z0[i] < mesh.z1[i] <= hi]
    assert strip and all(len(mesh.elements[i]) == 4 for i in strip)
    assert mesh.element_quality["aspect"][strip].max() < 120
    assert mesh.element_quality["scaled_jacobian"][strip].min() > ACCEPTABLE["quad"]["scaled_jacobian"]
    if key == "5D-F-PA-10R":
        cut = [i for i, part in enumerate(mesh.partition) if part == "trailing_edge_closure"
               and 2.10018 < mesh.z0[i] < 2.10019 and len(mesh.elements[i]) == 4]
        assert cut
        assert mesh.element_quality["aspect"][cut].max() < 250


def test_finite_face_grading_and_closure_handoff_preserve_exterior():
    geo = _09_geo("5D-F-PA-10R")
    mesher = import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")
    baseline = mesher._partition_mesh(
        geo, h=0.08, zs=None, polygon_size=None, sub_partitions=(), junction_refine=None,
        section_curve="polyline", section_rtol=1e-3, section_sampling="raise", capture_rows={},
    )
    mesh = shell_mesh(geo, h=0.08, strict=True)
    added = set(mesh.stations) - set(baseline.stations)
    event, = [z for z in added if 2.81 < z < 2.82]
    j = np.searchsorted(baseline.stations, event)
    lo, hi = baseline.stations[j - 1:j + 1]
    assert set(baseline.stations) <= set(mesh.stations)
    assert event == pytest.approx(2.811810, abs=2e-6)
    assert geo.section_at(event - 1e-5)._te_measures.closure
    assert not geo.section_at(event)._te_measures.closure
    windows = [(a, b) for a, b in zip(baseline.stations, baseline.stations[1:])
               if any(a < z < b for z in added)]
    assert _exterior(mesh, *windows) == _exterior(baseline, *windows)

    transition = next((a, b) for a, b in windows if 2.10018 < b < 2.10019)
    seed = next((a, b) for a, b in windows if 1.88714 < a < 1.88716)

    def quality_in(window, part, arity):
        a, b = window
        return mesh.element_quality[[i for i, e in enumerate(mesh.elements)
                                     if a <= mesh.z0[i] < mesh.z1[i] <= b
                                     and mesh.partition[i] == part and len(e) == arity]]

    inboard = next((a, b) for a, b in windows if 0.74425 < b < 0.74428)
    inboard_closure = quality_in(inboard, CLOSURE_NAME, 3)
    assert inboard_closure["angle_min"].min() > 7
    assert inboard_closure["scaled_jacobian"].min() > 0.24

    closure = quality_in(transition, CLOSURE_NAME, 3)
    assert closure["angle_min"].min() > 7
    assert closure["scaled_jacobian"].min() > 0.24
    assert closure["aspect"].max() < 10
    cap = quality_in(seed, "spar_cap_pressure_surface", 4)
    assert cap["aspect"].max() < 21
    assert cap["scaled_jacobian"].min() > 0.84
    assert cap["skew"].max() < 0.36

    triangles = [i for i, e in enumerate(mesh.elements)
                 if mesh.partition[i] == CLOSURE_NAME and len(e) == 3 and mesh.z0[i] == lo]
    assert triangles and all(mesh.z1[i] == event for i in triangles)
    assert mesh.element_quality["scaled_jacobian"][triangles].min() > 0.32
    assert mesh.element_quality["angle_min"][triangles].min() > 10

    bond = [i for i, part in enumerate(mesh.partition) if part == BOND_NAME]
    assert min(mesh.z0[i] for i in bond) == event
    row = mesh.stations.index(event)
    seam = next(line for line in mesh.skeleton if line.key == ("ring_start",)).node[row]
    assert any(seam in mesh.elements[i] for i in bond)
    for side in ("suction_surface", "pressure_surface"):
        assert any(seam in e and s == side for e, s in zip(mesh.elements, mesh.side))
