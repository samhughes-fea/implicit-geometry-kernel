"""The blade field and the section probe, thin slice (plan CR7s, decision 0041)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import SECTION_JET_VERSION, BladeField, probe


@pytest.fixture(scope="module")
def geo():
    stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
                Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                         pitch_axis=0.3, trailing_edge="pinch")


@pytest.fixture(scope="module")
def field(geo):
    return BladeField(geo)


def test_the_field_is_refined_to_its_fidelity_within_a_runtime_budget(field):
    r = field.report
    assert not r.cap_hit and r.max_gap <= r.fidelity
    # budget for this two-station blade: refinement adds a handful of stations, not hundreds
    assert r.added <= 16 and r.builder_cuts <= 2 * len(r.stations) + 2


@pytest.mark.parametrize("s", [0.0, 4.0])
def test_a_probe_at_a_station_is_the_builder(geo, field, s):
    jet = probe(field, s)
    cut = geo.section_at(s)
    assert jet.version == SECTION_JET_VERSION
    assert jet.provenance.gap_bound_m == 0.0 and jet.provenance.unmatched == 0
    np.testing.assert_array_equal(jet.mid_surface().points, cut.mid_surface().points)
    assert [seg.layers for seg in jet.mid_surface().segments] == [seg.layers for seg in cut.mid_surface().segments]
    assert jet.wall(cut.walls[0].label) == cut.walls[0]


def test_a_probe_between_stations_is_within_its_bound(geo, field):
    jet = probe(field, 1.37)
    cut = geo.section_at(jet.z)
    p = jet.provenance
    assert p.source == "field" and p.unmatched == 0 and 0.0 < p.gap_bound_m <= p.fidelity
    moved = np.linalg.norm(jet.mid_surface().points - cut.mid_surface().points, axis=1).max()
    assert moved <= p.fidelity


def test_placement_on_a_straight_axis(field):
    jet = probe(field, 2.0)
    pl = jet.placement
    assert pl.z == pytest.approx(2.0) and pl.ds_dz == pytest.approx(1.0)
    np.testing.assert_allclose(pl.frame[2], [0.0, 0.0, 1.0], atol=1e-12)
    np.testing.assert_allclose(pl.frame @ pl.frame.T, np.eye(3), atol=1e-12)


def test_a_blade_is_accepted_in_place_of_a_field(geo):
    assert probe(geo, 0.0).provenance.gap_bound_m == 0.0


def test_an_unknown_plane_is_refused(field):
    with pytest.raises(ValueError, match="plane"):
        probe(field, 1.0, plane="chord")


def test_on_a_straight_axis_the_normal_and_z_probes_are_the_same_section(field):
    jz, jn = probe(field, 1.37), probe(field, 1.37, plane="normal")
    np.testing.assert_allclose(jn.to_blade(jn.mid_surface().points), jz.to_blade(jz.mid_surface().points), atol=1e-9)
    assert jn.integrals().area == pytest.approx(jz.integrals().area, rel=1e-12)


def test_runs_carry_arc_length_tangent_and_curvature(field):
    jet = probe(field, 2.0)
    for run in jet.runs.values():
        seg = np.linalg.norm(np.diff(run.points, axis=0), axis=1)
        np.testing.assert_allclose(np.diff(run.a), seg)
        np.testing.assert_allclose(np.linalg.norm(run.tangent, axis=1), 1.0, atol=1e-12)
        assert run.t[0] == 0.0 and run.t[-1] == 1.0
    webs = [r for r in jet.runs.values() if r.surface == "web"]
    assert webs and all(np.abs(r.curvature).max() < 1e-6 for r in webs)  # webs are straight


def test_cells_tile_the_enclosed_area_and_integrals_match_the_walls(geo, field):
    jet = probe(field, 0.0)
    cut = geo.section_at(0.0)
    assert len(jet.cells) == len(cut.cells)
    for a, b in zip(jet.cells, cut.cells):
        assert a.area == pytest.approx(b.area, rel=1e-12)
    ints = jet.integrals()
    assert ints.area > 0.0 and ints.ixx > 0.0 and ints.iyy > ints.ixx  # a chordwise section is wider than deep


def test_topology_context(field):
    jet = probe(field, 2.0)
    assert set(jet.topology.runs) == set(jet.runs) and not jet.topology.one_sided
    assert jet.topology.before is None and jet.topology.after is None


@pytest.fixture(scope="module")
def prebent():
    stations = [Station(float(z), 2.0 - 0.15 * z, Airfoil.naca4("0024" if z < 3 else "2418"), twist=10.0 - z,
                        pitch_axis=0.3, offset=(0.0, 0.02 * z * z)) for z in range(0, 9)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.01, shear_web_thickness=0.005,
                        pitch_axis=0.3, trailing_edge="pinch", span_interp="pchip")
    return geo, BladeField(geo)


def test_a_normal_probe_lies_in_its_plane_and_meets_every_run(prebent):
    geo, field = prebent
    jet = probe(field, 4.5, plane="normal")
    P = jet.to_blade(jet.mid_surface().points)
    n = jet.placement.basis[2]
    assert np.abs((P - jet.placement.origin) @ n).max() < 1e-9
    assert jet.provenance.unmatched == 0
    for run in jet.runs.values():
        assert np.ptp(run.z) > 0.0  # on a bent axis the plane crosses span positions
    # the plane is normal to the axis tangent, the frame's d3
    np.testing.assert_allclose(n, jet.placement.frame[2], atol=1e-9)


def test_the_jet_layer_report_binds_to_its_segments(geo, field):
    from implicit_geometry_kernel.structure import LayerExtent

    jet = probe(field, 1.0)
    host = "spar_cap_suction_surface"
    report = jet.layer_assignment([LayerExtent("ud", host, (0.0, 1.0), 0.002, layer="ud")])
    assert len(report.hosts) == len(jet.mid_surface().segments)
    assert any(keys == ("ud",) for keys in report.layers)


@pytest.fixture(scope="module")
def web_ending():
    """A blade whose aft web runs out before the tip (a topology event, decision 0039)."""
    stations = [Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
                Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        web_offsets=(0.4, 1.2), pitch_axis=0.3, trailing_edge="pinch")
    return geo, BladeField(geo)


def test_the_field_brackets_each_topology_event_within_the_gap_tolerance(web_ending):
    geo, field = web_ending
    events = field.report.events
    assert len(events) == 1
    e = events[0]
    assert e.lost == ("shear_web_1",) and e.gained == ()
    assert 0.0 < e.z1 - e.z0 <= field.tolerances.gap
    names = lambda z: {r.name for r in (*geo.section_at(z).shell_graph().loop, *geo.section_at(z).shell_graph().webs)}
    assert "shear_web_1" in names(e.z0) and "shear_web_1" not in names(e.z1)
    assert not field.report.cap_hit and field.report.max_gap <= field.report.fidelity


def test_patches_do_not_cross_an_event(web_ending):
    geo, field = web_ending
    e = field.report.events[0]
    # every probe along the span moves every wall vertex onto the field, within the bound
    for s in np.linspace(0.0, 10.0, 11):
        jet = probe(field, float(s))
        moved = np.linalg.norm(jet.mid_surface().points - geo.section_at(jet.z).mid_surface().points, axis=1)
        assert jet.provenance.unmatched == 0 and moved.max() <= jet.provenance.fidelity
    # inside the bracket the field reads the nearer side: the web is there just before it
    assert "shear_web_1" in field.run_names(e.z0) and "shear_web_1" not in field.run_names(e.z1)


def test_the_event_costs_a_bounded_number_of_builder_cuts(web_ending):
    _, field = web_ending
    r = field.report
    bisections = int(np.ceil(np.log2(10.0 / field.tolerances.gap))) + 1
    assert r.builder_cuts <= len(r.stations) + bisections + 2 * len(r.stations)


def test_the_field_carries_a_stringer_as_a_run_with_events_at_its_ends():
    """BG-118: the field's signature has the stringer decision 0039's topology events report."""
    from implicit_geometry_kernel import Stringer

    stringer = Stringer("stringer_te", 0.75, 0.004, 0.03, extent=(2.5, 6.0), side="pressure")
    stations = [Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
                Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.3, trailing_edge="pinch", stringers=(stringer,))
    field = BladeField(geo)
    gained, lost = [[e for e in field.events() if stringer.name in names(e)]
                    for names in (lambda e: e.gained, lambda e: e.lost)]
    assert len(gained) == len(lost) == 1
    gap = field.tolerances.gap
    assert gained[0].z0 - gap <= 2.5 <= gained[0].z1 + gap and gained[0].z1 - gained[0].z0 <= gap
    assert lost[0].z0 - gap <= 6.0 <= lost[0].z1 + gap and lost[0].z1 - lost[0].z0 <= gap
    assert stringer.name not in probe(field, 2.0).runs and stringer.name not in probe(field, 7.0).runs
    jet = probe(field, 4.0)
    run = jet.runs[stringer.name]
    assert run.surface == "stringer" and jet.topology.after is lost[0]
    assert run.length == pytest.approx(0.03, rel=1e-5)  # its depth, foot to free edge
    graph = geo.section_at(4.0).shell_graph()
    branch = next(b for b in graph.branches if b.name == stringer.name)
    np.testing.assert_allclose(run.points, np.asarray(branch.points)[:, :2], atol=1e-3)  # the fidelity of (R11.4)
    rates = jet.rates().runs[stringer.name]
    assert np.all(np.isfinite(rates.total)) and rates.thickness == pytest.approx(0.0, abs=1e-9)
    # the walls' integrals and regions do not count it (R11 Limit 9)
    assert stringer.name not in {r.name for r in jet.regions()}


def test_a_field_stopped_at_its_station_cap_says_where_with_a_clamp_event(geo):
    """BG-308 follow-on: a field that stops at ``max_stations`` with a bay still too far from
    the blade names that bay, its run and its gap in a ``clamp`` event, not only ``cap_hit``."""
    from implicit_geometry_kernel.provenance import capture_events

    with capture_events() as events:
        field = BladeField(geo, max_stations=2)
    r = field.report
    assert r.cap_hit and r.max_gap > r.fidelity
    clamps = [e for e in events if e.kind == "clamp" and e.where == "blade.field"]
    assert len(clamps) == 1
    data = clamps[0].data
    assert data["max_stations"] == 2 and data["gap"] > r.fidelity and data["run"]
    assert data["z0"] < data["z1"]
