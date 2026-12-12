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


def test_the_normal_plane_waits_for_cr9(field):
    with pytest.raises(NotImplementedError, match="CR9"):
        probe(field, 1.0, plane="normal")
