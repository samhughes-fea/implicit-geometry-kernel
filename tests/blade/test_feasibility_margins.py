"""Signed feasibility margins in metres (decision 0033, rule 7; plan F4)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import (
    FeasibilityMargins,
    check_feasible,
    feasibility_along_span,
    feasibility_margins,
    inscribed_radius,
)
from implicit_geometry_kernel.contract.errors import InfeasibleSectionGeometry

AF = Airfoil.naca4("0012")
STATIONS = [Station(0.0, 1.0, AF, pitch_axis=0.3), Station(2.0, 1.0, AF, pitch_axis=0.3)]


def _blade(skin=0.004, webs=(0.3, 0.6), web=0.005):
    return BladeGeometry(STATIONS, "2D-F-LC-0R", skin, spar_cap_thickness=0.01,
                         shear_web_thickness=web, web_positions=webs, pitch_axis=0.3)


def _webs(geo, z=1.0):
    return [w for w in geo.section_at(z).walls if w.kind == "web"]


def test_the_inscribed_radius_of_a_circle_is_its_radius():
    theta = np.linspace(0.0, np.pi, 801)
    x = 0.5 * (1.0 - np.cos(theta))
    y = np.sqrt(np.maximum(x * (1.0 - x), 0.0))
    assert inscribed_radius(x, y, -y, 2.0) == pytest.approx(1.0, rel=1e-4)  # R2.7: 801-point outline


def test_the_inscribed_radius_of_a_thin_slab_is_half_its_thickness():
    x = np.linspace(0.0, 1.0, 201)
    y = np.full_like(x, 0.01)
    assert inscribed_radius(x, y, -y, 3.0) == pytest.approx(0.03, rel=1e-6)


def test_a_feasible_section_has_every_margin_positive():
    geo = _blade()
    m = feasibility_margins(geo, 1.0)
    assert isinstance(m, FeasibilityMargins) and m.feasible
    assert [e.limit for e in m] == ["skin_closure", "web_intercept", "web_intercept", "web_gap"]
    assert m.as_array().shape == (4,)
    assert m.worst.margin_m == pytest.approx(min(m.as_array()))
    # the web gap is the chordwise clear distance between the two web faces
    assert m.of("web_gap")[0].margin_m == pytest.approx(0.3 - 0.005, abs=1e-12)


def test_the_web_margin_is_its_clear_length_between_the_skins():
    # The cut's web runs on its mid-plane between the skin mid-surfaces, half a skin
    # past each inner face; the margin is taken on the shorter face, which on a
    # tapering section is shorter by about the slope times the web thickness.
    geo = _blade()
    m = feasibility_margins(geo, 1.0).of("web_intercept")
    for margin, wall in zip(m, _webs(geo)):
        assert margin.margin_m + 0.004 <= wall.length + 1e-4
        assert margin.margin_m + 0.004 == pytest.approx(wall.length, abs=1e-3)  # R10.2: intercept on the shorter face


def test_the_web_margin_changes_sign_where_the_section_drops_the_web():
    previous = None
    for frac in (0.95, 0.96, 0.965, 0.97, 0.975):
        geo = _blade(webs=(0.3, frac))
        margin = feasibility_margins(geo, 1.0).of("web_intercept")[1].margin_m
        built = len(_webs(geo))
        assert (margin >= 0.0) == (built == 2), (frac, margin, built)
        if previous is not None:
            assert margin < previous
        previous = margin


def test_a_skin_that_closes_the_section_has_a_negative_margin_and_is_refused():
    thin = feasibility_margins(_blade(skin=0.05), 1.0).of("skin_closure")[0]
    thick = feasibility_margins(_blade(skin=0.065), 1.0).of("skin_closure")[0]
    assert thin.margin_m > 0.0 > thick.margin_m
    # NACA 0012 at 1 m: the largest inscribed circle is about 0.06 m across
    assert thin.margin_m + 0.05 == pytest.approx(thick.margin_m + 0.065, abs=1e-12)
    with pytest.raises(InfeasibleSectionGeometry):
        _blade(skin=0.065).section_at(1.0)


def test_overlapping_webs_have_a_negative_gap():
    m = feasibility_margins(_blade(webs=(0.3, 0.302)), 1.0)
    assert m.of("web_gap")[0].margin_m == pytest.approx(0.002 - 0.005, abs=1e-12)
    assert not m.feasible


def test_check_feasible_refuses_with_the_worst_margin():
    geo = _blade(webs=(0.3, 0.302))
    with pytest.raises(InfeasibleSectionGeometry) as info:
        check_feasible(geo, 1.0)
    err = info.value
    assert err.limit == "web_gap" and err.where == "shear_web_0|shear_web_1"
    assert err.margin_m == pytest.approx(-0.003, abs=1e-12) and err.z == 1.0
    assert check_feasible(_blade(), 1.0).feasible


def test_margins_along_the_span_and_unknown_limits():
    out = feasibility_along_span(_blade(), [0.0, 1.0, 2.0])
    assert [m.z for m in out] == [0.0, 1.0, 2.0]
    with pytest.raises(ValueError):
        out[0].of("cap_depth")


def _feet(skin, aft):
    return BladeGeometry(STATIONS, "2D-F-LC-0R", skin, spar_cap_thickness=0.002, shear_web_thickness=0.002,
                         web_positions=lambda _z: ((0.3, 0.3), (aft, aft)), pitch_axis=0.3)


def test_a_two_foot_web_shorter_than_four_skins_stands_between_the_skins():
    """BG-165: the web is 40 mm tall outside the skins, so at 11 and 14 mm it is under four skins."""
    outside = []
    for skin in (0.008, 0.011, 0.014):
        web = max(_feet(skin, 0.85).section_at(1.0).shell_graph().webs, key=lambda r: np.asarray(r.points)[:, 0].mean())
        x, y = np.asarray(web.points, float)[:, :2].T
        assert np.ptp(x) < 1e-9  # straight down the line through its feet
        outside.append(np.ptp(y) + skin)  # from one skin mid-surface to the other
    assert outside == pytest.approx([outside[0]] * 3, abs=6e-5)
    assert 2.0 * 0.014 < outside[0] < 4.0 * 0.011


def test_a_two_foot_web_no_taller_than_its_two_skins_is_refused():
    with pytest.raises(InfeasibleSectionGeometry, match="too close for a skin"):
        _feet(0.024, 0.85).section_at(1.0)
