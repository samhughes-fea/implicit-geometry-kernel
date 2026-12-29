"""Where a web meets a spar cap (R5.7, decision 0060): which of the two has the ground.

Equations check: the areas of the three cases against each other, by three routes that share
no integration (the walls' polygons, the distance fields on a quadtree, the blade section's regions).
"""

from __future__ import annotations

import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, resolve_system_type
from implicit_geometry_kernel.contract import InfeasibleSectionGeometry
from implicit_geometry_kernel.provenance import capture_events
from implicit_geometry_kernel.section.spec import SectionGeometry, SectionOptions, SectionSpec

SKIN, CAP, WEB, CHORD = 0.006, 0.02, 0.012, 1.5
#: layout, and how the webs that meet its caps meet them
CASES = {"5B-F-LC-0R": "over", "2C-CN-LC-0R": "over", "2D-F-LC-0R": "cut_by"}


def _section(layout, backend, web=WEB, **kwargs):
    af = Airfoil.naca4("0021").to_sdf(chord=CHORD, n=401)
    spec = SectionSpec.from_kwargs(resolve_system_type(layout), af, skin_thickness=SKIN, spar_cap_thickness=CAP,
                                   shear_web_thickness=web, **kwargs)
    return SectionGeometry(spec, SectionOptions(outputs=("properties",), props_backend=backend)).execute()


def _walls(areas):
    """The area of the caps and of the webs."""
    return {kind: sum(a for label, a in areas.items() if label.startswith(kind)) for kind in ("spar_cap", "shear_web")}


@pytest.mark.parametrize("layout", CASES)
def test_the_fields_the_polygons_and_the_regions_give_one_area(layout):
    by_polygon, by_field = (
        _walls({k: v["area"] for k, v in _section(layout, b).get_results().properties_map.items()})
        for b in ("hybrid", "quadtree"))
    foil = Airfoil.naca4("0021")
    blade = BladeGeometry([Station(z, CHORD, foil) for z in (0.0, 5.0)], layout, SKIN, CAP, WEB, pitch_axis=0.3)
    by_region = {"spar_cap": 0.0, "shear_web": 0.0}
    for r in blade.section_at(2.5).solid_regions():
        if r.kind == "web":
            by_region["shear_web"] += r.polygon.area
        by_region["spar_cap"] += sum(p.area for key, p in r.partials if key.startswith("spar_cap"))
    for kind, area in by_polygon.items():
        assert area > 0.0
        assert by_field[kind] == pytest.approx(area, rel=5e-3), kind      # R7.4: quadtree error
        assert by_region[kind] == pytest.approx(area, rel=2e-3), kind     # R4.7: outline sampling


@pytest.mark.parametrize("layout", CASES)
def test_a_cap_that_goes_on_past_a_web_is_whole(layout):
    """With webs half as thick the caps that go on keep their area; a cap that ends at them grows."""
    thick, thin = (_walls({k: v["area"] for k, v in _section(layout, "hybrid", web=t).get_results().properties_map.items()})
                   for t in (WEB, 0.5 * WEB))
    if CASES[layout] == "over":
        assert thin["spar_cap"] == pytest.approx(thick["spar_cap"], rel=1e-12)
    else:
        assert thin["spar_cap"] - thick["spar_cap"] == pytest.approx(4 * 0.25 * WEB * CAP, rel=0.1)  # R5.7: the skin's slope there


def test_a_web_as_wide_as_its_cap_is_refused():
    """The cap was gone from the section, with no error."""
    with pytest.raises(InfeasibleSectionGeometry, match="covers the whole width of a spar cap"):
        _section("1C-CN-LC-0R", "hybrid", web=0.16)


def test_a_cap_trimmed_to_the_cavity_inside_its_web_is_no_cap_and_says_so():
    """Near a blade's thin end the cavity trims a cap to less than its web: the web takes its place, the section
    is built, and an event has the cap's width as asked and as used."""
    blade = BladeGeometry([Station(0.0, 1.0, Airfoil.naca4("0018"), twist=5.0), Station(4.0, 0.7, Airfoil.naca4("0018"))],
                          "3C-F-LE-4R", 0.004, 0.008, 0.004, pitch_axis=0.3)
    with capture_events() as events:
        cut = blade.section_at(3.0503)
        assert cut.shell_graph().closed_loop_chain() is not None
    seen = [e.data for e in events if e.where == "section.assembly.web_on_cap"]
    assert seen
    for data in seen:
        assert data["x_used"][1] - data["x_used"][0] < data["web_thickness_m"] < data["asked_m"]
        assert 0.0 < data["width_lost_m"] < data["web_thickness_m"]
        # the cavity trims the cap's height too, so the area is at most the asked height's
        assert 0.0 < data["area_lost_m2"] <= data["width_lost_m"] * 0.008
