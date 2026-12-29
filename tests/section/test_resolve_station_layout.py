"""What a station actually builds, once webs that no longer fit are dropped.

``resolve_station_layout`` is the single entry point composing the two halves
that already existed separately: ``resolve_web_anchors`` decides which anchored
webs the local cavity can hold, and ``effective_layout_for_web_count`` maps that
count onto a catalogue rung.

It is deliberately cheap — inner-skin intercept probes, no geometry assembly —
because the effective layout has to be known *before* the build, so it can drive
both the section and the design variables the sizing loop allocates.
"""

from __future__ import annotations

import pytest

from implicit_geometry_kernel.contract.errors import (
    InfeasibleSectionGeometry,
)
from implicit_geometry_kernel.sdf.shapes.airfoil import AirfoilSDF
from implicit_geometry_kernel.section import (
    resolve_system_type,
)
from implicit_geometry_kernel.section.spec.worker import (
    resolve_station_layout,
)

# A made-up blade, no real design: root chord 0.300 m, tip chord 0.095 m.
ROOT_CHORD = 0.300
TIP_CHORD = 0.095
T_SKIN = 0.001


def _airfoil(chord: float):
    return AirfoilSDF.from_naca("0012", n_points=200, chord=chord)


def _anchored(layout, root_chord: float = ROOT_CHORD) -> list[float]:
    return [float(f) * root_chord for f in layout.web_chord_fracs]


def test_root_station_keeps_every_web():
    layout = resolve_system_type("5D-F-LC-0R")

    res = resolve_station_layout(
        layout, _airfoil(ROOT_CHORD), skin_thickness=T_SKIN,
        web_x_positions_m=_anchored(layout),
    )

    assert res.layout.key == "5D-F-LC-0R"
    assert len(res.web_x_positions_m) == 5
    assert len(res.web_y_coords) == 5
    for yt, yb in res.web_y_coords:
        assert yt > yb
    assert res.dropped == ()
    assert res.stepped_down is False


@pytest.mark.parametrize(
    "chord, expected_key, expected_webs",
    [
        (0.300, "5D-F-LC-0R", 5),
        (0.2440, "4D-F-LC-0R", 4),
        (0.1940, "3D-F-LC-0R", 3),
        (0.1440, "2D-F-LC-0R", 2),
        (TIP_CHORD, "1C-F-LC-0R", 1),
    ],
)
def test_layout_steps_down_as_the_section_tapers(chord, expected_key, expected_webs):
    """The ladder measured on the made-up blade, resolved in one call.

    The 1 mm skin is floored to 2.5 mm before probing, as assembly builds it (SG-040).
    Each rung is taken near the middle of its span of chords at the floored skin
    (measured in 0.5 mm steps: 4D from 0.219 to 0.268 m, 3D from 0.170 to 0.219 m,
    2D from 0.120 to 0.169 m, 1C from 0.072 to 0.119 m).
    """
    layout = resolve_system_type("5D-F-LC-0R")

    res = resolve_station_layout(
        layout, _airfoil(chord), skin_thickness=T_SKIN,
        web_x_positions_m=_anchored(layout),
    )

    assert res.layout.key == expected_key
    assert len(res.web_x_positions_m) == expected_webs
    assert len(res.dropped) == 5 - expected_webs


def test_survivors_stay_on_their_anchored_offsets():
    """No migration: a surviving web is exactly where the root put it."""
    layout = resolve_system_type("5D-F-LC-0R")
    anchored = _anchored(layout)

    res = resolve_station_layout(
        layout, _airfoil(0.1440), skin_thickness=T_SKIN, web_x_positions_m=anchored
    )

    for x in res.web_x_positions_m:
        assert min(abs(x - a) for a in anchored) == pytest.approx(0.0, abs=1e-12)


def test_dropped_webs_carry_a_reason():
    layout = resolve_system_type("5D-F-LC-0R")

    res = resolve_station_layout(
        layout, _airfoil(TIP_CHORD), skin_thickness=T_SKIN,
        web_x_positions_m=_anchored(layout),
    )

    assert res.dropped
    for entry in res.dropped:
        assert isinstance(entry.x_m, float)
        assert entry.reason in {
            "no_inner_skin_intercept", "merged_into_previous_web"
        }


def test_omitting_anchored_positions_keeps_the_legacy_behaviour():
    """Callers that pass nothing must see no drops and no step-down.

    This is what keeps every existing call site unaffected until it opts in.
    """
    layout = resolve_system_type("5D-F-LC-0R")

    # At a chord whose cavity holds every catalogue web at the floored 2.5 mm skin
    # (SG-040); below about 0.118 m the aft web no longer fits the skin that is built.
    res = resolve_station_layout(layout, _airfoil(0.1300), skin_thickness=T_SKIN)

    assert res.layout.key == "5D-F-LC-0R"
    assert len(res.web_x_positions_m) == 5
    assert res.dropped == ()
    assert res.stepped_down is False


def test_zero_web_layout_resolves_without_probing():
    """0A / 0B are selected, never stepped into, and have no webs to check."""
    for key in ("0A-LC-0R", "0B-LC-0R"):
        layout = resolve_system_type(key)
        res = resolve_station_layout(layout, _airfoil(TIP_CHORD), skin_thickness=T_SKIN)

        assert res.layout.key == key
        assert res.web_x_positions_m == ()
        assert res.stepped_down is False


def test_a_section_that_cannot_hold_any_web_is_infeasible():
    """Losing the last web is over-constrained, not a rung.

    Anchoring a 5-web layout on a chord far larger than the station's puts every
    web outside the buildable cavity.
    """
    layout = resolve_system_type("5D-F-LC-0R")
    far_anchored = _anchored(layout, root_chord=2.0)

    with pytest.raises(InfeasibleSectionGeometry):
        resolve_station_layout(
            layout, _airfoil(TIP_CHORD), skin_thickness=T_SKIN,
            web_x_positions_m=far_anchored,
        )


def test_nominal_layout_is_retained_for_comparison():
    """Callers need to report what was asked for as well as what was built."""
    layout = resolve_system_type("5D-F-LC-0R")

    res = resolve_station_layout(
        layout, _airfoil(TIP_CHORD), skin_thickness=T_SKIN,
        web_x_positions_m=_anchored(layout),
    )

    assert res.nominal_layout.key == "5D-F-LC-0R"
    assert res.concept_key == "5D-F-LC-0R"
    assert res.layout.key == "1C-F-LC-0R"
    assert res.stepped_down is True
    lost = {d.index for d in res.dropped}
    assert None not in lost
    assert set(res.web_indices).isdisjoint(lost)
    assert set(res.web_indices) | lost == set(range(5))


@pytest.mark.parametrize("start", ["5C-CN-LC-0R", "5B-F-LC-0R", "5A-F-LC-0R"])
def test_other_families_step_down_too(start):
    """The entry point is family-general, not 5D-F-specific."""
    layout = resolve_system_type(start)

    res = resolve_station_layout(
        layout, _airfoil(0.150), skin_thickness=T_SKIN,
        web_x_positions_m=_anchored(layout),
    )

    assert res.layout.n_webs < layout.n_webs
    assert res.layout.structural_family == layout.structural_family
    assert bool(res.layout.has_spar_caps) is bool(layout.has_spar_caps)
