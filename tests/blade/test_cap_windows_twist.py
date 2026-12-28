"""A cap window given as chord fractions holds on a twisted section with flapwise webs (SG-050).

A blade definition gives each spar cap's ends as arcs on its own surface, which the
loft reads as chord fractions of the section (``cap_windows``, ``cap_x_from_pitch``
and the windIO reader's per-side windows). Flapwise webs stay plumb in the twisted
section, so a cap band between them leans with them (R5.8). The band used to lean
about the section's mid-height at the band centre, which moved each cap's ends along
the chord by half the section's depth times ``tan(twist)``: the suction cap one way,
the pressure cap the other. The closed form is the window itself: each cap's
mid-surface ends at ``lo`` and ``hi`` of the chord in the untwisted section.
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

#: How far a cap's end may sit from its window, as a fraction of the chord. The ends
#: come from root finds on the inner mould line (ten bisections and a secant step,
#: R5.10) and the mid-surface offset, both far below this.
END_TOL = 1e-4

CHORD = 2.0
PITCH = 0.3
WINDOW = (0.25, 0.55)


def _blade(twist: float, layout: str = "2D-F-LC-0R", **kwargs) -> BladeGeometry:
    foil = Airfoil.naca4("0024", n=81)
    stations = [Station(z, CHORD, foil, twist=twist, pitch_axis=PITCH) for z in (0.0, 10.0)]
    return BladeGeometry(stations, layout, skin_thickness=0.01, spar_cap_thickness=0.03,
                         shear_web_thickness=0.01, pitch_axis=PITCH, web_positions=(0.3, 0.5),
                         **kwargs)


def _cap_ends(geo: BladeGeometry, z: float = 5.0) -> dict[str, tuple[float, float]]:
    """Each cap's mid-surface ends as chord fractions of the untwisted section."""
    cut = geo.section_at(z)
    t = np.radians(cut.twist)
    c, s = np.cos(t), np.sin(t)
    out = {}
    for wall in cut.walls_of("cap"):
        d = wall.xy[[0, -1]] - np.asarray(cut.offset)
        x = (c * d[:, 0] - s * d[:, 1]) / cut.chord + cut.pitch_axis
        out[wall.side] = (float(x.min()), float(x.max()))
    return out


ROUTES = {
    "cap_windows": {"cap_windows": (WINDOW,)},
    "cap_x_from_pitch": {"cap_x_from_pitch": (((WINDOW[0] - PITCH) * CHORD, (WINDOW[1] - PITCH) * CHORD),)},
    "side_windows": {"cap_windows": lambda z: {"suction": WINDOW, "pressure": WINDOW}},
}


@pytest.mark.parametrize("route", sorted(ROUTES))
@pytest.mark.parametrize("twist", [0.0, 12.0, -20.0])
def test_cap_ends_keep_their_window_under_twist(route, twist):
    ends = _cap_ends(_blade(twist, **ROUTES[route]))
    assert set(ends) == {"suction", "pressure"}
    for side, (lo, hi) in ends.items():
        assert lo == pytest.approx(WINDOW[0], abs=END_TOL), (side, lo)
        assert hi == pytest.approx(WINDOW[1], abs=END_TOL), (side, hi)


def test_chord_normal_webs_keep_the_window_too():
    ends = _cap_ends(_blade(20.0, layout="2D-CN-LC-0R", cap_windows=(WINDOW,)))
    for lo, hi in ends.values():
        assert (lo, hi) == pytest.approx(WINDOW, abs=END_TOL)

