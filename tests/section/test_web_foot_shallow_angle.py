"""A web foot is found however shallow the angle between the web and the skin (BG-150).

The foot of a web lies ``(t/2) / sin(a)`` past its inner-skin anchor, where ``a``
is the angle between the web axis and the skin. Beside the closing point of a
round section the skin turns parallel to a flapwise web, so that distance grows
without bound. The foot search used to reach only a few skin gauges, and the
section cut raised over the span where a web had just started to fit.

Here the webs are anchored in metres from the pitch axis (``-PA``) of a circular
section whose chord grows, so the aft web enters the section beside its trailing
point, where the skin is close to vertical.
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

T_SKIN = 0.004


@pytest.fixture(scope="module")
def widening_round_blade():
    foil = Airfoil.ellipse(1.0)
    stations = [
        Station(0.0, 1.0, foil, twist=0.0, pitch_axis=0.5),
        Station(1.0, 1.1, foil, twist=0.0, pitch_axis=0.5),
    ]
    return BladeGeometry(stations, "5D-F-PA-10R", T_SKIN, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.5)


def test_every_cut_beside_the_web_start_builds(widening_round_blade):
    geo = widening_round_blade
    counts = []
    for z in np.linspace(0.05, 0.2, 31):
        cut = geo.section_at(float(z))
        cut.shell_graph(include_solids=False)
        counts.append(cut.station_webs)
    # The aft web is either in the section or not, and once in it stays in.
    assert counts[0] == 3 and counts[-1] == 4
    assert np.all(np.diff(counts) >= 0)


@pytest.mark.parametrize("z", [0.1, 0.12, 0.3])
def test_the_aft_web_feet_are_on_the_skin_mid_surface(widening_round_blade, z):
    geo = widening_round_blade
    cut = geo.section_at(z)
    chord = 1.0 + 0.1 * z
    r_mid = 0.5 * chord - 0.5 * T_SKIN  # the circle is centred on the pitch axis
    webs = [w for w in cut.walls if w.kind == "web"]
    aft = max(webs, key=lambda w: float(np.asarray(w.points)[0, 0]))
    ends = np.asarray(aft.points)[[0, -1], :2]
    # Inside the skin, past its inner face, and on a node of the skin's mid-line,
    # so the web and the skin share the junction.
    radius = np.hypot(ends[:, 0], ends[:, 1])
    assert np.all((radius > r_mid - 0.25 * T_SKIN) & (radius < r_mid + 0.25 * T_SKIN))
    skin_nodes = np.vstack([np.asarray(w.points)[:, :2] for w in cut.walls if w.kind == "skin"])
    for end in ends:
        assert np.min(np.linalg.norm(skin_nodes - end, axis=1)) < 1e-9
    # Its axis meets the skin at under 15 degrees (the polar angle of the foot).
    assert abs(ends[0, 1]) < np.sin(np.radians(15.0)) * r_mid
