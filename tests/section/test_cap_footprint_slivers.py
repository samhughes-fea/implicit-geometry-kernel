"""The skin under a spar cap keeps its own vertices: no sliver segments (SG-042, decision 0004)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station


def _cut(n_airfoil_points):
    foil = Airfoil.naca4("0024")
    stations = [Station(0.0, 1.0, foil, pitch_axis=0.3), Station(6.0, 1.0, foil, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.5e-3, spar_cap_thickness=8e-3, shear_web_thickness=2e-3,
                        web_positions=(0.18, 0.48), pitch_axis=0.3, n_airfoil_points=n_airfoil_points)
    return geo.section_at(3.0)


@pytest.mark.parametrize("n", [81, 161])
def test_capped_skin_has_no_sliver_segments(n):
    """The cap's own sample grid used to be inserted on the skin beside the aerofoil
    vertices, leaving segments down to 41 µm (161 points) between 3.3 mm ones."""
    mid = _cut(n).mid_surface()
    points = np.asarray(mid.points, float)
    capped = [s for s in mid.segments if len(s.layers) > 1]
    assert capped
    lengths = np.array([np.linalg.norm(points[s.end] - points[s.start]) for s in capped])
    assert lengths.min() > 0.1 * np.median(lengths)

