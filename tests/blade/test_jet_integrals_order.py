"""A jet's thin-wall integrals are second order in the gauge with caps and webs (R11.12, BG-116)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe

LAYOUTS = ("0A-LC-0R", "1A-F-LC-0R", "1B-F-LC-0R", "2D-F-LC-0R", "3D-F-LC-0R", "5D-F-LC-0R")


def _jet(layout: str, t: float):
    foil = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, foil, pitch_axis=0.3), Station(2.0, 1.0, foil, pitch_axis=0.3),
                Station(4.0, 0.7, foil, pitch_axis=0.3)]
    geo = BladeGeometry(stations, layout, t, spar_cap_thickness=3 * t, shear_web_thickness=1.5 * t, pitch_axis=0.3,
                        span_interp="linear")
    return probe(BladeField(geo), 1.37)


def _exact(jet) -> np.ndarray:
    """Area and centroidal second moments of the wall regions (cores left out), by the parallel-axis theorem."""
    walls = [r for r in jet.regions() if r.kind != "core"]
    area = sum(r.area for r in walls)
    cx = sum(r.area * r.centroid[0] for r in walls) / area
    cy = sum(r.area * r.centroid[1] for r in walls) / area
    ixx = sum(r.ixx + r.area * (r.centroid[1] - cy) ** 2 for r in walls)
    iyy = sum(r.iyy + r.area * (r.centroid[0] - cx) ** 2 for r in walls)
    return np.array([area, ixx, iyy])


def _error(jet, **kw) -> np.ndarray:
    thin = jet.integrals(**kw)
    return np.array([thin.area, thin.ixx, thin.iyy]) / _exact(jet) - 1.0


@pytest.mark.parametrize("layout", LAYOUTS)
def test_thin_wall_integrals_are_second_order_in_the_gauge(layout):
    e4, e8 = _error(_jet(layout, 0.004)), _error(_jet(layout, 0.008))
    assert np.all(np.abs(e4) < 2e-4), e4  # (R11.12): relative O((t/c)^2), t = 4 mm on a 1 m chord
    # what is left is the trailing-edge wedge, where the section is no strip (R7.24): it is
    # in the area and in I_yy, and falls fourfold per halving of the gauge
    assert np.all((e8[[0, 2]] / e4[[0, 2]] > 3.0) & (e8[[0, 2]] / e4[[0, 2]] < 6.0)), (e4, e8)
    # away from it the strips are the solid: mitred corners, layer ends on the web faces
    assert abs(e4[1]) < 1e-5 and abs(e8[1]) < 3e-5, (e4, e8)


def test_the_mid_surface_sums_are_first_order_with_caps_and_webs():
    """``eccentric=False`` keeps every layer on the mid-surface: the cap sits half a stack too far out."""
    e4, e8 = _error(_jet("2D-F-LC-0R", 0.004), eccentric=False), _error(_jet("2D-F-LC-0R", 0.008), eccentric=False)
    assert e4[1] > 0.1 and 1.8 < e8[1] / e4[1] < 2.4
    skin = _jet("0A-LC-0R", 0.004)
    on_mid, strips = skin.integrals(eccentric=False), skin.integrals()
    assert on_mid.area == pytest.approx(strips.area, rel=1e-12)  # a skin alone is its own strip
    assert strips.ixx > on_mid.ixx  # plus its second moment through the thickness
