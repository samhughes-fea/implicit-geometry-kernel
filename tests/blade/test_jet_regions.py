"""Solid regions of a section jet with their own properties (plan CR9, decisions 0040, 0042)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe, solid_regions
from implicit_geometry_kernel.section.boundary import unary_union

FOIL = Airfoil.naca4("2418")


def _blade(stations):
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3, trailing_edge="pinch")


@pytest.fixture(scope="module")
def tapered():
    return BladeField(_blade([Station(float(z), 1.0 - 0.05 * z, FOIL, twist=5.0 - z, pitch_axis=0.3)
                              for z in (0.0, 4.0)]))


def _first_moments(geom):
    """Area and centroid by an independent shoelace: outer rings add, holes subtract."""
    a = sx = sy = 0.0
    for part in (getattr(geom, "geoms", None) or (geom,)):
        for k, ring in enumerate([part.exterior, *part.interiors]):
            p = np.asarray(ring.coords, float)[:, :2]
            x0, y0, x1, y1 = p[:-1, 0], p[:-1, 1], p[1:, 0], p[1:, 1]
            c = x0 * y1 - x1 * y0
            da, dx, dy = c.sum() / 2, ((x0 + x1) * c).sum() / 6, ((y0 + y1) * c).sum() / 6
            sign = (1.0 if da >= 0 else -1.0) * (1.0 if k == 0 else -1.0)
            a, sx, sy = a + sign * da, sx + sign * dx, sy + sign * dy
    return a, (sx / a, sy / a) if a else (0.0, 0.0)


def _totals(regions):
    a = sum(r.area for r in regions)
    cx = sum(r.area * r.centroid[0] for r in regions) / a
    cy = sum(r.area * r.centroid[1] for r in regions) / a
    return a, cx, cy


def test_regions_on_the_z_plane_are_the_cut_regions_with_their_shoelace_properties(tapered):
    jet = probe(tapered, 2.0)
    regions = jet.regions()
    cut_regions = {r.name: r for r in solid_regions(jet.cut)}
    assert {r.name for r in regions} == set(cut_regions)
    for r in regions:
        poly = cut_regions[r.name].polygon
        assert r.area == pytest.approx(poly.area, rel=1e-9, abs=1e-15)
        if r.area > 0.0:
            assert r.centroid == pytest.approx(_first_moments(poly)[1], abs=1e-9)
            assert r.ixx >= 0.0 and r.iyy >= 0.0 and r.ixy ** 2 <= r.ixx * r.iyy * (1 + 1e-9)
        assert r.layers == tuple(cut_regions[r.name].layers)


def test_regions_add_up_to_the_whole_section(tapered):
    jet = probe(tapered, 1.3)
    regions = jet.regions()
    whole = unary_union([r.polygon for r in solid_regions(jet.cut)])
    a, cx, cy = _totals(regions)
    assert a == pytest.approx(whole.area, rel=1e-9)
    assert (cx, cy) == pytest.approx(_first_moments(whole)[1], abs=1e-9)


def test_on_the_normal_plane_of_a_leaning_prism_the_area_shrinks_by_the_lean():
    theta = np.radians(8.0)
    geo = _blade([Station(float(z), 1.0, FOIL, twist=0.0, pitch_axis=0.3, offset=(0.0, np.tan(theta) * z))
                  for z in (0.0, 4.0)])
    fld = BladeField(geo)
    s = 2.0 / np.cos(theta)
    flat, square = probe(fld, s).regions(), probe(fld, s, plane="normal").regions()
    assert [r.name for r in flat] == [r.name for r in square]
    for a, b in zip(flat, square):
        assert b.area == pytest.approx(a.area * np.cos(theta), rel=1e-6, abs=1e-12)
