"""Sections cut normal to the curved reference axis (decision 0024, R8.28)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import NormalSectionCut, reference_axis, section_normal_at

FOIL = Airfoil.naca4("2418")

# The public normal cut is deprecated for probe(field, s, plane="normal") (decision 0041);
# its behaviour is checked here until it goes in 0.9.16.
pytestmark = pytest.mark.filterwarnings("ignore:.*section_normal_at is deprecated:DeprecationWarning")


def _blade(stations, **kw):
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3, **kw)


def _straight(offset=(0.0, 0.0)):
    return _blade([Station(float(z), 1.0 - 0.05 * z, FOIL, twist=5.0 - z, pitch_axis=0.3, offset=offset)
                   for z in (0.0, 4.0)])


def _inclined(theta):
    """A prism of one section whose axis leans by ``theta`` toward +y."""
    return _blade([Station(float(z), 1.0, FOIL, twist=0.0, pitch_axis=0.3, offset=(0.0, np.tan(theta) * z))
                   for z in (0.0, 4.0)])


def _capture(geo, monkeypatch):
    seen = []
    build = geo._build_cut

    def spy(z, interpolated):
        seen.append(interpolated)
        return build(z, interpolated)

    monkeypatch.setattr(geo, "_build_cut", spy)
    return seen


@pytest.mark.parametrize("offset", [(0.0, 0.0), (0.12, -0.07)])
def test_straight_axis_reproduces_the_z_cut(offset):
    geo = _straight(offset)
    for z in (0.5, 2.0, 3.3):
        normal = geo.section_normal_at(z)
        cut = geo.section_at(z)
        assert isinstance(normal, NormalSectionCut)
        assert normal.slope_deg == 0.0 and normal.z_range == (z, z)
        assert normal.origin == pytest.approx([*offset, z], abs=1e-15)
        assert normal.frame == pytest.approx(np.eye(3), abs=1e-15)
        assert normal.cut.twist == pytest.approx(cut.twist, abs=1e-12)
        assert [(w.label, w.kind) for w in normal.cut.walls] == [(w.label, w.kind) for w in cut.walls]
        for a, b in zip(normal.cut.walls, cut.walls):
            assert a.thickness == pytest.approx(b.thickness, abs=1e-15)
            pa, pb = np.asarray(a.points, float), np.asarray(b.points, float)
            assert pa[:, :2] == pytest.approx(pb[:, :2] - np.asarray(offset), abs=1e-12)
            assert normal.to_blade(pa) == pytest.approx(np.column_stack([pb[:, :2], np.full(len(pb), z)]), abs=1e-12)


def test_inclined_prism_is_foreshortened_by_the_lean(monkeypatch):
    theta = np.radians(8.0)
    geo = _inclined(theta)
    seen = _capture(geo, monkeypatch)
    normal = section_normal_at(geo, 2.0)
    chord, twist, pitch, offset, (x, upper, lower) = seen[-1]
    _, _, _, _, (x0, upper0, lower0) = geo.interpolate(2.0)
    assert normal.slope_deg == pytest.approx(8.0, abs=1e-9)
    assert normal.z_range[0] < 2.0 < normal.z_range[1]
    assert chord == pytest.approx(1.0, abs=1e-12)
    assert twist == pytest.approx(0.0, abs=1e-9)
    assert pitch == pytest.approx(0.3, abs=1e-12)
    assert offset == (0.0, 0.0)
    # the leaning rulings meet the normal plane at (x, y cos theta)
    assert x == pytest.approx(x0, abs=0.0)
    assert upper == pytest.approx(np.asarray(upper0) * np.cos(theta), abs=1e-12)
    assert lower == pytest.approx(np.asarray(lower0) * np.cos(theta), abs=1e-12)
    axis = reference_axis(geo)
    assert normal.origin == pytest.approx(axis.point([2.0])[0], abs=1e-15)
    assert normal.s == pytest.approx(2.0 / np.cos(theta), rel=1e-9)
    # plane points land on the plane through the axis point
    pts = normal.to_blade(np.asarray(normal.cut.walls[0].points, float))
    assert (pts - normal.origin) @ normal.frame[2] == pytest.approx(0.0, abs=1e-12)


def test_prebent_axis_cut_stays_in_its_plane():
    zs = np.linspace(0.0, 6.0, 25)
    geo = _blade([Station(float(z), 1.0 - 0.08 * z, FOIL, twist=8.0 - 1.5 * z, pitch_axis=0.3,
                          offset=(0.0, 0.02 * z * z)) for z in zs], span_interp="pchip")
    seen_axis = reference_axis(geo)
    normal = section_normal_at(geo, 4.0, axis=seen_axis)
    assert normal.slope_deg == pytest.approx(np.degrees(np.arctan(0.16)), abs=0.02)  # PCHIP of the stations
    assert normal.frame @ normal.frame.T == pytest.approx(np.eye(3), abs=1e-12)
    for wall in normal.cut.walls:
        pts = normal.to_blade(np.asarray(wall.points, float))
        assert (pts - normal.origin) @ normal.frame[2] == pytest.approx(0.0, abs=1e-12)


def test_a_kinked_axis_is_refused():
    geo = _blade([Station(z, 1.0, FOIL, pitch_axis=0.3, offset=(0.0, o)) for z, o in ((0.0, 0.0), (2.0, 0.0), (4.0, 0.4))],
                 span_interp="linear")
    with pytest.raises(ValueError, match="C1 axis"):
        geo.section_normal_at(3.0)


def test_a_plane_that_leaves_the_blade_is_refused():
    geo = _inclined(np.radians(8.0))
    with pytest.raises(ValueError, match="leaves the blade"):
        geo.section_normal_at(0.0)


def test_the_public_normal_cut_warns_and_names_the_probe():
    geo = _straight()
    with pytest.warns(DeprecationWarning, match=r"probe\(field, s, plane='normal'\).*0\.9\.16"):
        section_normal_at(geo, 2.0)
    with pytest.warns(DeprecationWarning, match="0.9.16"):
        geo.section_normal_at(2.0)
