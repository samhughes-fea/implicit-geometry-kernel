"""A web foot beside a vertex of the skin takes that vertex's place (SG-047, issue 549)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

SKIN = 0.004
#: A foot nearer a skin vertex than this takes its place: a thousandth of the skin gauge.
REACH = 1e-3 * SKIN


def _section(offset):
    """A round section whose aft web stands ``offset`` metres aft of the crown vertex."""
    foil = Airfoil.ellipse(1.0)
    stations = [Station(z, 1.0, foil, pitch_axis=0.5) for z in (0.0, 4.0)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", SKIN, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.5, web_positions=(0.3, 0.5 + offset), trailing_edge="pinch")
    return geo.section_at(2.0)


def _lengths(mid):
    points = np.asarray(mid.points)
    return np.array([np.linalg.norm(points[s.end] - points[s.start]) for s in mid.segments])


@pytest.mark.parametrize("offset", [0.0, 2e-9, 1e-8, -1e-8, 1e-6, -1e-6, 3e-6])
def test_no_wall_segment_beside_a_foot_is_shorter_than_the_reach(offset):
    assert _lengths(_section(offset).mid_surface()).min() > REACH


@pytest.mark.parametrize("offset", [0.0, 1e-6, 3e-6])
def test_the_foot_stays_on_the_web_axis_and_is_shared_with_the_skin(offset):
    mid = _section(offset).mid_surface()
    web = [s for s in mid.segments if s.name == "shear_web_1"]
    skin_points = {p for s in mid.segments if s.kind == "skin" for p in (s.start, s.end)}
    assert web
    for foot in (web[0].start, web[-1].end):
        # the web is not moved to the vertex: its foot keeps the web's own chord position
        assert mid.points[foot][0] == pytest.approx(offset, abs=1e-12)
        assert foot in skin_points


def test_the_cells_keep_their_area():
    beside, clear = _section(3e-6), _section(1e-5)
    assert len(beside.cells) == len(clear.cells) == 3
    assert sum(c.area for c in beside.cells) == pytest.approx(sum(c.area for c in clear.cells), rel=1e-8)


def test_a_vertex_outside_the_reach_is_kept():
    # the segment from the foot to the vertex is there, and is the shortest
    assert REACH < _lengths(_section(1e-5).mid_surface()).min() < 1.01e-5
