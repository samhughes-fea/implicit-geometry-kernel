"""The constructions of the section solid mesh and their errors (R14, plan SR9).

The mitre column of a run end, the medial depth of the trailing-edge wedge and the
order of the mesh's area error, each against a closed form.
"""

from types import SimpleNamespace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import section_solid_mesh
from implicit_geometry_kernel.mesh.solid.section import _Loop, _medial_depth, _segments


def _loop(runs: list[np.ndarray], gauge: float = 0.0) -> _Loop:
    named = [SimpleNamespace(name=f"run_{k}", kind="skin", points=p, thickness=gauge) for k, p in enumerate(runs)]
    ends = np.cumsum([0.0] + [float(np.linalg.norm(np.diff(p, axis=0), axis=1).sum()) for p in runs])
    intervals = {r.name: (float(a), float(b)) for r, a, b in zip(named, ends, ends[1:])}
    return _Loop(SimpleNamespace(loop=named, branches=(), arc_intervals=lambda: intervals))


def test_the_mitre_of_two_straight_runs_is_on_both_offset_lines():
    """(R14.2): the point at ``n / c`` on the mitre is at distance ``n`` from both runs' lines."""
    corners = np.array([[0.0, 0.0], [1.0, 0.0], [1.3, 0.8], [-0.2, 0.9]])
    runs = [np.linspace(p, q, 9) for p, q in zip(corners, np.roll(corners, -1, axis=0))]
    loop = _loop(runs)
    for k in range(4):
        P, ray, c = loop.column(float(loop.a0[k]))
        before, after = corners[k] - corners[k - 1], corners[(k + 1) % 4] - corners[k]
        turn = np.arccos(before @ after / np.linalg.norm(before) / np.linalg.norm(after))
        assert c == pytest.approx(np.cos(turn / 2.0), abs=1e-12)
        assert P == pytest.approx(corners[k], abs=1e-12)
        X = P + 0.01 / c * ray
        for e in (before, after):
            e = e / np.linalg.norm(e)
            assert abs(e[0] * (X - P)[1] - e[1] * (X - P)[0]) == pytest.approx(0.01, abs=1e-14)


def test_the_mitre_of_two_curved_runs_is_off_their_offsets_by_the_curvature_term():
    """(R14.3): on two arcs of radius ``R`` the mitre point is ``kappa n^2 tan^2(theta / 2) / 2``
    off each offset arc, to the next order in ``n / R``."""
    R, d = 1.0, 0.6
    x0 = np.sqrt(R * R - d * d)
    half = np.arctan2(x0, d)
    w = np.linspace(-half, half, 129)
    upper = np.column_stack([R * np.sin(w[::-1]), R * np.cos(w[::-1]) - d])     # from +x0 to -x0, above
    lower = np.column_stack([R * np.sin(w), d - R * np.cos(w)])                 # from -x0 to +x0, below
    loop = _loop([upper, lower])
    P, ray, c = loop.column(0.0)
    assert P == pytest.approx([x0, 0.0], abs=1e-12)
    assert ray == pytest.approx([1.0, 0.0], abs=1e-6)
    assert c == pytest.approx(x0 / R, abs=1e-6)       # cos(theta / 2), to the spline's end slope
    tan_half = d / x0
    for n in (0.005, 0.01, 0.02):
        X = P + n / c * ray
        off = np.hypot(X[0], X[1] + d) - (R + n)      # distance from the upper arc's offset
        estimate = 0.5 / R * n * n * tan_half**2
        assert off == pytest.approx(estimate, rel=3.0 * n / R + 1e-3)  # R14.3: next order n / R


def test_the_medial_depth_of_a_straight_wedge_is_exact():
    """(R14.4): from a point ``r`` from the apex of a wedge of half angle ``beta`` the medial
    axis is ``r tan(beta)`` along the normal, found to the bisection's last bit."""
    beta, r = np.radians(7.0), 0.05
    apex = np.zeros(2)
    up = np.array([-np.cos(beta), np.sin(beta)])
    down = np.array([-np.cos(beta), -np.sin(beta)])
    ring = np.array([apex, 0.3 * up, 0.3 * down, apex])
    A, B = _segments([ring])
    o = r * up
    inward = np.array([-np.sin(beta), -np.cos(beta)])
    gap = 2.0 * r * np.tan(beta) / np.cos(beta)
    depth = _medial_depth(o, inward, A, B, gap)
    assert depth == pytest.approx(r * np.tan(beta), abs=1e-15)


@pytest.mark.parametrize("share", [0.5, 0.999, 1.001, 1.5])
def test_a_medial_depth_asked_for_up_to_enough_is_the_depth_or_enough(share):
    """(R14.4): with ``enough`` the answer is the smaller of the two, as the row scale reads it."""
    beta, r = np.radians(7.0), 0.05
    up = np.array([-np.cos(beta), np.sin(beta)])
    down = np.array([-np.cos(beta), -np.sin(beta)])
    A, B = _segments([np.array([np.zeros(2), 0.3 * up, 0.3 * down, np.zeros(2)])])
    inward = np.array([-np.sin(beta), -np.cos(beta)])
    gap = 2.0 * r * np.tan(beta) / np.cos(beta)
    depth = _medial_depth(r * up, inward, A, B, gap)
    enough = share * depth
    assert min(enough, _medial_depth(r * up, inward, A, B, gap, enough)) == min(enough, depth)


def test_the_medial_depth_moves_by_no_more_than_the_far_side_does():
    """(R14.5): moving the far side by ``delta`` moves the medial depth by at most ``delta``."""
    beta, r, delta = np.radians(7.0), 0.05, 1.0e-5
    up = np.array([-np.cos(beta), np.sin(beta)])
    down = np.array([-np.cos(beta), -np.sin(beta)])
    inward = np.array([-np.sin(beta), -np.cos(beta)])
    out_down = np.array([np.sin(beta), -np.cos(beta)])
    depths = []
    for shift in (0.0, delta):
        far = [0.3 * down + shift * out_down, -0.05 * down + shift * out_down]
        ring = np.array([-0.05 * up, 0.3 * up, far[0], far[1], -0.05 * up])
        A, B = _segments([ring])
        depths.append(_medial_depth(r * up, inward, A, B, 0.02))
    moved = depths[1] - depths[0]
    assert 0.0 < moved <= delta
    assert moved == pytest.approx(delta / (1.0 + np.cos(2.0 * beta)), rel=1e-9)


def test_area_error_orders_of_linear_and_quadratic_elements():
    """(R14.6), (R14.7): the area error is second order with straight edges and at least
    third order with mid-side nodes on the true curves."""
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, af, twist=0.0, pitch_axis=0.3)]
    cut = BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, 0.002, pitch_axis=0.3,
                        trailing_edge="medial").section_at(2.5)

    def area(h: float, order: int) -> float:
        return float(sum(section_solid_mesh(cut, element_size=h, order=order).region_areas().values()))

    # the areas fall towards one value down to this size: the step from h = 0.01 is 1e-8
    reference = area(0.005, 2)
    linear = [abs(area(h, 1) - reference) for h in (0.04, 0.02)]
    # from h = 0.04 down: at 0.08 the nose's core is a few elements and the order only just three
    quadratic = [abs(area(h, 2) - reference) for h in (0.04, 0.02, 0.01)]
    assert np.log2(linear[0] / linear[1]) > 1.7
    assert np.log2(quadratic[0] / quadratic[1]) > 3.0
    assert np.log2(quadratic[1] / quadratic[2]) > 3.5
    assert quadratic[2] < 1.0e-6 * reference
