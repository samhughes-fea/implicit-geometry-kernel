"""An aerofoil whose side turns back in x as drawn (BG-184).

The upper side's own points hook forward behind the nose and then run aft, so the
side crosses some chord positions three times. Sorting that side's samples by x, as
the y(x) table used to, interleaves the branches and folds the outline back on itself.
"""

from __future__ import annotations

import numpy as np

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.loft.loft_tables import side_curves

UPPER = [(1.0, 0.01), (0.7, 0.12), (0.4, 0.18), (0.15, 0.17), (0.04, 0.14), (0.07, 0.10), (0.02, 0.05)]
LOWER = [(0.0, 0.0), (0.02, -0.05), (0.1, -0.08), (0.4, -0.1), (0.7, -0.06), (1.0, -0.01)]

#: The sharpest turn, in degrees, an outline of this section may take at a vertex.
#: Its own points turn by about 110 degrees at the hook; the old y(x) table folded it
#: by over 160.
FOLD_DEG = 120.0


def _foil() -> Airfoil:
    return Airfoil(np.array(UPPER + LOWER), "blunt nose")


def _sharpest_turn_deg(points: np.ndarray) -> float:
    d = np.diff(points, axis=0)
    d = d[np.linalg.norm(d, axis=1) > 1e-12]
    a = np.arctan2(d[:, 1], d[:, 0])
    return float(np.degrees(np.max(np.abs((np.diff(a) + np.pi) % (2.0 * np.pi) - np.pi))))


def _chords(foil: Airfoil, side: str) -> np.ndarray:
    """The side's own curve, in chord units."""
    q, xy = foil._parameter(side)
    return xy


def test_the_upper_side_turns_back_and_sorting_it_folds_the_outline():
    foil = _foil()
    assert foil.turns_back("upper") and not foil.turns_back("lower")
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 161)))
    side = np.array(UPPER + LOWER[:1])[::-1]  # leading edge to trailing edge
    table = Airfoil._monotone(side, False)  # the side sorted by x
    upper = np.interp(foil._x0 + x * foil._span, table[:, 0], table[:, 1])
    lower = foil.surface("lower", x)
    folded = np.vstack([np.column_stack([x[::-1], upper[::-1]]), np.column_stack([x[1:], lower[1:]])])
    assert _sharpest_turn_deg(folded) > FOLD_DEG


def test_contour_points_follow_the_side_without_folding():
    pts = _foil().contour_points(161)
    assert _sharpest_turn_deg(pts) < FOLD_DEG
    # and they lie on the side's own curve
    curve = _chords(_foil(), "upper")
    for p in pts[:161]:
        assert np.min(np.linalg.norm(curve - p, axis=1)) < 1e-2


def test_surface_is_the_outermost_crossing_where_the_side_turns_back():
    foil = _foil()
    curve = _chords(foil, "upper")
    xs = np.linspace(0.045, 0.065, 9)  # inside the hook, between its drawn points' x
    a, b = curve[:-1], curve[1:]
    for x in xs:
        inside = (np.minimum(a[:, 0], b[:, 0]) <= x) & (x <= np.maximum(a[:, 0], b[:, 0]))
        t = (x - a[inside, 0]) / (b[inside, 0] - a[inside, 0])
        crossings = a[inside, 1] + t * (b[inside, 1] - a[inside, 1])
        assert len(crossings) >= 2  # the side crosses this x more than once
        assert abs(float(foil.surface("upper", x)) - np.max(crossings)) < 1e-12


def test_a_side_that_never_turns_back_is_its_y_of_x():
    foil = Airfoil.naca4("2418")
    side = "upper" if not foil.turns_back("upper") else "lower"
    assert not foil.turns_back(side)
    u = np.linspace(0.0, 1.0, 41)
    p = foil.point(side, u)
    # on its own y(x), at chord fractions evenly spread over the side's span (it
    # starts a hair aft of x = 0 where the other side reaches further forward)
    assert np.array_equal(p[:, 1], foil.surface(side, p[:, 0]))
    assert np.allclose(np.diff(p[:, 0]), (p[-1, 0] - p[0, 0]) / (len(u) - 1), rtol=0.0, atol=1e-15)
    assert p[-1, 0] == 1.0


def test_an_aerofoil_saved_before_the_side_curves_reads_as_its_table():
    foil = _foil()
    old = Airfoil.__new__(Airfoil)
    old.__dict__.update({k: v for k, v in foil.__dict__.items()
                         if k not in ("_upper_curve", "_lower_curve", "_parameter_cache")})
    x = np.linspace(0.0, 1.0, 51)
    for side in ("upper", "lower"):
        assert np.array_equal(old.surface(side, x), foil.surface(side, x))
        assert not old.turns_back(side)  # the table never turns back
        p = old.point(side, x)
        assert np.array_equal(p[:, 1], old.surface(side, p[:, 0]))


def test_a_loft_between_two_such_sections_does_not_fold():
    a, b = _foil(), Airfoil.naca4("0024")
    geo = BladeGeometry([Station(0.0, 1.0, a, pitch_axis=0.3), Station(4.0, 1.0, b, pitch_axis=0.3)],
                        "0A-LC-0R", 0.003, pitch_axis=0.3)
    for z in (0.0, 1.0, 2.0):
        *_, surfaces = geo.interpolate(z)
        xu, yu, xl, yl = side_curves(surfaces)
        outline = np.vstack([np.column_stack([xu[::-1], yu[::-1]]), np.column_stack([xl[1:], yl[1:]])])
        assert _sharpest_turn_deg(outline) < FOLD_DEG
        poly = geo.oml_polyline(z)[:, :2]
        assert _sharpest_turn_deg(poly) < FOLD_DEG
