"""Chordwise sampling of aerofoil outlines: uniform or cosine (R2, Section 3.7)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil
from implicit_geometry_kernel.sdf.shapes.airfoil import DEFAULT_SPACING, AirfoilSDF, chord_stations


def _area(pts: np.ndarray) -> float:
    x, y = pts[:, 0], pts[:, 1]
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def test_uniform_is_todays_sampling():
    foil = Airfoil.naca4("2418")
    x = np.linspace(0.0, 1.0, 161)
    pts = foil.contour_points(161, spacing="uniform")
    assert pts.shape == (321, 2)
    # evenly spaced in each side's parameter (Airfoil.point): the chord fraction itself
    # wherever the side never turns back in x (BG-184)
    assert np.array_equal(pts[:161], foil.point("upper", x[::-1]))
    assert np.array_equal(pts[161:], foil.point("lower", x[1:]))
    # a side that never turns back is spread evenly over its own span in x (all of
    # the chord, or from a hair aft of x = 0 where the other side reaches further forward)
    for side, part in (("upper", pts[:161][::-1]), ("lower", pts[160:])):
        if not foil.turns_back(side):
            step = (part[-1, 0] - part[0, 0]) / 160
            assert np.allclose(np.diff(part[:, 0]), step, rtol=0.0, atol=1e-15)


def test_cosine_clusters_at_both_ends():
    x = chord_stations(161, "cosine")
    assert x[0] == 0.0 and x[-1] == 1.0 and np.all(np.diff(x) > 0.0)
    gaps = np.diff(x)
    assert gaps[0] < 0.01 * gaps[80] and gaps[-1] < 0.01 * gaps[80]
    np.testing.assert_allclose(x, 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 161))), atol=1e-15)


def test_cosine_resolves_the_leading_edge():
    foil = Airfoil.naca4("2418")
    ref = _area(foil.contour_points(20001, spacing="cosine"))
    uni = abs(_area(foil.contour_points(161, spacing="uniform")) / ref - 1.0)
    cos = abs(_area(foil.contour_points(161, spacing="cosine")) / ref - 1.0)
    assert cos < 0.2 * uni


def test_spacing_reaches_the_field_and_the_derived_sections():
    foil = Airfoil.naca4("2418")
    sdf = foil.to_sdf(chord=2.0, n=81, spacing="cosine")
    np.testing.assert_allclose(sdf._verts, 2.0 * foil.contour_points(81, spacing="cosine")[:-1], atol=1e-15)
    same = AirfoilSDF.from_airfoil(foil, chord=2.0, n=81, spacing="cosine")
    assert np.array_equal(same._verts, sdf._verts)
    other = Airfoil.naca4("0012")
    for derived in (
        foil.with_thickness(0.21, spacing="cosine"),
        foil.with_te_thickness(0.02, spacing="cosine"),
        Airfoil.blend(foil, other, 0.5, spacing="cosine"),
        Airfoil.cylinder_to_airfoil(foil, 0.5, spacing="cosine"),
        Airfoil.interpolate_by_thickness(foil, other, 0.15, spacing="cosine"),
    ):
        assert len(derived.contour_points(41, spacing="cosine")) == 81


@pytest.mark.parametrize(
    "call",
    [
        lambda f: f.contour_points(41),
        lambda f: f.to_sdf(chord=1.0, n=41),
        lambda f: AirfoilSDF.from_airfoil(f, n=41),
        lambda f: f.with_thickness(0.2),
        lambda f: f.with_te_thickness(0.01),
        lambda f: Airfoil.blend(f, Airfoil.naca4("0012"), 0.5),
        lambda f: Airfoil.cylinder_to_airfoil(f, 0.5),
        lambda f: Airfoil.interpolate_by_thickness(f, Airfoil.naca4("0012"), 0.15),
    ],
)
def test_omitting_spacing_is_cosine_without_a_warning(call):
    import warnings

    foil = Airfoil.naca4("2418")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        call(foil)
    assert DEFAULT_SPACING == "cosine"
    np.testing.assert_allclose(foil.contour_points(41), foil.contour_points(41, spacing="cosine"))


def test_unknown_spacing_is_refused():
    with pytest.raises(ValueError, match="spacing"):
        Airfoil.naca4("2418").contour_points(41, spacing="sine")
