"""An aerofoil from points keeps every corner, not only one at the trailing end (BG-160)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil


def _thickness(x, t=0.30):
    return 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1015 * x**4)


def _base_drawn_foil(n_base: int):
    """A 30 % symmetric foil cut at 0.9 c, with a base drawn as points.

    Each side's base runs in straight steps from (0.9, y0) to (0.92, y0 / 4), turning about
    50 degrees from the surface ahead of it; the trailing edge between the sides is open.
    """
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 61)))
    x = x[x <= 0.9]
    if x[-1] < 0.9:
        x = np.append(x, 0.9)
    y = _thickness(x)
    y0 = float(y[-1])
    f = np.linspace(0.0, 1.0, n_base + 1)[1:]
    base = np.column_stack([0.9 + 0.02 * f, y0 * (1.0 - 0.75 * f)])
    upper = np.vstack([np.column_stack([x, y]), base])
    lower = upper.copy()
    lower[:, 1] *= -1.0
    pts = np.vstack([upper[::-1], lower[1:]])  # Selig order: TE, upper surface, LE, lower surface, TE
    return Airfoil(pts, name="base drawn"), y0


@pytest.mark.parametrize("n_base", [3, 4, 6])
def test_a_base_listed_as_points_stays_straight_behind_its_corner(n_base):
    foil, y0 = _base_drawn_foil(n_base)
    xs = np.linspace(0.9, 0.92, 101)
    line = y0 * (1.0 - 0.75 * (xs - 0.9) / 0.02)
    # chord fractions of the foil's own extent (its spline nose sits a hair ahead of x = 0)
    xs = (xs - foil._x0) / foil._span
    # The surface behind the corner is the straight base: one spline through the
    # corner bowed it outward (BG-160).
    np.testing.assert_allclose(foil.surface("upper", xs), line, atol=1e-9)
    np.testing.assert_allclose(foil.surface("lower", xs), -line, atol=1e-9)


def test_a_smooth_foil_has_no_corner():
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 41)))  # sparse: the nose turns sharply
    y = _thickness(x, 0.12)
    side = np.column_stack([x, y])
    assert Airfoil._corners(side) == []
