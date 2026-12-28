"""The nose of an aerofoil given by points, as tabulated and with its depth scaled (BG-194)."""

import numpy as np
import pytest

from implicit_geometry_kernel.blade import Airfoil
from implicit_geometry_kernel.sdf import naca_four_digit_vertices


def _contour(depth: float, n: int = 361) -> np.ndarray:
    """Selig-order points: NACA 4415 tabulated on x from 0 to 1, depth scaled by ``depth``.

    The section runs ahead of x = 0, so a table that starts there cuts its nose: the
    first point is on the pressure side and the next one on the suction side is 1 % of
    chord above it, where the spacing beyond is a few hundredths of that. The depth is
    scaled about the vertical mid-line, each point keeping its x.
    """
    v = naca_four_digit_vertices(0.04, 0.4, 0.15, 8001, 1.0, closed_te=True)
    le = int(np.argmin(v[:, 0]))
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n)))
    yu, yl = np.interp(x, *v[: le + 1][::-1].T), np.interp(x, *v[le:].T)
    mid, half = 0.5 * (yu + yl), 0.5 * (yu - yl) * depth
    yu, yl = mid + half, mid - half
    yl[0] = yl[1]
    return np.vstack([np.column_stack([x, yu])[:0:-1], np.column_stack([x, yl])])


def _distance_to_polyline(q: np.ndarray, p: np.ndarray) -> np.ndarray:
    a, d = p[:-1], np.diff(p, axis=0)
    s = np.clip(np.einsum("ijk,jk->ij", q[:, None] - a, d) / np.einsum("jk,jk->j", d, d), 0.0, 1.0)
    return np.linalg.norm(q[:, None] - (a + s[..., None] * d), axis=2).min(axis=1)


@pytest.mark.parametrize("depth", [0.8, 1.0, 1.3, 1.6, 2.0])
def test_the_surfaces_follow_the_points_round_the_nose(depth):
    p = _contour(depth)
    le = int(np.argmin(p[:, 0]))
    foil = Airfoil(p)
    # every point is on its own surface: the split put none on the other side
    assert np.abs(foil.surface("upper", p[:le, 0]) - p[:le, 1]).max() < 1e-9
    assert np.abs(foil.surface("lower", p[le:, 0]) - p[le:, 1]).max() < 1e-9
    # and between the points the surfaces stay with them and do not cross
    x = np.linspace(0.0, 1.0, 1001) ** 2
    upper, lower = foil.surface("upper", x), foil.surface("lower", x)
    assert np.all(upper[1:-1] > lower[1:-1])
    q = np.vstack([np.column_stack([x, upper]), np.column_stack([x, lower])])
    assert _distance_to_polyline(q, p).max() < 1e-4


@pytest.mark.parametrize("depth", [0.8, 1.0, 2.0])
def test_the_mid_line_has_no_jitter_at_the_nose(depth):
    """A consumer that scales the depth about this mid-line gets a smooth contour back."""
    p = _contour(depth)
    foil = Airfoil(p)
    x = p[int(np.argmin(p[:, 0])):, 0]
    x = x[(x > 1e-4) & (x < 0.02)]
    mid = 0.5 * (foil.surface("upper", x) + foil.surface("lower", x))
    assert np.all(np.diff(mid) > 0.0)
