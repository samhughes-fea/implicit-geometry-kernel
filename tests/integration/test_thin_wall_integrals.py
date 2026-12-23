"""The kernel's one thin-wall integral (R7.24): closed forms, end faces, and the cut and jet that call it."""

import warnings

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe
from implicit_geometry_kernel.integration import (
    ThinWallIntegrals,
    as_strips,
    strip_integrals,
    thin_wall_integrals,
)

R, T = 1.0, 0.1


def _ring(n: int = 64, radius: float = R) -> np.ndarray:
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    return radius * np.column_stack([np.cos(th), np.sin(th)])


def _annulus(inner: float, outer: float) -> tuple[float, float]:
    return np.pi * (outer**2 - inner**2), np.pi * (outer**4 - inner**4) / 4.0


def test_a_ring_matches_the_annulus_to_the_curve_fit():
    got = thin_wall_integrals(_ring(), T)
    area, second = _annulus(R - T / 2, R + T / 2)
    assert got.area == pytest.approx(area, rel=1e-6)
    assert got.ixx == pytest.approx(second, rel=1e-6) and got.iyy == pytest.approx(second, rel=1e-6)
    assert got.centroid == pytest.approx((0.0, 0.0), abs=1e-9) and got.ixy == pytest.approx(0.0, abs=1e-9)
    assert got.enclosed_area == pytest.approx(np.pi * R**2, rel=1e-6)
    assert got.ds_over_t == pytest.approx(2.0 * np.pi * R / T, rel=1e-6)
    assert got.bredt == pytest.approx(2.0 * np.pi * R**3 * T, rel=1e-6)


def test_the_curvature_term_is_twice_the_own_bending_term_on_a_ring():
    """Of the exact ``pi R t^3 / 2``, a strip's own bending is a third and the curvature term two thirds."""
    got = thin_wall_integrals(_ring(), T)
    line = thin_wall_integrals(_ring(), T, through_thickness=False)
    assert line.ixx == pytest.approx(np.pi * R**3 * T, rel=1e-6)
    assert (got.ixx - line.ixx) / (np.pi * R * T**3 / 4.0) == pytest.approx(1.0, rel=1e-6)  # per axis: half of the polar


def test_a_strip_at_depth_is_the_annulus_it_covers():
    """Depth to the left of an anticlockwise ring is inward: the strip of depth ``e`` is centred on ``R - e``."""
    e = 0.07
    got = thin_wall_integrals(_ring(), T, depth=e)
    area, second = _annulus(R - e - T / 2, R - e + T / 2)
    assert got.area == pytest.approx(area, rel=1e-6) and got.ixx == pytest.approx(second, rel=1e-6)
    assert got.enclosed_area == pytest.approx(np.pi * (R - e) ** 2, rel=1e-6)
    assert got.ds_over_t == pytest.approx(2.0 * np.pi * (R - e) / T, rel=1e-6)


def test_an_open_half_ring_has_the_exact_centroid():
    th = np.linspace(0.0, np.pi, 65)
    got = thin_wall_integrals(np.column_stack([np.cos(th), np.sin(th)]), T, closed=False)
    ri, ro = R - T / 2, R + T / 2
    assert got.centroid[1] == pytest.approx(4.0 * (ro**3 - ri**3) / (3.0 * np.pi * (ro**2 - ri**2)), rel=1e-6)
    assert got.enclosed_area is None and got.bredt is None


SQUARE = np.array([[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]])


@pytest.mark.parametrize("depth", [0.0, 0.3])
def test_a_square_frame_is_exact_with_mitred_corners(depth):
    got = thin_wall_integrals(SQUARE, T, depth=depth, smooth=False)
    side = 2.0 - 2.0 * depth
    outer, inner = side + T, side - T
    assert got.area == pytest.approx(outer**2 - inner**2, rel=1e-13)
    assert got.ixx == pytest.approx((outer**4 - inner**4) / 12.0, rel=1e-13)
    assert got.centroid == pytest.approx((1.0, 1.0), abs=1e-13)
    assert got.enclosed_area == pytest.approx(side**2, rel=1e-13)
    assert got.ds_over_t == pytest.approx(4.0 * side / T, rel=1e-13)


def test_strips_that_share_an_end_point_are_mitred():
    a, b, t = as_strips(np.vstack([SQUARE, SQUARE[:1]]), T)
    got = strip_integrals(a, b, t)
    assert got.area == pytest.approx(2.1**2 - 1.9**2, rel=1e-13)
    assert got.ixx == pytest.approx((2.1**4 - 1.9**4) / 12.0, rel=1e-13)
    # the same strips taken one at a time are square-ended: they miss the four corner squares' net t^2 each
    apart = sum(strip_integrals(a[i:i + 1], b[i:i + 1], t[i:i + 1]).area for i in range(4))
    assert apart == pytest.approx(4 * 2.0 * T, rel=1e-13)


def test_an_end_face_slants_the_end_and_a_negative_thickness_takes_away():
    a, b = np.array([[0.0, 0.0]]), np.array([[1.0, 0.0]])
    square = strip_integrals(a, b, [0.2])
    slanted = strip_integrals(a, b, [0.2], end_face=[[1.0, 1.0]])  # the end leans forward on the left
    assert slanted.area == pytest.approx(square.area, rel=1e-14)  # a slant moves area, it adds none
    assert slanted.centroid[1] == pytest.approx(0.2**3 / 12.0 / 0.2, rel=1e-13)  # int q * q dq / area
    both = strip_integrals(np.vstack([a, a]), np.vstack([b, [[0.4, 0.0]]]), [0.2, -0.2])
    assert both.area == pytest.approx(0.6 * 0.2, rel=1e-13) and both.centroid[0] == pytest.approx(0.7, rel=1e-13)
    flat = strip_integrals(a, b, [0.2], end_face=[[1.0, 0.01]])  # a face nearly along the strip is made square
    assert flat.centroid == pytest.approx(square.centroid, abs=1e-15)


def test_the_centre_line_sums_carry_nothing_through_the_thickness():
    a, b, t = as_strips(np.vstack([SQUARE, SQUARE[:1]]), T)
    got = strip_integrals(a, b, t, through_thickness=False)
    assert got.area == pytest.approx(8.0 * T, rel=1e-14)
    assert got.ixx == pytest.approx(T * (2 * 2.0 * 1.0 + 2 * 2.0**3 / 12.0), rel=1e-14)


def test_thickness_may_vary_along_the_mid_line():
    """A wall from 0.1 to 0.3 thick along a straight line: a trapezium."""
    got = thin_wall_integrals(np.array([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]), [0.1, 0.2, 0.3], closed=False, smooth=False)
    assert got.area == pytest.approx(0.4, rel=1e-13)
    assert got.centroid[0] == pytest.approx((0.1 * 2.0 * 1.0 + 0.2 * 2.0 / 2.0 * 4.0 / 3.0) / 0.4, rel=1e-13)


def test_bad_input_is_refused():
    with pytest.raises(ValueError, match="needs a thickness"):
        thin_wall_integrals(SQUARE)
    with pytest.raises(ValueError, match="one value per mid-line point"):
        thin_wall_integrals(SQUARE, [0.1, 0.2], smooth=False)
    with pytest.raises(ValueError, match="one end face per strip"):
        strip_integrals(SQUARE[:2], SQUARE[1:3], [0.1, 0.1], end_face=[[0.0, 1.0]])
    assert strip_integrals(np.zeros((0, 2)), np.zeros((0, 2)), []).area == 0.0


def _jet(layout: str = "2D-F-LC-0R", t: float = 0.004):
    foil = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, foil, pitch_axis=0.3), Station(4.0, 0.7, foil, pitch_axis=0.3)]
    geo = BladeGeometry(stations, layout, t, spar_cap_thickness=3 * t, shear_web_thickness=1.5 * t, pitch_axis=0.3,
                        span_interp="linear")
    return probe(BladeField(geo), 1.37)


def test_a_cut_and_a_jet_are_integrated_by_the_same_function():
    jet = _jet()
    assert isinstance(jet.integrals(), ThinWallIntegrals) and isinstance(jet.cut.integrals(), ThinWallIntegrals)
    assert thin_wall_integrals(jet) == jet.integrals()
    # both are boundary integration, and say so; so do the jet's exact regions
    assert jet.integrals().method == jet.cut.integrals().method == "boundary"
    assert {r.method for r in jet.regions()} == {"boundary"}
    assert thin_wall_integrals(jet.cut) == jet.cut.integrals()
    with pytest.raises(ValueError, match="carries its own thicknesses"):
        thin_wall_integrals(jet.cut, 0.01)


def test_a_skin_cut_gains_its_through_thickness_terms():
    """A cut of a skin alone: the old ``geometric_integrals`` left out ``t^3`` terms worth 3e-4 of ``I_xx``."""
    from implicit_geometry_kernel.blade.geometric import geometric_integrals

    jet = _jet("0A-LC-0R")
    walls = [r for r in jet.regions() if r.kind != "core"]
    area = sum(r.area for r in walls)
    cy = sum(r.area * r.centroid[1] for r in walls) / area
    exact = sum(r.ixx + r.area * (r.centroid[1] - cy) ** 2 for r in walls)
    new, old = jet.cut.integrals(), geometric_integrals(jet.cut)
    assert new.area == pytest.approx(old.area, rel=1e-12)
    assert abs(new.ixx / exact - 1.0) < 1e-5 < 1e-4 < abs(old.ixx / exact - 1.0)


@pytest.mark.parametrize("package, name", [
    ("implicit_geometry_kernel", "geometric_integrals"), ("implicit_geometry_kernel", "GeometricIntegrals"),
    ("implicit_geometry_kernel.blade", "geometric_integrals"), ("implicit_geometry_kernel.blade", "GeometricIntegrals"),
    ("implicit_geometry_kernel.blade", "JetIntegrals"), ("implicit_geometry_kernel.integration", "thin_wall_tensors"),
    ("implicit_geometry_kernel.integration", "ThinWallTensors"),
])
def test_the_old_names_warn_and_still_work(package, name):
    import importlib

    module = importlib.import_module(package)
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        old = getattr(module, name)
    assert old is not None
    assert any(issubclass(w.category, DeprecationWarning) and "0.9.18" in str(w.message) for w in seen)
