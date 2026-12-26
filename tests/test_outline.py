"""Chord points and the outer-mould-line area, in B."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.outline import chord_point, oml_area
from implicit_geometry_kernel.frames.transforms.swapped import transform_vectors_swapped_to_B
from implicit_geometry_kernel.mesh.shell.frames import chord_directions

CHORD, PITCH, TWIST, OFFSET = 2.0, 0.3, 30.0, (0.1, -0.05)


def _blade(twist=TWIST, offset=OFFSET, foil="0024"):
    airfoil = Airfoil.naca4(foil)
    stations = [
        Station(0.0, CHORD, airfoil, twist=twist, pitch_axis=PITCH, offset=offset),
        Station(4.0, CHORD, airfoil, twist=twist, pitch_axis=PITCH, offset=offset),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, web_positions=(0.2, 0.55), pitch_axis=PITCH)


def test_mid_chord_is_placed_by_pitch_axis_twist_and_offset_in_B():
    geo = _blade()
    p = chord_point(geo, 1.5)
    t = np.radians(geo._placement_twist(TWIST))
    x = np.cos(t) * (0.5 - PITCH) * CHORD + OFFSET[0]       # swapped order: x to TE
    y = -np.sin(t) * (0.5 - PITCH) * CHORD + OFFSET[1]      # y to suction
    assert p == pytest.approx([y, x, 1.5], abs=1e-12)        # B: X flap, Y edge, Z span


def test_chord_ends_are_a_chord_apart_along_the_kernel_chord_direction():
    geo = _blade()
    zs = np.array([0.5, 2.0, 3.5])
    le, te = chord_point(geo, zs, 0.0), chord_point(geo, zs, 1.0)
    assert le.shape == (3, 3)
    assert np.linalg.norm(te - le, axis=1) == pytest.approx(np.full(3, CHORD), abs=1e-12)
    expected = transform_vectors_swapped_to_B(chord_directions(geo, zs))
    assert (te - le) / CHORD == pytest.approx(expected, abs=1e-12)
    # The pitch axis (before the offset) is the fraction PITCH.
    pa = chord_point(geo, 2.0, PITCH)
    assert pa[:2] == pytest.approx([OFFSET[1], OFFSET[0]], abs=1e-12)


def test_oml_area_is_the_naca_thickness_integral_and_moves_with_the_section():
    t_c = 0.24
    plain = oml_area(_blade(twist=0.0, offset=(0.0, 0.0)), 2.0)
    # Area of a NACA 4-digit symmetric section: 0.685 t c^2 (thickness integral).
    assert plain.area == pytest.approx(0.685 * t_c * CHORD**2, rel=0.01)  # R2.2: 0.685 is three digits
    assert plain.centroid[0] == pytest.approx(0.0, abs=1e-9)          # on the chord line
    placed = oml_area(_blade(), 2.0)
    assert placed.area == pytest.approx(plain.area, rel=1e-9)
    # The centroid stays on the chord line and at the same chord fraction.
    le, te = chord_point(_blade(), 2.0, 0.0)[:2], chord_point(_blade(), 2.0, 1.0)[:2]
    u = (te - le) / CHORD
    c = np.asarray(placed.centroid) - le
    assert abs(u[0] * c[1] - u[1] * c[0]) < 1e-9
    le0 = chord_point(_blade(twist=0.0, offset=(0.0, 0.0)), 2.0, 0.0)[:2]
    assert float(u @ c) == pytest.approx(plain.centroid[1] - le0[1], abs=1e-9)
    assert 0.35 * CHORD < float(u @ c) < 0.5 * CHORD


def test_a_cambered_section_puts_the_area_centroid_on_the_suction_side():
    area = oml_area(_blade(twist=0.0, offset=(0.0, 0.0), foil="4412"), 2.0)
    assert area.centroid[0] > 0.0                                       # +X_B is suction
