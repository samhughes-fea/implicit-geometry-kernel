"""A blunt face too low for a closing wall does not shorten the skins' elements (BG-318, R9 Section 3.3)."""
from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.topology.sizing import graded_edge
from implicit_geometry_kernel.mesh import column_shell_mesh


def _blade(trailing_edge="medial"):
    """A blunt made-up blade 0.3 m long, whose closing wall stops at about 0.17 m of span."""
    foil = Airfoil.naca4("2436", closed_te=False)
    return BladeGeometry([Station(z, c, foil, pitch_axis=0.3) for z, c in ((0.0, 0.2), (0.15, 0.15), (0.3, 0.1))],
                         "0A-LC-0R", 0.001, pitch_axis=0.3, n_airfoil_points=35,
                         trailing_edge=trailing_edge, trailing_edge_ply_thickness=0.00025)


@pytest.mark.parametrize("h", [0.02, 0.01])
def test_the_skins_keep_their_columns_where_the_closing_wall_stops(h):
    """Numerics: no skin quad is more than 30 degrees off square; the worst was 73 and 67."""
    mesh = column_shell_mesh(_blade(), h=h, zs=np.linspace(0.0, 0.3, 19 if h == 0.02 else 31), counts="span")
    quality = mesh.element_quality
    skin = [i for i, e in enumerate(mesh.elements) if len(e) == 4 and mesh.surface[i] == "skin"]
    off = np.maximum(np.asarray(quality["angle_max"])[skin] - 90.0, 90.0 - np.asarray(quality["angle_min"])[skin])
    assert off.max() < 30.0


def _line(face, turn=70.0, flip=False):
    """A straight run 0.1 m long with an end piece ``face`` metres long, ``turn`` degrees off it."""
    x = np.linspace(0.0, 0.1, 21)
    end = [0.1 + face * np.cos(np.radians(turn)), face * np.sin(np.radians(turn))]
    pts = np.vstack([np.column_stack([x, 0.0 * x]), end])
    return pts[::-1] if flip else pts


@pytest.mark.parametrize("flip", [False, True])
def test_an_end_piece_past_a_corner_is_no_curvature_up_to_its_limit(flip):
    """Equations: a straight run keeps the edge asked for, at either end, and a longer piece is measured as before."""
    short, long = _line(0.0002, flip=flip), _line(0.0006, flip=flip)
    assert np.array_equal(graded_edge(short, 0.02, 0.15, 0.0005), np.full(len(short), 0.02))
    assert graded_edge(short, 0.02, 0.15).min() < 0.003
    assert np.array_equal(graded_edge(long, 0.02, 0.15, 0.0005), graded_edge(long, 0.02, 0.15))


def test_a_curve_that_ends_smoothly_is_measured_to_its_end():
    """Equations: a nose of radius 10 mm sampled every 0.1 mm has no corner, so the limit changes nothing."""
    a = np.linspace(0.0, 1.5, 151)
    nose = 0.01 * np.column_stack([np.sin(a), 1.0 - np.cos(a)])
    assert np.array_equal(graded_edge(nose, 0.02, 0.15, 0.0005), graded_edge(nose, 0.02, 0.15))
