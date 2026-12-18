"""Section D renames of the public API review (plan AF3): the new name is the old object."""

import importlib

import pytest

RENAMES = [
    ("frames", "naca_to_twisted_pitch_axis_blade_frame", "chord_to_blade"),
    ("frames", "naca_to_zero_twist_pitch_axis_station_frame", "naca_to_S"),
    ("frames", "rotate_twisted_pitch_axis_blade_frame_to_zero_twist_pitch_axis_station_frame", "rotate_B_to_S"),
    ("frames", "rotate_zero_twist_pitch_axis_station_frame_to_twisted_pitch_axis_blade_frame", "rotate_S_to_B"),
    ("frames", "rotate_zero_twist_pitch_axis_station_frame_to_twisted_pitch_axis_blade_frame_swapped_order", "rotate_S_to_B_swapped_order"),
    ("frames", "twisted_pitch_axis_blade_frame_to_naca", "blade_to_chord"),
    ("frames", "zero_twist_pitch_axis_station_frame_to_naca", "S_to_naca"),
    ("frames", "rR_from_zL_scalars", "r_over_R_from_z_over_L"),
    ("integration", "QuadTreeSpec", "QuadtreeSpec"),
    ("mesh", "probe", "probe_mesh"),
    ("blade", "KINDS", "CURVATURE_KINDS"),
    ("blade", "FOOT_KINDS", "FOOT_BAND_KINDS"),
]


@pytest.mark.parametrize(("package", "old", "new"), RENAMES)
def test_old_name_warns_and_is_the_new_object(package, old, new):
    module = importlib.import_module(f"implicit_geometry_kernel.{package}")
    with pytest.deprecated_call(match="0.9.17"):
        value = getattr(module, old)
    assert value is getattr(module, new)
    assert new in module.__all__ and old not in module.__all__


@pytest.mark.parametrize("letter", ["S", "S'", "B"])
def test_frame_id_constants_are_the_letter_table(letter):
    frames = importlib.import_module("implicit_geometry_kernel.frames")
    old = {"S": "ZERO_TWIST_PITCH_AXIS_STATION_FRAME", "S'": "ZERO_TWIST_CENTROID_AXIS_STATION_FRAME", "B": "TWISTED_PITCH_AXIS_BLADE_FRAME"}[letter]
    with pytest.deprecated_call():
        assert getattr(frames, old) == frames.FRAME_ID_BY_LETTER[letter]


def test_windio_layer_extents_folds_into_layer_extents_from_windio():
    blade = importlib.import_module("implicit_geometry_kernel.blade")
    with pytest.deprecated_call(match="layer_extents_from_windio"):
        blade.windio_layer_extents  # noqa: B018
