"""``pitch_axis`` is the one name for the pitch axis; the older names warn until 0.9.9 (NAMING.md)."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from implicit_geometry_kernel import frames
from implicit_geometry_kernel.blade.loft.section_callable import SectionSample
from implicit_geometry_kernel.frames import (
    PITCH_AXIS_DEFAULT,
    naca_to_twisted_pitch_axis_blade_frame,
    naca_to_zero_twist_pitch_axis_station_frame,
    twisted_pitch_axis_blade_frame_to_naca,
    zero_twist_pitch_axis_station_frame_to_naca,
)
from implicit_geometry_kernel.section.spec.section_spec import Gauges, SectionSpec

PTS = np.array([[0.0, 0.0], [0.5, 0.05], [1.0, 0.0]])


def _spec(**kw) -> SectionSpec:
    return SectionSpec(layout="0A-LC-0R", airfoil="naca0012", twist_rad=0.0, gauges=Gauges(0.003, 0.003, 0.01, 0.002), **kw)


def _sample(**kw) -> SectionSample:
    x = np.linspace(0.0, 1.0, 3)
    return SectionSample(z=1.0, chord=1.0, twist=0.0, offset=(0.0, 0.0), x=x, upper=x * 0, lower=x * 0, **kw)


def test_default_constant_is_renamed() -> None:
    with pytest.warns(DeprecationWarning, match="PITCH_AXIS_DEFAULT"):
        old = frames.PIVOT_FRACTION_DEFAULT
    assert old == PITCH_AXIS_DEFAULT
    with pytest.warns(DeprecationWarning, match="0.9.9"):
        from implicit_geometry_kernel.frames.geometry import PIVOT_FRACTION_DEFAULT  # noqa: F401
    with pytest.raises(AttributeError):
        frames.NOT_A_NAME  # noqa: B018


@pytest.mark.parametrize(
    "transform",
    [naca_to_zero_twist_pitch_axis_station_frame, zero_twist_pitch_axis_station_frame_to_naca],
)
def test_station_transforms_take_pitch_axis(transform) -> None:
    new = transform(PTS, 2.0, pitch_axis=0.25)
    assert not np.allclose(new, transform(PTS, 2.0))
    np.testing.assert_allclose(new, transform(PTS, 2.0, 0.25))
    with pytest.warns(DeprecationWarning, match="pitch_axis"):
        old = transform(PTS, 2.0, pivot_fraction=0.25)
    np.testing.assert_allclose(old, new)
    with pytest.raises(TypeError, match="not both"):
        transform(PTS, 2.0, pitch_axis=0.25, pivot_fraction=0.25)


@pytest.mark.parametrize(
    "transform",
    [naca_to_twisted_pitch_axis_blade_frame, twisted_pitch_axis_blade_frame_to_naca],
)
def test_blade_transforms_take_pitch_axis(transform) -> None:
    new = transform(PTS, 0.1, 2.0, pitch_axis=0.25)
    with pytest.warns(DeprecationWarning, match="pitch_axis"):
        old = transform(PTS, 0.1, 2.0, pivot_fraction=0.25)
    np.testing.assert_allclose(old, new)


def test_section_spec_field_is_pitch_axis() -> None:
    assert "pitch_axis" in {f.name for f in dataclasses.fields(SectionSpec)}
    spec = _spec(pitch_axis=0.3)
    assert spec.pitch_axis == 0.3
    with pytest.warns(DeprecationWarning, match="SectionSpec.pivot_fraction"):
        assert spec.pivot_fraction == 0.3
    with pytest.warns(DeprecationWarning, match="SectionSpec"):
        old = _spec(pivot_fraction=0.3)
    assert old == spec
    with pytest.raises(TypeError, match="not both"):
        _spec(pitch_axis=0.3, pivot_fraction=0.3)
    with pytest.raises(ValueError, match="pitch_axis"):
        _spec(pitch_axis=1.5)
    assert dataclasses.replace(spec, pitch_axis=0.4).pitch_axis == 0.4


def test_section_spec_from_kwargs_takes_pitch_axis() -> None:
    kw = dict(skin_thickness=0.003, spar_cap_thickness=0.01, shear_web_thickness=0.002)
    assert SectionSpec.from_kwargs("0A-LC-0R", "naca0012", pitch_axis=0.3, **kw).pitch_axis == 0.3
    with pytest.warns(DeprecationWarning, match="from_kwargs"):
        assert SectionSpec.from_kwargs("0A-LC-0R", "naca0012", pivot_fraction=0.3, **kw).pitch_axis == 0.3


def test_section_sample_field_is_pitch_axis() -> None:
    sample = _sample(pitch_axis=0.35)
    with pytest.warns(DeprecationWarning, match="SectionSample.pivot_fraction"):
        assert sample.pivot_fraction == 0.35
    with pytest.warns(DeprecationWarning, match="SectionSample"):
        assert _sample(pivot_fraction=0.35).pitch_axis == 0.35


def test_section_mapping_key_pivot_fraction_warns() -> None:
    from implicit_geometry_kernel.blade.loft.section_callable import _as_sample, cosine_x

    shape = (np.linspace(0, 1, 5), np.full(5, 0.05), np.full(5, -0.05))
    x = cosine_x(5)
    new = _as_sample({"chord": 1.0, "pitch_axis": 0.3, "airfoil": shape}, 1.0, x)
    assert new.pitch_axis == 0.3
    with pytest.warns(DeprecationWarning, match="pitch_axis"):
        old = _as_sample({"chord": 1.0, "pivot_fraction": 0.3, "airfoil": shape}, 1.0, x)
    assert old.pitch_axis == 0.3


def test_multicell_section_renamed_argument() -> None:
    import inspect

    from implicit_geometry_kernel.section.assembly.multicell import MultiCellSection

    params = inspect.signature(MultiCellSection.__init__).parameters
    assert "pitch_axis" in params
    assert params["pitch_fraction_of_chord_from_le"].default is None


def test_midline_and_plot_helpers_take_pitch_axis() -> None:
    import inspect

    from implicit_geometry_kernel.plotting.plot_section_axes import rotated_naca_grid_to_section_plot_axes
    from implicit_geometry_kernel.section.midlines.export import build_shell_midline_strips, build_solid_cap_strips

    for fn in (build_shell_midline_strips, build_solid_cap_strips, rotated_naca_grid_to_section_plot_axes):
        assert "pitch_axis" in inspect.signature(fn).parameters
    X, Y = np.meshgrid(np.linspace(0, 1, 3), np.linspace(-0.1, 0.1, 3))
    new = rotated_naca_grid_to_section_plot_axes(X, Y, chord_m=1.0, pitch_axis=0.25)
    with pytest.warns(DeprecationWarning, match="rotated_naca_grid_to_section_plot_axes"):
        old = rotated_naca_grid_to_section_plot_axes(X, Y, chord_m=1.0, pivot_fraction=0.25)
    for a, b in zip(new, old):
        np.testing.assert_allclose(a, b)
