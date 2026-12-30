"""A curved mesh that folds is never handed back silently (decision 0033, rule 7; plan F4)."""

import warnings

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import FoldedElementsWarning, quadratic_shell_mesh
from implicit_geometry_kernel.mesh.shell import ShellMeshInvariantError, scaled_jacobians
from implicit_geometry_kernel.mesh.shell.partition_mesh import partition_mesh


def _flatback_to_sharp(**kw):
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("2430").with_te_thickness(0.07, spacing="cosine"), pitch_axis=0.5),
        Station(1.2, 2.4, Airfoil.naca4("2424").with_te_thickness(0.02, spacing="cosine"),
                pitch_axis=0.35, twist=8.0),
        Station(4.0, 1.0, Airfoil.naca4("2418"), pitch_axis=0.3),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.006, spar_cap_thickness=0.012, shear_web_thickness=0.005,
                         web_positions=(0.2, 0.5), pitch_axis=0.35, **kw)


def _without_the_bow_guard(monkeypatch):
    """Put back the free spline through a run's points and drop the curvature check (BG-308):
    its overshoot folded the pinched trailing-edge skin, which is how this guard was first seen
    to work. With both in place no mesh here folds, so the fold is forced to test the guard."""
    import implicit_geometry_kernel.blade.patch as patch
    import implicit_geometry_kernel.mesh.shell.quadratic as quadratic

    plain = patch.bowed_seconds
    monkeypatch.setattr(patch, "bowed_seconds", lambda t, y, bow: plain(t, y, float("inf")))
    monkeypatch.setattr(quadratic, "_hold_to_curvature", lambda *a, **k: None)


def test_a_pinched_flatback_warns_with_the_margin_and_strict_refuses(monkeypatch):
    _without_the_bow_guard(monkeypatch)
    geo = _flatback_to_sharp(trailing_edge="pinch")  # the free spline folds the curved trailing-edge skin
    mesh = partition_mesh(geo, h=0.4)
    with pytest.warns(FoldedElementsWarning) as record:
        curved = quadratic_shell_mesh(mesh, geo)
    warning = record[0].message
    scaled = scaled_jacobians(curved)
    assert warning.min_scaled_jacobian == pytest.approx(float(scaled.min()))
    assert warning.min_scaled_jacobian <= 0.0
    assert set(warning.elements) == {i for i, v in enumerate(scaled) if not v > 0.0}
    assert all("trailing_edge" in mesh.partition[i] for i in warning.elements)
    assert "medial" in str(warning)
    with pytest.raises(ShellMeshInvariantError):
        quadratic_shell_mesh(mesh, geo, strict=True)


def test_the_medial_trailing_edge_meshes_curved_without_a_warning():
    geo = _flatback_to_sharp(trailing_edge="medial")
    mesh = partition_mesh(geo, h=0.4)
    with warnings.catch_warnings():
        warnings.simplefilter("error", FoldedElementsWarning)
        curved = quadratic_shell_mesh(mesh, geo)
    assert float(scaled_jacobians(curved).min()) > 0.0


def test_the_pinched_flatback_no_longer_folds():
    """BG-308: with the bow guard and the curvature check the same mesh does not fold.

    Without them 13 of its 813 curved elements fold (0.9.18 at least, until this fix), all on the trailing edge."""
    geo = _flatback_to_sharp(trailing_edge="pinch")
    mesh = partition_mesh(geo, h=0.4)
    with warnings.catch_warnings():
        warnings.simplefilter("error", FoldedElementsWarning)
        curved = quadratic_shell_mesh(mesh, geo)
    folded = int(np.sum(~(scaled_jacobians(curved) > 0.0)))
    assert folded == 0, f"{folded} curved elements fold"
