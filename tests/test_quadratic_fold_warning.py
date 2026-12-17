"""A curved mesh that folds is never handed back silently (decision 0033, rule 7; plan F4)."""

import warnings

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


def test_a_pinched_flatback_warns_with_the_margin_and_strict_refuses():
    geo = _flatback_to_sharp(trailing_edge="pinch")  # the pinch folds the curved trailing-edge skin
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
