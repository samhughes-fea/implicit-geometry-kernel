"""SciPy is a runtime dependency: no code path changes what it builds without it (BG-102)."""

from __future__ import annotations

import sys
import tomllib
from pathlib import Path

import pytest

from implicit_geometry_kernel import Airfoil

ROOT = Path(__file__).resolve().parents[2]


def test_scipy_is_a_runtime_dependency():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    assert any(dep.split(">")[0].strip() == "scipy" for dep in project["dependencies"])


def test_an_aerofoil_without_scipy_raises_instead_of_falling_back(monkeypatch):
    """Without SciPy the surface used to be the polyline through the points."""
    monkeypatch.setitem(sys.modules, "scipy.interpolate", None)
    with pytest.raises(ImportError):
        Airfoil.naca4("2418", n=41)


def test_the_resampled_surface_is_the_spline_not_the_input_points():
    foil = Airfoil.naca4("2418", n=41)
    # the dense spline holds thousands of samples; the polyline fallback held the ~21 input points
    assert len(foil._upper) > 1000 and len(foil._lower) > 1000


def test_the_fills_take_the_qhull_engines():
    from implicit_geometry_kernel.mesh.fill import delaunay, polygon_voronoi

    assert not hasattr(delaunay, "_has_scipy")
    assert not hasattr(polygon_voronoi, "_has_scipy")
