"""The 0.9.2 flat ``mesh.*`` module paths, deprecated in 0.9.5, are gone from 0.9.6."""

from __future__ import annotations

import importlib

import pytest

import implicit_geometry_kernel.mesh as mesh

FLAT = ("shell_mesh", "vtk", "polygon", "polygon_voronoi", "delaunay", "_flat")


@pytest.mark.parametrize("old", FLAT)
def test_a_flat_module_path_no_longer_imports(old):
    with pytest.raises(ModuleNotFoundError):
        importlib.import_module(f"implicit_geometry_kernel.mesh.{old}")


def test_the_shell_mesh_function_stays_on_the_package():
    assert callable(mesh.shell_mesh)
    assert mesh.shell_mesh is importlib.import_module("implicit_geometry_kernel.mesh.shell").shell_mesh
