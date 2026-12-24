"""The integration.area package keeps the public names of its split modules."""

from pathlib import Path

import importlib

import implicit_geometry_kernel.integration as integration

PKG = "implicit_geometry_kernel.integration."


def test_the_area_door_keeps_the_names_of_the_quadtree_modules():
    qt = importlib.import_module(PKG + "area")
    for sub in ("tree", "soa", "marching"):
        mod = importlib.import_module(PKG + "area." + sub)
        names = [n for n in vars(mod) if not n.startswith("_") and getattr(getattr(mod, n), "__module__", None) == mod.__name__]
        for name in names:
            assert getattr(qt, name) is getattr(mod, name), name
            assert name in qt.__all__, name


def test_the_quadtree_directory_is_folded_into_area():
    root = Path(integration.__file__).resolve().parent
    assert not list((root / "quadtree").glob("*.py"))


def test_quadrature_alias_removed():
    root = Path(integration.__file__).resolve().parent
    assert not (root / "quadrature.py").exists()
