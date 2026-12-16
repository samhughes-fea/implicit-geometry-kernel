"""GEOS precision model as a tolerance-set entry (decision 0048, plan row RB3)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.geos import Polygon, dumps, lib, loads
from implicit_geometry_kernel.provenance import collect_provenance
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES, Tolerances


@pytest.fixture
def grid():
    previous = lib.precision_grid()
    yield lib.set_precision_grid
    lib.set_precision_grid(previous)


def _coords(wkb: bytes) -> np.ndarray:
    return np.asarray(loads(wkb).exterior.coords, float)


def test_default_is_floating_and_recorded():
    assert DEFAULT_TOLERANCES.geos_grid == 0.0
    assert lib.precision_grid() == 0.0
    assert collect_provenance("test").tolerances["geos_grid"] == 0.0


def test_negative_grid_is_refused(grid):
    with pytest.raises(ValueError):
        Tolerances(geos_grid=-1e-6)
    with pytest.raises(ValueError):
        grid(-1e-6)
    with pytest.raises(ValueError):
        grid(float("nan"))


def test_overlay_and_offset_snap_to_the_grid_in_force(grid):
    a = dumps(Polygon([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]))
    b = dumps(Polygon([(0.3333333, 0.1234567), (2.0, 0.1234567), (2.0, 2.0), (0.3333333, 2.0)]))
    floating = _coords(lib.intersection(a, b))
    assert np.any(np.abs(floating * 1e3 - np.round(floating * 1e3)) > 1e-9)
    assert grid(1e-3) == 0.0
    for wkb in (lib.intersection(a, b), lib.difference(a, b), lib.unary_union([a, b]), lib.buffer(b, 0.0101)):
        xy = _coords(wkb)
        assert np.allclose(xy * 1e3, np.round(xy * 1e3), atol=1e-9)
    assert collect_provenance("test").tolerances["geos_grid"] == 1e-3
    grid(0.0)
    assert np.array_equal(_coords(lib.intersection(a, b)), floating)
