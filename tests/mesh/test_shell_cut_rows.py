"""A row at the end of a span window stands on a section cut (BG-245).

A section is cut at ``z`` rounded to nine decimals. A wall that steps at a ply's
end must be the thinner wall in the bay outboard of the end's row, whichever
way the end rounds.
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import BladeGeometry, Station
from implicit_geometry_kernel.blade.airfoil import Airfoil
from implicit_geometry_kernel.mesh import assign_layer_extents, shell_mesh
from implicit_geometry_kernel.mesh.shell.stations import _cut_row
from implicit_geometry_kernel.structure import LayerExtent

H = 0.05
PLY = 0.001


def _blade(end: float) -> BladeGeometry:
    foil = Airfoil.naca4("2424", n=35)
    return BladeGeometry([Station(z, 0.3, foil, pitch_axis=0.3) for z in (0.0, 0.5, 1.0)], "0A-LC-0R",
                         skin_thickness=lambda z: 2.0 * PLY if z < end else PLY,
                         pitch_axis=0.3, trailing_edge="pinch")


def _plies(geo, end: float) -> tuple[LayerExtent, ...]:
    plain = shell_mesh(geo, h=H)
    hosts = sorted({p for p, s in zip(plain.partition, plain.surface) if s == "skin"})
    return tuple(LayerExtent(f"{name}_{i}", host, (0.0, 1.0), PLY, z_range=window, position=float(j),
                             layer=name, mesh_lines="all")
                 for i, host in enumerate(hosts)
                 for j, (name, window) in enumerate((("full", (0.0, 1.0)), ("dropped", (0.0, end)))))


@pytest.mark.parametrize("z", [0.5000000003, 0.5000000007, 0.4300000003, 0.5000000013, 0.43])
def test_the_wall_and_the_plies_agree_outboard_of_an_end_that_rounds_either_way(z):
    geo = _blade(z)
    plies = _plies(geo, z)
    mesh = shell_mesh(geo, h=H, sub_partitions=plies, strict=True)
    layers = assign_layer_extents(mesh, geo, plies)
    skin = [i for i, s in enumerate(mesh.surface) if s == "skin" and layers.covered[i]]
    assert skin
    stacked = np.array([sum(layers.layer_thicknesses[i]) for i in skin])
    assert np.array_equal(np.round(stacked, 12), np.round(np.asarray(mesh.thickness, float)[skin], 12))
    row = min(mesh.stations, key=lambda r: abs(r - z))
    assert 0.0 <= row - z < 1e-9
    nodes = np.asarray(mesh.nodes, float)
    outboard = [i for i in skin if nodes[list(mesh.elements[i]), 2].min() >= row]
    assert outboard and np.all(np.asarray(mesh.thickness, float)[outboard] == PLY)


def test_a_row_stands_on_the_cut_at_or_outboard_of_an_end():
    assert _cut_row(0.5) == 0.5
    assert _cut_row(0.5000000003) == 0.500000001
    assert _cut_row(0.5000000007) == 0.500000001
    assert _cut_row(0.123456789) == 0.123456789


def test_a_window_that_starts_at_a_root_a_rounding_error_from_zero_builds():
    # BG-242: an end at the root or the tip has no section beyond it, and the blade's own
    # thickness may be defined from the root on only.
    root = 5.551115123125783e-17
    foil = Airfoil.naca4("2424", n=35)
    geo = BladeGeometry([Station(z, 0.3, foil, pitch_axis=0.3) for z in (root, 0.5, 1.0)], "0A-LC-0R",
                        skin_thickness=lambda z: 0.0 if z < root else 2.0 * PLY if z < 0.43 else PLY,
                        pitch_axis=0.3, trailing_edge="pinch")
    plain = shell_mesh(geo, h=H)
    hosts = sorted({p for p, s in zip(plain.partition, plain.surface) if s == "skin"})
    plies = tuple(LayerExtent(f"{name}_{i}", host, (0.0, 1.0), PLY, z_range=window, position=float(j), layer=name)
                  for i, host in enumerate(hosts)
                  for j, (name, window) in enumerate((("full", (root, 1.0)), ("dropped", (root, 0.43)))))
    mesh = shell_mesh(geo, h=H, sub_partitions=plies, strict=True)
    layers = assign_layer_extents(mesh, geo, plies)
    skin = [i for i, s in enumerate(mesh.surface) if s == "skin" and layers.covered[i]]
    stacked = np.array([sum(layers.layer_thicknesses[i]) for i in skin])
    assert np.array_equal(np.round(stacked, 12), np.round(np.asarray(mesh.thickness, float)[skin], 12))
