"""Gmsh benchmark on the partition mesher's own partitions (plan L9, decision 0019)."""

import importlib.util
from collections import Counter

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh.gmsh import mesh_partitions, station_rows
from implicit_geometry_kernel.mesh.shell import check_shell_mesh, partition_mesh, shell_mesh

needs_gmsh = pytest.mark.skipif(importlib.util.find_spec("gmsh") is None, reason="gmsh not installed")


@pytest.fixture(scope="module")
def geo():
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(3.0, 0.7, foil, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-1R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.fixture(scope="module")
def native(geo):
    return partition_mesh(geo, h=0.25)


#: Rules of the native mesher's own rows (decisions 0030 and 0052). Gmsh lays out its own rows inside a
#: partition (decision 0019), so a bond row of its own need not meet a skin node and a triangle may stand anywhere
NATIVE_ROWS = ("skin triangles outside the trailing-edge closure", "trailing-edge bond rows without a skin node")


def _bond_junction(mesh):
    """The length along which the trailing-edge bond is on the skin, each of its edges on two skin elements."""
    sides = {s: Counter(frozenset(p) for e, t in zip(mesh.elements, mesh.surface) if t == s
                        for p in zip(e, (*e[1:], e[0]))) for s in ("skin", "trailing_edge_bond")}
    skin_nodes = {k for side in sides["skin"] for k in side}
    on_skin = [side for side in sides["trailing_edge_bond"] if side <= skin_nodes]
    assert on_skin and all(sides["skin"][side] == 2 for side in on_skin)
    xyz = np.asarray(mesh.nodes, float)
    return sum(float(np.linalg.norm(np.subtract(*xyz[list(side)]))) for side in on_skin)


def _check_against_native(mesh, native):
    assert [m for m in check_shell_mesh(mesh) if not m.startswith(NATIVE_ROWS)] == []
    # what the rule on the bond's rows is for: the bond joins the skin along its whole length. Both junctions
    # run through the same points of the skeleton, straight between them
    assert _bond_junction(mesh) == pytest.approx(_bond_junction(native), rel=1e-6)


def test_station_rows_close_the_ring_and_match_the_skeleton(native):
    rows = station_rows(native)
    n_st = len(native.stations)
    lines = {line.key: line for line in native.skeleton}
    counts = set()
    for j in range(n_st):
        ring = rows[("loop", j)]
        counts.add(len(ring))
        assert ring[0][0] == lines[("ring_start",)].node[j]
        assert ring[-1][-1] == ring[0][0]  # the pieces go once round the ring
        for a, b in zip(ring, ring[1:]):
            assert a[-1] == b[0]
        marks = {p[0] for p in ring}
        for key in (("junction", w, e) for w in ("shear_web_0", "shear_web_1") for e in (0, 1)):
            assert lines[key].node[j] in marks
        for w in ("shear_web_0", "shear_web_1"):
            web = rows[(w, j)]
            assert web[0][0] == lines[("junction", w, 0)].node[j]
            assert web[-1][-1] == lines[("junction", w, 1)].node[j]
    assert len(counts) == 1  # persistent lines: the same pieces at every station


def test_station_rows_need_a_skeleton(geo):
    from dataclasses import replace

    bare = replace(shell_mesh(geo, h=0.25), skeleton=())
    with pytest.raises(ValueError, match="skeleton"):
        station_rows(bare)


@needs_gmsh
def test_gmsh_meshes_the_same_partitions(geo, native):
    mesh = mesh_partitions(geo, h=0.25, native=native)
    _check_against_native(mesh, native)
    assert mesh.provenance()["mesher"] == "gmsh"
    assert set(mesh.constructor) == {"gmsh"}
    assert len(mesh.element_quality) == len(mesh.elements)
    assert set(mesh.surface) == set(native.surface)
    assert set(mesh.partition) <= set(native.partition)
    skin = [i for i, s in enumerate(mesh.surface) if s == "skin"]
    assert sum(len(mesh.elements[i]) == 4 for i in skin) > 0.8 * len(skin)
    # Skeleton points at the rib and the span ends are geometry points, so Gmsh
    # puts a node on each of them: junctions are shared exactly as natively.
    rib_j = {int(native.bay[i]) for i, s in enumerate(native.surface) if s == "rib"}
    ends = {0, len(native.stations) - 1} | rib_j
    g = np.asarray(mesh.nodes)
    for line in native.skeleton:
        for j in ends:
            n = line.node[j]
            if n >= 0:
                assert np.min(np.linalg.norm(g - native.nodes[n], axis=1)) < 1e-9


@needs_gmsh
def test_gmsh_per_bay_keeps_the_native_stations(geo, native):
    mesh = mesh_partitions(geo, h=0.25, native=native, per_bay=True)
    _check_against_native(mesh, native)
    z = np.asarray(mesh.nodes)[:, 2]
    for zs in native.stations:
        assert np.any(np.abs(z - zs) < 1e-9)
