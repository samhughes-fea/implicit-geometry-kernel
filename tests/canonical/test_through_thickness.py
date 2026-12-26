"""Closure checks for position through the wall (decision 0036, issue #282).

A point of a wall is ``X(s, t, n) = X(s, t) + n N(s, t)`` with ``n`` along the shell
normal from the node surface (the skin or web mid-surface). Each layer is an interval
of ``n``; the stack is their union, and every reported offset is derived from it:

- a skin element's stack ends at the outer mould line, ``n = +thickness / 2``, so its
  mid-plane is ``eccentricity = (T - thickness) / 2`` inside the node surface for a
  stack of total ``T``;
- a web's stack is centred on the web mid-surface, ``eccentricity = 0``, ``T = thickness``;
- a cut's offset region and its run report the same number as the mesh at that station.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import point_layers
from implicit_geometry_kernel.blade.cut_layers import _cut_layer_assignment as cut_layer_assignment
from implicit_geometry_kernel.blade.cut_layers import _project_t
from implicit_geometry_kernel.mesh import apply_layer_extents, layer_intervals, shell_mesh
from implicit_geometry_kernel.structure import LayerExtent

HOST = "spar_cap_suction_surface"


@pytest.fixture(scope="module")
def geo():
    stations = [
        Station(0.0, 1.0, Airfoil.naca4("2424"), twist=0.0, pitch_axis=0.3),
        Station(5.0, 0.6, Airfoil.naca4("2418"), twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02, shear_web_thickness=0.004,
                         pitch_axis=0.3, trailing_edge="pinch")


def _staggered(n=4):
    return [LayerExtent(f"uc{k}", HOST, (0.05 * k, 1.0 - 0.05 * k), 0.002, (0.0, 4.0 - 0.7 * k), position=k)
            for k in range(n)]


@pytest.fixture(scope="module")
def meshes(geo):
    ex = _staggered()
    mesh = shell_mesh(geo, h=0.3, method="partition", sub_partitions=ex)
    return mesh, apply_layer_extents(mesh, geo, ex)


def _intervals(mesh, i):
    """The layers of element ``i`` as ``n`` intervals, innermost first, from the derived offsets."""
    t = float(mesh.thickness[i])
    e = float(mesh.eccentricity[i])
    stack = np.asarray(mesh.layer_thicknesses[i], float)
    total = float(stack.sum())
    inner = -e - total / 2.0  # stack mid-plane at n = -e
    edges = inner + np.concatenate([[0.0], np.cumsum(stack)])
    return edges, t, total


@pytest.mark.parametrize("which", [0, 1], ids=["mesh", "with layer extents"])
def test_layers_tile_the_wall_and_the_offset_is_derived_from_them(meshes, which):
    mesh = meshes[which]
    assert len(mesh.layers) == len(mesh.elements)
    for i, surface in enumerate(mesh.surface):
        if surface not in ("skin", "web"):
            continue
        edges, t, total = _intervals(mesh, i)
        assert len(mesh.layers[i]) == len(mesh.layer_thicknesses[i]) >= 1
        assert np.all(np.diff(edges) > 0.0)  # no empty layer; the intervals tile [edges[0], edges[-1]]
        if surface == "skin":
            assert edges[-1] == pytest.approx(t / 2.0, abs=1e-12)  # outer face on the mould line
            assert mesh.eccentricity[i] == pytest.approx((total - t) / 2.0, abs=1e-12)
        else:
            assert mesh.eccentricity[i] == 0.0
            assert total == pytest.approx(t, abs=1e-12)


@pytest.mark.parametrize("z", [0.5, 2.0, 4.5])
def test_cut_offsets_are_the_same_derived_number(geo, z):
    graph = geo.section_at(z).shell_graph()
    regions = {r.name: r for r in graph.offset_regions()}
    for run in graph.loop:
        if run.kind != "cap":
            assert run.eccentricity_m == 0.0
            continue
        region = regions[run.name]
        skin = region.layer_thicknesses_m[-1]  # the skin, outermost
        total = sum(region.layer_thicknesses_m)
        assert region.eccentricity_m == pytest.approx((total - skin) / 2.0, abs=1e-12)
        assert run.eccentricity_m == pytest.approx(region.eccentricity_m, abs=1e-12)
        assert tuple(run.layers) == tuple(region.layers)


def test_the_mesh_and_the_cut_agree_at_a_station(geo, meshes):
    mesh = meshes[0]
    nodes = np.asarray(mesh.nodes)
    z = float(sorted(mesh.stations)[len(mesh.stations) // 2])
    graph = geo.section_at(z).shell_graph()
    by_run = {r.name: r for r in graph.loop}
    seen = 0
    for i, el in enumerate(mesh.elements):
        if mesh.surface[i] != "skin" or mesh.partition[i] not in by_run:
            continue
        zs = nodes[list(el), 2]
        if not np.any(np.abs(zs - z) < 1e-9):
            continue  # only elements with a node on this station
        run = by_run[mesh.partition[i]]
        total = sum(run.layer_thicknesses_m) if run.layer_thicknesses_m else run.thickness
        assert mesh.eccentricity[i] == pytest.approx(run.eccentricity_m, abs=1e-12)
        assert sum(mesh.layer_thicknesses[i]) == pytest.approx(total, abs=1e-12)
        seen += 1
    assert seen


@pytest.mark.parametrize("which", [0, 1], ids=["mesh", "with layer extents"])
def test_layer_intervals_are_the_stack_in_n(meshes, which):
    mesh = meshes[which]
    intervals = layer_intervals(mesh)
    assert len(intervals) == len(mesh.elements)
    for i, iv in enumerate(intervals):
        edges, t, total = _intervals(mesh, i)
        assert iv.shape == (len(mesh.layers[i]), 2)
        assert iv[:, 0] == pytest.approx(edges[:-1], abs=1e-15)
        assert iv[:, 1] == pytest.approx(edges[1:], abs=1e-15)
        assert iv[1:, 0] == pytest.approx(iv[:-1, 1], abs=1e-15)  # they tile
        assert 0.5 * (iv[0, 0] + iv[-1, 1]) == pytest.approx(-mesh.eccentricity[i], abs=1e-15)


def test_the_cut_and_the_mesh_give_the_same_intervals(geo):
    from implicit_geometry_kernel.mesh import assign_layer_extents

    ex = _staggered()
    bare = shell_mesh(geo, h=0.3, method="partition", sub_partitions=ex)
    mesh = apply_layer_extents(bare, geo, ex)
    # An element a ply's edge crosses (the edge stands on a line close to it, R9.36) has part
    # of that ply; the cut's segment, cut at the edge itself, has all of it or none.
    whole = [min(shares, default=1.0) == 1.0 for shares in assign_layer_extents(bare, geo, ex).layer_shares]
    nodes = np.asarray(mesh.nodes)
    z = 1.0
    cut = geo.section_at(z)
    a = cut_layer_assignment(cut, geo, ex)
    seg_iv = a.intervals(cut)
    mesh_iv = layer_intervals(mesh)
    seen = 0
    for k in np.flatnonzero(a.covered):
        host = a.hosts[k]
        for i, el in enumerate(mesh.elements):
            zs = nodes[list(el), 2]
            if mesh.partition[i] != host or not (zs.min() - 1e-9 <= z <= zs.max() + 1e-9):
                continue
            if tuple(mesh.layers[i]) != tuple(a.layers[k]) or a.straddles[k] or not whole[i]:
                continue
            assert seg_iv[k] == pytest.approx(mesh_iv[i], abs=1e-12)
            seen += 1
            break
    assert seen
    for k in np.flatnonzero(~a.covered):
        assert seg_iv[k].shape == (0, 2)
    for iv in seg_iv:
        if len(iv):
            assert iv[1:, 0] == pytest.approx(iv[:-1, 1], abs=1e-15)


@pytest.mark.parametrize("z", [0.5, 2.0, 3.5])
def test_the_point_report_equals_the_segment_report_where_the_layers_are_uniform(geo, z):
    ex, cut = _staggered(), geo.section_at(z)
    seg = cut_layer_assignment(cut, geo, ex)
    seg_iv = seg.intervals(cut)
    graph = geo.section_at(z).shell_graph()
    runs = {r.name: np.asarray(r.points, float) for r in (*graph.loop, *graph.webs)}
    P = np.asarray(cut.mid_surface().points, float)[:, :2]
    seen = 0
    for i, s in enumerate(cut.mid_surface().segments):
        if not seg.covered[i] or any(abs(sh - 1.0) > 1e-12 for sh in seg.layer_shares[i]):
            continue  # a layer reaches part of this segment only: not uniform along it
        ta, _ = _project_t(runs[seg.hosts[i]], P[s.start])
        tb, _ = _project_t(runs[seg.hosts[i]], P[s.end])
        rep = point_layers(cut, geo, ex, seg.hosts[i], [0.5 * (ta + tb)])
        assert rep.layers[0] == seg.layers[i]
        assert rep.layer_thicknesses[0] == pytest.approx(seg.layer_thicknesses[i], abs=1e-15)
        assert rep.intervals[0] == pytest.approx(seg_iv[i], abs=1e-15)
        seen += 1
    assert seen


def test_the_point_report_follows_a_ply_edge_inside_a_wall(geo):
    ex, z = _staggered(), 1.0
    rep = point_layers(geo.section_at(z), geo, ex, HOST, [0.02, 0.07, 0.5])
    assert len(rep.layers[0]) < len(rep.layers[1]) < len(rep.layers[2])
    for iv in rep.intervals:
        assert iv[1:, 0] == pytest.approx(iv[:-1, 1], abs=1e-15)  # they tile
