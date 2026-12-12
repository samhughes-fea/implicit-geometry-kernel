"""Closure checks for position around the wall (decision 0037, issue #282).

The canonical coordinate around a section is the arc length ``a`` in metres along the
skin loop's mid-line at one station. Partitions are intervals of ``a`` that tile the
loop; a partition's normalised ``t`` and a band's metric ``Inset`` are both derived
from it, through the partition's width.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import host_width, resolve_insets
from implicit_geometry_kernel.structure import Inset, LayerExtent

HOST = "spar_cap_suction_surface"
ZS = (0.5, 2.0, 4.5)


@pytest.fixture(scope="module")
def geo():
    stations = [
        Station(0.0, 1.0, Airfoil.naca4("2424"), twist=0.0, pitch_axis=0.3),
        Station(5.0, 0.6, Airfoil.naca4("2418"), twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02, shear_web_thickness=0.004,
                         pitch_axis=0.3, trailing_edge="pinch")


def _length(points):
    p = np.asarray(points, float)[:, :2]
    return float(np.sum(np.linalg.norm(np.diff(p, axis=0), axis=1)))


@pytest.mark.parametrize("z", ZS)
def test_loop_partitions_tile_the_loop(geo, z):
    cut = geo.section_at(z)
    loop = cut.shell_graph().loop
    n = len(loop)
    scale = max(float(np.max(np.abs(np.asarray(r.points)[:, :2]))) for r in loop)
    for i, run in enumerate(loop):
        nxt = loop[(i + 1) % n]
        # each run starts where the next one in the loop ends: no gap, no overlap
        assert np.asarray(run.points)[0, :2] == pytest.approx(np.asarray(nxt.points)[-1, :2], abs=1e-12 * scale)
    mid = cut.mid_surface()
    skin = sum(float(length) for seg, length in zip(mid.segments, mid.length) if seg.kind == "skin")
    assert sum(_length(r.points) for r in loop) == pytest.approx(skin, rel=1e-12)


@pytest.mark.parametrize("z", ZS)
def test_host_width_is_the_partition_interval(geo, z):
    for run in geo.section_at(z).shell_graph().loop:
        assert float(host_width(geo, run.name, z)) == pytest.approx(_length(run.points), rel=1e-12)


@pytest.mark.parametrize("metres", [0.01, 0.05])
def test_a_metric_edge_round_trips_through_t_at_every_station(geo, metres):
    band = LayerExtent("ply", HOST, (Inset("start", metres), Inset("end", metres)), 0.001)
    (resolved,) = resolve_insets([band], geo, ZS)
    t0, t1 = resolved.t_range
    for z in ZS:
        width = float(host_width(geo, HOST, z))
        assert float(t0(z)) * width == pytest.approx(metres, rel=1e-12)
        assert (1.0 - float(t1(z))) * width == pytest.approx(metres, rel=1e-12)


@pytest.mark.parametrize("z", ZS)
def test_arc_intervals_tile_the_loop_in_point_order(geo, z):
    graph = geo.section_at(z).shell_graph()
    iv = graph.arc_intervals()
    loop = sorted(graph.loop, key=lambda r: iv[r.name][0])
    assert iv[loop[0].name][0] == 0.0
    scale = max(float(np.max(np.abs(np.asarray(r.points)[:, :2]))) for r in loop)
    for run, nxt in zip(loop, loop[1:]):
        assert iv[nxt.name][0] == pytest.approx(iv[run.name][1], abs=1e-15)  # no gap, no overlap
        # and the coordinate runs on: one run ends where the next one starts
        assert np.asarray(run.points)[-1, :2] == pytest.approx(np.asarray(nxt.points)[0, :2], abs=1e-12 * scale)
    total = iv[loop[-1].name][1]
    assert total == pytest.approx(sum(_length(r.points) for r in loop), rel=1e-12)
    for run in (*graph.loop, *graph.webs):
        a0, a1 = iv[run.name]
        assert a1 - a0 == pytest.approx(float(host_width(geo, run.name, z)), rel=1e-12)


@pytest.mark.parametrize("z", ZS)
def test_partition_t_is_derived_from_the_arc_coordinate(geo, z):
    from implicit_geometry_kernel.blade.skeleton import run_t

    graph = geo.section_at(z).shell_graph()
    iv = graph.arc_intervals()
    for run in graph.loop:
        p = np.asarray(run.points, float)[:, :2]
        a0, a1 = iv[run.name]
        a = a0 + np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))])
        assert run_t(p) == pytest.approx((a - a0) / (a1 - a0), abs=1e-12)
