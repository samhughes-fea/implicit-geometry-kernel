"""Station cuts built in worker processes give the same mesh as cuts built here (plan P1e)."""

from __future__ import annotations

import pickle
import warnings

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.loft.parallel_cuts import ParallelCuts, resolve_workers, shell_graph_at
from implicit_geometry_kernel.mesh import shell_mesh


def _blade(skin=0.004, **kw):
    foil = Airfoil.naca4("2418")
    stations = [
        Station(0.0, 1.0, foil, twist=6.0, pitch_axis=0.3),
        Station(1.5, 0.8, foil, twist=2.0, pitch_axis=0.3),
        Station(3.0, 0.5, foil, twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(stations, "2D-F-LC-1R", skin, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3, trailing_edge="pinch", **kw)


def test_blade_pickles_without_its_cut_cache_and_cuts_the_same():
    geo = _blade()
    want = geo.section_at(1.2).shell_graph()
    copy = pickle.loads(pickle.dumps(geo))
    assert len(copy._section_cache) == 0
    got = copy.section_at(1.2).shell_graph()
    assert [r.name for r in got.loop] == [r.name for r in want.loop]
    for a, b in zip(got.loop, want.loop):
        np.testing.assert_array_equal(a.points, b.points)


def test_workers_give_the_same_mesh():
    serial = shell_mesh(_blade(), h=0.15)
    parallel = shell_mesh(_blade(), h=0.15, workers=2)
    assert parallel.digest() == serial.digest()
    np.testing.assert_array_equal(parallel.nodes, serial.nodes)


def test_prefetch_is_dropped_after_the_call():
    geo = _blade()
    with ParallelCuts(geo, 2) as cuts:
        cuts.prefetch([0.5, 1.0, 1.5])
        assert len(geo._shell_graph_prefetch) == 3
        g = shell_graph_at(geo, 1.0)
        assert [r.name for r in g.loop] == [r.name for r in geo.section_at(1.0).shell_graph().loop]
    assert "_shell_graph_prefetch" not in geo.__dict__


def test_a_blade_that_does_not_pickle_meshes_serially_with_a_warning():
    geo = _blade(skin=lambda z: 0.004)
    with pytest.warns(RuntimeWarning, match="does not pickle"):
        mesh = shell_mesh(geo, h=0.3, workers=2)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert shell_mesh(geo, h=0.3).digest() == mesh.digest()


def test_resolve_workers():
    assert resolve_workers(None) == 1
    assert resolve_workers(3) == 3
    assert resolve_workers(-1) >= 1
    with pytest.raises(ValueError):
        resolve_workers(0)


def test_workers_keep_the_provenance_events_of_each_cut(monkeypatch):
    # An environment setting is recorded once per section built, in the worker here.
    monkeypatch.setenv("IGK_QT_DEPTH", "7")
    serial = shell_mesh(_blade(), h=0.3)
    parallel = shell_mesh(_blade(), h=0.3, workers=2)
    events = [e.to_dict() for e in serial.build.events]
    assert events, "the setting should be recorded"
    assert [e.to_dict() for e in parallel.build.events] == events


def test_a_graph_is_kept_without_a_pool_past_the_cuts_a_blade_keeps():
    """Numerics: a serial mesh reads its rows' graphs again for the shares, and cuts none of them twice."""
    geo = _blade()
    geo._section_cache_size = 2
    with ParallelCuts(geo, None):
        first = [shell_graph_at(geo, z) for z in (0.5, 1.0, 1.5, 2.0)]
        assert len(geo._section_cache) == 2
        assert all(shell_graph_at(geo, z) is g for z, g in zip((0.5, 1.0, 1.5, 2.0), first))
    assert "_shell_graph_prefetch" not in geo.__dict__ and "_parallel_cuts" not in geo.__dict__
