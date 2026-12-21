"""Regression checks for reading physical asymmetry from the flat gallery maps."""
import importlib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


@pytest.fixture
def charts(monkeypatch):
    pytest.importorskip("matplotlib")
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    return importlib.import_module("_shared.shell_chart_figures")


def test_chart_zero_follows_physical_seam_inside_closure(charts):
    # The closure starts on SS. Its seam is neither its first vertex nor its midpoint.
    run = SimpleNamespace(name=charts.CLOSURE_NAME, points=np.array([[1., .2], [1., 0.], [1., -.1]]))
    skin = SimpleNamespace(name="skin", points=np.array([[1., -.1], [0., 0.], [1., .2]]))
    skin_length = np.linalg.norm(np.diff(skin.points, axis=0), axis=1).sum()
    graph = SimpleNamespace(loop=(run, skin), branches=(), _aft_face_vertex=(1., 0.),
                            arc_intervals=lambda: {run.name: (0., .3), "skin": (.3, .3 + skin_length)})
    cut = SimpleNamespace(shell_graph=lambda include_solids: graph, chord=1., pitch_axis=0., twist=0., offset=(0., 0.))
    section = charts.section_chart(cut)
    assert section.te == pytest.approx(.2)
    assert (section.closure_ss, section.closure_ps) == pytest.approx((.2, .1))
    ends = charts._phase(np.array([0., .3]), section.te, section.perimeter, -1) * section.perimeter
    np.testing.assert_allclose(ends, [.2, -.1])


def test_cell_at_opposite_cut_stays_outside_seam_crop(charts):
    phase = np.array([[.48, -.49, -.48, .49], [-.02, -.01, .02, .01]])
    length = np.array([[2., 3., 3., 2.]] * 2)
    arc = charts.cell_arcs(phase, length)
    np.testing.assert_allclose(arc[0], [.96, 1.53, 1.56, .98])
    np.testing.assert_allclose(arc[1], [-.04, -.03, .06, .02])


def test_bond_foot_sets_zero_when_named_closure_disappears(charts):
    points = np.array([[0., 0.], [1.01, .1], [1., 0.], [.7, -.1], [0., 0.]])
    offsets = np.r_[0., np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    skin = SimpleNamespace(name="skin", points=points)
    bond = SimpleNamespace(name=charts.BOND_NAME, points=np.array([[1., 0.], [1.02, 0.]]))
    graph = SimpleNamespace(loop=(skin,), branches=(bond,), _aft_face_vertex=None,
                            arc_intervals=lambda: {"skin": (0., offsets[-1])})
    cut = SimpleNamespace(shell_graph=lambda include_solids: graph, chord=1., pitch_axis=0., twist=0., offset=(0., 0.))
    section = charts.section_chart(cut)
    assert section.te == pytest.approx(offsets[2])
    assert section.le == 0.
    assert section.closure_ss is None and section.closure_ps is None


def test_mirror_gap_includes_both_sides_and_neighbours_outside_crop(charts):
    assert charts.mirror_gap(np.array([-.3, -.2, 0., .2, .3]), .3) == (3, 3, 0.)
    # Only PS has a node at .12. Its nearest reflected neighbour is .08 away.
    assert charts.mirror_gap(np.array([-.31, -.2, -.12, 0., .2, .29]), .30) == pytest.approx((3, 3, .08))
    assert charts.mirror_gap(np.array([-.31, 0., .29]), .30) == pytest.approx((2, 1, .02))
