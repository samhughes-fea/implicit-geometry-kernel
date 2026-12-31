"""BG-308: a run's smooth curve stays on its cut where close points meet a long straight piece.

A pinched blunt trailing edge gives a run whose points are close together, then one long
straight piece. The cubic spline through them overshot the piece far,
and the quadratic shell mesh put mid-side nodes there with no warning. All sections are made up.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from implicit_geometry_kernel.blade.field import RunCurve
from implicit_geometry_kernel.blade.patch import PartitionPatch, _spline_second, bowed_eval, bowed_seconds
from implicit_geometry_kernel.blade.skeleton import run_t
from implicit_geometry_kernel.mesh.shell import quadratic as Q
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

CHORD = 10.0  # the made-up section's chord: the cut's tolerance is a share of it


def _run() -> np.ndarray:
    """An arc of radius 1 m with points 2 mm apart, then one straight piece 1.2 m long."""
    a = np.arange(0.0, 0.3, 0.002)
    arc = np.column_stack([np.sin(a), np.cos(a)])
    end = arc[-1] + 1.2 * np.array([0.2, -1.0]) / np.hypot(0.2, 1.0)
    return np.vstack([arc, end])


def _off(curve: np.ndarray, pts: np.ndarray) -> float:
    a, b = pts[:-1], pts[1:]
    d = b - a
    worst = 0.0
    for q in curve:
        u = np.clip(((q - a) * d).sum(1) / (d * d).sum(1), 0.0, 1.0)
        worst = max(worst, float(np.min(np.linalg.norm(a + u[:, None] * d - q, axis=1))))
    return worst


class _Section:
    span_interp = "linear"

    def section_at(self, z):
        graph = SimpleNamespace(loop=(SimpleNamespace(name="skin", points=_run()),), webs=())
        return SimpleNamespace(shell_graph=lambda: graph)

    def interpolate(self, z):
        return (CHORD,)


def test_the_plain_spline_overshoots_the_straight_piece():
    """The fault itself: the free cubic leaves the piece by about a metre."""
    pts = _run()
    t = run_t(pts)
    m = _spline_second(t, pts)
    plain = bowed_eval(t, pts, np.stack([m[:-1], m[1:]], axis=1), np.linspace(0, 1, 2001))
    assert _off(plain, pts) > 0.1


def test_a_bowed_spline_keeps_every_edge_within_its_bow():
    pts = _run()
    t = run_t(pts)
    bow = DEFAULT_TOLERANCES.fidelity * CHORD
    curve = bowed_eval(t, pts, bowed_seconds(t, pts, bow), np.linspace(0, 1, 2001))
    assert _off(curve, pts) <= bow
    # an infinite bow is the plain spline
    m = _spline_second(t, pts)
    assert np.allclose(bowed_seconds(t, pts, np.inf), np.stack([m[:-1], m[1:]], axis=1))


def test_an_s_shaped_edge_is_bounded_too():
    """Opposite bends crowd either end of a long straight piece: the spline's middle stays on the
    chord while its quarters bow, so a bound read at the middle alone lets it through."""
    a = np.arange(0.0, 0.3, 0.002)
    bend = np.column_stack([np.sin(a), 1.0 - np.cos(a)])
    end = bend[-1] + 1.5 * np.array([np.cos(0.3), np.sin(0.3)])
    other = end + (bend[::-1] - bend[-1]) * np.array([-1.0, -1.0])
    pts = np.vstack([bend, other])
    t = run_t(pts)
    m = _spline_second(t, pts)
    plain = bowed_eval(t, pts, np.stack([m[:-1], m[1:]], axis=1), np.linspace(0, 1, 4001))
    k = len(bend) - 1  # the straight piece: its middle is on the chord, its quarters are not
    assert np.linalg.norm(m[k] + m[k + 1]) < 1e-9
    bow = 1e-5
    assert _off(plain, pts) > 10 * bow
    curve = bowed_eval(t, pts, bowed_seconds(t, pts, bow), np.linspace(0, 1, 4001))
    assert _off(curve, pts) <= bow


def test_a_run_curve_of_the_field_stays_on_its_cut():
    pts = _run()
    bow = DEFAULT_TOLERANCES.fidelity * CHORD
    curve = RunCurve("skin", 1.0, pts, run_t(pts), bow)
    assert _off(curve.at(np.linspace(0, 1, 2001)), pts) <= bow
    # its own points stay its own
    assert np.allclose(curve.at(curve.t), pts)


def test_a_partition_patch_stays_on_its_cut():
    patch = PartitionPatch(_Section(), "skin", [0.0, 1.0])
    pts = _run()
    # the patch resamples the cut at 33 parameters and splines across them: within the
    # cut's tolerance at its samples, and nowhere metres off
    knots = patch.points(patch.t, 0.5)[:, :2]
    assert _off(knots, pts) <= DEFAULT_TOLERANCES.fidelity * CHORD
    assert _off(patch.points(np.linspace(0, 1, 801), 0.5)[:, :2], pts) < 0.05


@pytest.mark.parametrize("turn", [0.05, 0.5, 2.0, 3.0])
def test_the_explained_offset_bounds_a_circular_arc(turn):
    """Equations: on a circle of radius R an edge turning ``turn`` has sagitta R (1 - cos(turn / 2));
    the bound read from the polyline is at least that, and close to it."""
    r = 2.0
    a = np.linspace(0.0, turn, 41)
    circle = np.column_stack([r * np.cos(a), r * np.sin(a)])
    exact = r * (1.0 - np.cos(0.5 * turn))
    bound = Q._explained_offset(circle, circle[0], circle[-1], 0.0)
    assert exact <= bound <= exact * (1.0 + 1e-3) + 1e-12


def test_a_mid_node_off_the_cut_goes_on_it_or_is_refused():
    pts = _run()
    run = SimpleNamespace(name="web_x", points=np.column_stack([pts, np.zeros(len(pts))]))
    cuts = SimpleNamespace(run=lambda z, name: run, runs=lambda z, name: [run])
    nodes = np.array([[*pts[10], 1.0], [*pts[20], 1.0]])
    good = 0.5 * (nodes[0] + nodes[1])
    far = good + np.array([0.0, 3.0, 0.0])
    mids, methods = [far.copy()], ["patch"]
    Q._hold_to_curvature(mids, methods, {(0, 1): 0}, {(0, 1): ("web_x", "web_x")}, nodes, cuts, lambda z: CHORD)
    assert methods == ["section"]
    assert np.linalg.norm(mids[0] - good) < 1e-4


def test_an_edge_is_judged_on_the_piece_of_its_partition_it_lies_on():
    """A partition can come in pieces (a cap split by a web foot). The check once judged an
    edge on the first piece, which can lie far off: no point of it was under the edge, and a
    sound mid-side node was refused (two catalogue layouts at h 0.4)."""
    from types import SimpleNamespace

    from implicit_geometry_kernel.mesh.shell.quadratic import _run_under

    x = np.linspace(0.0, 0.1, 11)
    near = SimpleNamespace(points=np.column_stack([x + 0.5, np.zeros_like(x)]))
    far = SimpleNamespace(points=np.column_stack([x, np.full_like(x, 0.3)]))
    pa, pb = np.array([0.52, 0.0, 1.0]), np.array([0.55, 0.0, 1.0])
    assert _run_under([far, near], pa, pb, 1e-4) is near.points
    # an edge on no piece is not judged (counted as unchecked)
    assert _run_under([far], pa, pb, 1e-4) is None
