"""Curvature metric tensor and metric element quality (plan T5)."""

from types import SimpleNamespace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.patch import PartitionPatch
from implicit_geometry_kernel.mesh.shell.shell_mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.sizing import curvature_metric, metric_quality

SKIN_LE = "skin_suction_surface:leading_edge"
RADIUS = 0.5 - 0.002


def _tensors(k1, k2):
    n = len(k1)
    d1 = np.tile([1.0, 0.0, 0.0], (n, 1))
    d2 = np.tile([0.0, 1.0, 0.0], (n, 1))
    return SimpleNamespace(k1=np.asarray(k1, float), k2=np.asarray(k2, float), d1=d1, d2=d2)


@pytest.fixture(scope="module")
def cylinder():
    foil = Airfoil.ellipse(1.0)
    stations = [Station(0.0, 1.0, foil, twist=0.0, pitch_axis=0.5), Station(4.0, 1.0, foil, twist=0.0, pitch_axis=0.5)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.5)


def test_target_lengths_follow_the_chordal_rule_and_the_bounds():
    met = curvature_metric(_tensors([10.0, 1e-3, -2.0], [0.0, 0.0, 0.0]), eps=1e-4, h_max=0.2)
    assert met.lengths[0] == pytest.approx([np.sqrt(8e-4 / 10.0), 0.2])
    assert met.lengths[1] == pytest.approx([0.2, 0.2])
    assert met.lengths[2] == pytest.approx([0.02, 0.2])  # sign of k does not matter
    capped = curvature_metric(_tensors([1e4], [0.0]), eps=1e-4, h_max=0.2, h_min=0.005)
    assert capped.lengths[0] == pytest.approx([0.005, 0.2])


def test_the_aspect_bound_shortens_the_long_direction():
    met = curvature_metric(_tensors([10.0], [0.0]), eps=1e-4, h_max=0.2, aspect_max=3.0)
    short, long_ = met.lengths[0]
    assert long_ / short == pytest.approx(3.0)
    assert short == pytest.approx(np.sqrt(8e-4 / 10.0))
    with pytest.raises(ValueError):
        curvature_metric(_tensors([1.0], [0.0]), eps=1e-4, h_max=0.2, aspect_max=0.5)
    with pytest.raises(ValueError):
        curvature_metric(_tensors([1.0], [0.0]), eps=0.0, h_max=0.2)


def test_edge_length_and_matrix_agree():
    met = curvature_metric(_tensors([10.0, 2.0], [1.0, 0.0]), eps=1e-4, h_max=0.2)
    e = np.array([[0.01, 0.02, 0.0], [0.03, -0.01, 0.0]])
    via_matrix = np.sqrt(np.einsum("ni,nij,nj->n", e, met.matrix, e))
    assert met.edge_length(e) == pytest.approx(via_matrix, rel=1e-12)
    assert met.edge_length(e[:, None, :])[:, 0] == pytest.approx(via_matrix, rel=1e-12)
    # an edge of the target length along d1 has metric length 1
    unit = met.d1 * met.lengths[:, :1]
    assert met.edge_length(unit) == pytest.approx([1.0, 1.0])


def test_a_cylinder_asks_for_the_sagitta_length_round_and_h_max_along(cylinder):
    patch = PartitionPatch(cylinder, SKIN_LE, np.linspace(0.0, 4.0, 9))
    st = patch.tensors(np.linspace(0.2, 0.8, 5), np.full(5, 2.0))
    met = curvature_metric(st, eps=1e-4, h_max=0.5)
    round_ = np.sqrt(8e-4 * RADIUS)
    lengths = np.sort(met.lengths, axis=1)
    assert lengths[:, 0] == pytest.approx(np.full(5, round_), rel=1e-2)  # R9.15: curvature metric
    assert lengths[:, 1] == pytest.approx(np.full(5, 0.5))
    # the long direction is the span
    long_dir = np.where((met.lengths[:, 0] > met.lengths[:, 1])[:, None], met.d1, met.d2)
    assert np.abs(long_dir[:, 2]) == pytest.approx(np.ones(5), abs=1e-6)


@pytest.mark.xfail(strict=True, reason="BG-217: a spar cap that runs a few millimetres past a web's face is a cap run of its own in the shell graph (BG-207); the shell mesher snaps its edge onto the web's foot, so the column of skin elements beside it lies past its patch's end")
def test_metric_quality_covers_the_patch_elements_and_is_scale_free(cylinder):
    mesh = shell_mesh(cylinder, h=0.1, method="partition")
    q = metric_quality(mesh, cylinder, eps=1e-4, h_max=0.1)
    skin = {i for i, s in enumerate(mesh.surface) if s in ("skin", "web", "stringer")}
    assert set(q.element.tolist()) <= skin and len(q.element) > 0
    assert np.all(q.longest >= q.shortest) and np.all(q.aspect >= 1.0)
    assert q.aspect == pytest.approx(q.longest / q.shortest)
    # with eps large every target is h_max, so the metric aspect is the raw
    # aspect (up to the edges' small out-of-tangent-plane part)
    flat = metric_quality(mesh, cylinder, eps=1e3, h_max=0.1)
    nodes = np.asarray(mesh.nodes, float)
    raw = []
    for i in flat.element:
        p = nodes[list(mesh.elements[i])]
        e = np.linalg.norm(np.roll(p, -1, axis=0) - p, axis=1)
        raw.append(e.max() / e.min())
    assert flat.aspect == pytest.approx(np.asarray(raw), rel=1e-5)
    assert flat.longest * 0.1 == pytest.approx(
        [np.linalg.norm(np.roll(nodes[list(mesh.elements[i])], -1, axis=0) - nodes[list(mesh.elements[i])],
                        axis=1).max() for i in flat.element], rel=1e-5)
