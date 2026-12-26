"""Point records of a section jet with the through-thickness metric (plan CR8, decision 0036)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe
from implicit_geometry_kernel.structure import LayerExtent


def _shoelace(p):
    return 0.5 * abs(float(np.dot(p[:, 0], np.roll(p[:, 1], -1)) - np.dot(p[:, 1], np.roll(p[:, 0], -1))))


@pytest.fixture(scope="module")
def tube():
    st = [Station(0.0, 1.0, Airfoil.ellipse(1.0), pitch_axis=0.5), Station(2.0, 1.0, Airfoil.ellipse(1.0), pitch_axis=0.5)]
    geo = BladeGeometry(st, "2D-F-LC-0R", 0.01, spar_cap_thickness=0.02, shear_web_thickness=0.01,
                        pitch_axis=0.5, trailing_edge="pinch")
    return probe(BladeField(geo), 1.0)


def test_on_a_circle_the_normal_points_out_and_the_metric_is_one_plus_n_over_r(tube):
    host = "skin_suction_surface:leading_edge"
    rec = tube.point_record(host, np.linspace(0.2, 0.8, 9))
    loop = tube._loop_polygon()[:-1]
    centre = 0.5 * (loop.min(0) + loop.max(0))
    radial = rec.x - centre
    r = np.linalg.norm(radial, axis=1)
    np.testing.assert_allclose(np.einsum("ij,ij->i", rec.normal, radial / r[:, None]), 1.0, atol=1e-8)
    np.testing.assert_allclose(rec.curvature * r, -1.0, atol=1e-3)  # R2.7: curvature of the sampled loop
    np.testing.assert_allclose(rec.metric(0.01), 1.0 + 0.01 / r, rtol=1e-4)  # R11.12: metric of the sampled loop
    assert rec.kind == "skin" and rec.s == pytest.approx(1.0)
    assert np.all(np.diff(rec.a) > 0.0)


@pytest.fixture(scope="module")
def foil():
    st = [Station(0.0, 1.0, Airfoil.naca4("2424"), pitch_axis=0.3), Station(5.0, 0.6, Airfoil.naca4("2418"), pitch_axis=0.3)]
    geo = BladeGeometry(st, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02, shear_web_thickness=0.004,
                        pitch_axis=0.3, trailing_edge="pinch")
    jet = probe(BladeField(geo), 2.0)
    graph = jet.cut.shell_graph()
    ext = [LayerExtent(f"shell@{r.name}", r.name, (0.0, 1.0), 0.004, position=1.0, layer="shell") for r in graph.loop]
    ext += [LayerExtent(f"core@{r.name}", r.name, (0.0, 1.0), 0.012, position=0.0, layer="core") for r in graph.loop]
    return jet, ext


def test_layer_areas_from_the_metric_equal_the_areas_of_the_offset_regions(foil):
    """Closure: each layer's band, built as parallel curves of the run, has the metric's area."""
    jet, ext = foil
    host = "skin_suction_surface:leading_edge"
    t = np.linspace(0.05, 0.95, 801)
    rec = jet.point_record(host, t, ext)
    assert rec.layers is not None and len(rec.layers[0]) == 2
    areas = np.array(rec.layer_areas())  # (n, k)
    iv = np.array(rec.intervals)  # (n, k, 2)
    for k in range(iv.shape[1]):
        inner = rec.x + iv[:, k, 0, None] * rec.normal
        outer = rec.x + iv[:, k, 1, None] * rec.normal
        band = _shoelace(np.vstack([inner, outer[::-1]]))
        metric = float(np.sum(0.5 * (areas[1:, k] + areas[:-1, k]) * np.diff(rec.a)))
        assert metric == pytest.approx(band, rel=2e-4), k  # R11.12: trapezoid in a vs shoelace
        # the curvature term is what makes them agree: without it they differ by more
        flat = float(np.sum(np.diff(rec.a) * (iv[1:, k, 1] - iv[1:, k, 0])))
        if np.abs(iv[:, k, 0] + iv[:, k, 1]).max() > 1e-3:  # off the mid-surface the term counts
            assert abs(flat - band) > 5 * abs(metric - band)


def test_a_record_without_extents_has_no_layers(foil):
    jet, _ = foil
    rec = jet.point_record("shear_web_0", [0.5])
    assert rec.intervals is None and rec.kind == "web"
    np.testing.assert_allclose(rec.metric(0.003), 1.0, atol=1e-6)
    with pytest.raises(ValueError):
        rec.layer_areas()
