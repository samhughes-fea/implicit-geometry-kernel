"""Section components declare their distance records, and the quadtree checks them (decision 0048, RB4 follow-up)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.integration import QuadtreeSpec
from implicit_geometry_kernel.provenance import capture_events
from implicit_geometry_kernel.sdf import declare_distance, distance_record
from implicit_geometry_kernel.sdf.nodes import CallableField, Circle
from implicit_geometry_kernel.section.assembly.clip_algebra import camber_side_expr, camber_side_lipschitz
from implicit_geometry_kernel.section.assembly.clips import _parallel_web_half_gt, _parallel_web_strip_clip, strip_clip_expr
from implicit_geometry_kernel.section.properties.area_mesh import check_refine_band
from implicit_geometry_kernel.section.properties.section_evaluator import SectionFieldEvaluator

LAYOUTS = ["2D-F-LC-0R", "0B-LC-0R", "4D-F-LC-0R", "1A-CN-LC-0R"]


def _blade(code):
    foil = Airfoil.naca4("2412")
    stations = [Station(0.0, 1.0, foil, twist=0.0, pitch_axis=0.3), Station(5.0, 1.0, foil, twist=10.0, pitch_axis=0.3)]
    return BladeGeometry(stations, code, 0.006, spar_cap_thickness=0.014, shear_web_thickness=0.008,
                         pitch_axis=0.3, trailing_edge="medial")


def test_the_camber_split_declares_its_lipschitz_constant_and_no_exact_side():
    xs = np.linspace(0.0, 1.0, 41)
    cam = np.column_stack([xs, 0.06 * np.sin(np.pi * xs)])
    leaf = camber_side_expr(cam, "upper", "k")
    rec = distance_record(leaf)
    assert rec.sides == "none"
    assert rec.lipschitz == pytest.approx(camber_side_lipschitz(cam), rel=0, abs=0)
    # the gradient (0, 1) - cam' has the declared norm on the steepest segment
    steepest = np.max(np.abs(np.diff(cam[:, 1]) / np.diff(cam[:, 0])))
    assert rec.lipschitz == pytest.approx(np.hypot(1.0, steepest), abs=1e-15)
    rng = np.random.default_rng(3)
    p, q = rng.uniform(0.0, 1.0, (2, 500, 2))
    def ev(a):
        return np.asarray(leaf.evaluate(np.column_stack([a, np.zeros(len(a))])).phi)

    fp, fq = ev(p), ev(q)
    assert np.all(np.abs(fp - fq) <= rec.lipschitz * np.linalg.norm(p - q, axis=1) + 1e-15)


@pytest.mark.parametrize("clip", [_parallel_web_strip_clip(0.6, -0.8, 0.1, 0.3), _parallel_web_half_gt(0.6, -0.8, 0.2)])
def test_parallel_web_clips_are_exact_distances_both_sides(clip):
    rec = distance_record(strip_clip_expr(clip, key="w"))
    assert rec.sides == "both" and rec.lipschitz == pytest.approx(1.0, abs=1e-15)


@pytest.mark.parametrize("code", LAYOUTS)
def test_every_component_of_a_section_has_a_known_lipschitz_constant(code):
    ev = SectionFieldEvaluator.from_section(_blade(code).section_at(2.5).host)
    exprs = ev.exprs_for(ev.labels)
    assert exprs
    for label, expr in exprs.items():
        lip = distance_record(expr).lipschitz
        assert lip is not None, label
        assert 1.0 <= lip < 1.01, label


def _spec(scale):
    return QuadtreeSpec(x_min=-1.0, x_max=1.0, y_min=-1.0, y_max=1.0, refine_band_scale=scale)


def test_the_quadtree_refuses_a_field_steeper_than_its_refine_band():
    steep = declare_distance(CallableField(key="s", fn=lambda x, y: 3.0 * x), "none", 3.0)
    with pytest.raises(ValueError, match="exceeds refine_band_scale"):
        check_refine_band({"steep": steep}, _spec(1.5))
    assert check_refine_band({"c": Circle(r=0.5)}, _spec(1.5)) == pytest.approx(1.0, abs=0)


def test_an_undeclared_callable_is_reported_not_assumed():
    with capture_events() as events:
        assert check_refine_band({"opaque": CallableField(key="o", fn=lambda x, y: x)}, _spec(1.5)) is None
    assert [e.data["labels"] for e in events if e.kind == "unverified"] == [["opaque"]]
