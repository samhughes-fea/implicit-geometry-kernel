"""WallType leftovers, G9/WP6 polish, mid-surface CAD, and BladeConcept."""

from __future__ import annotations


import numpy as np

from implicit_geometry_kernel import (
    Airfoil,
    BladeConcept,
    BladeGeometry,
    SpanwiseScheme,
    Station,
    TransverseMember,
)
from implicit_geometry_kernel.extract import feature_curve
from implicit_geometry_kernel.sdf import LoftedPolygonSDF
from implicit_geometry_kernel.sdf.kernels.primitives import sdf_polygon


def _geo():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    return BladeGeometry(
        stations,
        "2D-F-LC-0R",
        0.003,
        spar_cap_thickness=0.008,
        shear_web_thickness=0.002,
        web_positions=(0.18, 0.48), pitch_axis=0.3)


def test_named_feature_curve_matches_partition_edge():
    geo = _geo()
    g = geo.section_at(4.0).shell_graph()
    edges = g.partition_edges()
    assert edges
    e = edges[0]
    zs = np.linspace(0.0, 10.0, 5)
    named = feature_curve(geo, e.name_a, e.name_b, zs)
    from implicit_geometry_kernel.blade.shell_graph import partition_edge_curve

    direct = partition_edge_curve(geo, e.name_a, e.name_b, zs)
    np.testing.assert_allclose(named, direct)


def test_lofted_polygon_bvh_matches_unaccelerated_phi():
    geo = _geo()
    pts = geo.oml_polyline(4.0)
    query = np.column_stack([
        np.linspace(pts[:, 0].min() - 0.1, pts[:, 0].max() + 0.1, 40),
        np.linspace(pts[:, 1].min() - 0.05, pts[:, 1].max() + 0.05, 40),
        np.full(40, 4.0),
    ])
    fast = LoftedPolygonSDF(lambda z: geo.oml_polyline(float(z))[:, :2], accelerate=True)
    slow = LoftedPolygonSDF(lambda z: geo.oml_polyline(float(z))[:, :2], accelerate=False)
    np.testing.assert_allclose(fast.evaluate(query).phi, slow.evaluate(query).phi, atol=1e-12, rtol=1e-12)
    poly = geo.oml_polyline(4.0)[:, :2]
    np.testing.assert_allclose(
        slow.evaluate(query).phi,
        sdf_polygon(query[:, 0], query[:, 1], poly),
        atol=1e-12,
        rtol=1e-12,
    )
    acc = fast.accel_at(4.0)
    assert acc is not None
    assert 4.0 in fast.bvh
    assert slow.accel_at(4.0) is None
    assert dict(slow.bvh) == {}


def test_blade_concept_compiles_to_existing_kwargs():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    rib = TransverseMember("rib_mid", z=5.0, thickness=0.012)
    concept = BladeConcept("2D-F-LC-0R", SpanwiseScheme(transverse=(rib,)))
    blade = BladeGeometry.from_concept(
        concept,
        stations,
        0.003,
        spar_cap_thickness=0.008,
        shear_web_thickness=0.002,
        web_positions=(0.18, 0.48), pitch_axis=0.3)
    legacy = BladeGeometry(
        stations,
        "2D-F-LC-0R",
        0.003,
        spar_cap_thickness=0.008,
        shear_web_thickness=0.002,
        web_positions=(0.18, 0.48),
        transverse=(rib,), pitch_axis=0.3)
    assert blade.concept.layout == "2D-F-LC-0R"
    assert blade.concept.scheme.transverse == (rib,)
    assert len(blade.section_at(5.0).shell_graph().faces) == len(legacy.section_at(5.0).shell_graph().faces)
