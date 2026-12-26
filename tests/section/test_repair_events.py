"""A geometry repair is reported, never silent (decision 0048 rule 5, plan RB7)."""

import pytest

from implicit_geometry_kernel.geos.geom import Polygon
from implicit_geometry_kernel.provenance import capture_events
from implicit_geometry_kernel.section.boundary.polygons import ensure_polygon


def test_an_invalid_polygon_is_repaired_with_an_event_that_gives_the_areas():
    bowtie = Polygon([(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)])
    assert not bowtie.is_valid
    with capture_events() as events:
        fixed = ensure_polygon(bowtie)
    assert fixed.is_valid and fixed.area == pytest.approx(0.5, abs=1e-12)
    repairs = [e for e in events if e.kind == "repair"]
    assert len(repairs) == 1
    assert repairs[0].where == "section.boundary.ensure_polygon"
    assert repairs[0].data["area_after"] == pytest.approx(0.5, abs=1e-12)


def test_a_valid_polygon_leaves_no_event():
    square = Polygon([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])
    with capture_events() as events:
        ensure_polygon(square)
    assert not [e for e in events if e.kind == "repair"]


_SPIKED = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (3.0, 1.0), (2.0, 1.0), (2.0, 2.0), (0.0, 2.0)]


@pytest.mark.parametrize(
    "where",
    ["section.boundary.validate_and_orient_polygon", "integration.validate_and_orient_polygon"],
)
def test_validate_and_orient_reports_its_buffer_repair(where):
    from implicit_geometry_kernel.integration.boundary import shoelace
    from implicit_geometry_kernel.section.boundary import polygons

    fn = (polygons if where.startswith("section") else shoelace).validate_and_orient_polygon
    spiked = Polygon(_SPIKED)
    assert not spiked.is_valid
    with capture_events() as events:
        fixed = fn(spiked)
    assert fixed.is_valid and fixed.area == pytest.approx(4.0, abs=1e-12)
    repairs = [e for e in events if e.kind == "repair"]
    assert [e.where for e in repairs] == [where]
    assert repairs[0].data["area_after"] == pytest.approx(4.0, abs=1e-12)


def test_aerofoil_outline_repair_is_reported():
    from types import SimpleNamespace

    from implicit_geometry_kernel.section.properties.handoff import outer_polygon_from_airfoil

    with capture_events() as events:
        poly = outer_polygon_from_airfoil(SimpleNamespace(vertices=_SPIKED))
    assert poly.area == pytest.approx(4.0, abs=1e-12)
    assert [e.where for e in events if e.kind == "repair"] == ["section.properties.handoff"]
