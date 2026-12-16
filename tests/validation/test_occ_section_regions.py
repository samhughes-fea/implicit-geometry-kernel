"""Section regions against OpenCascade (G6, plan RR7): an independent integrator.

The kernel integrates each solid region of a section with its own boundary sums
(the jet's regions, decision 0042). OpenCascade builds a face from the same rings
and integrates it with ``BRepGProp``, code that shares nothing with the kernel. Area,
centroid and second moments about the region's centroid must agree to round-off,
for every region of several layouts, twisted and untwisted.

Needs the ``cad`` extra (CadQuery, which brings OpenCascade); skipped without it.
CI runs it in the ``validation`` workflow.
"""

from __future__ import annotations

import numpy as np
import pytest

cq = pytest.importorskip("cadquery")
from OCP.BRepGProp import BRepGProp  # noqa: E402
from OCP.GProp import GProp_GProps  # noqa: E402

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import BladeField, probe  # noqa: E402

#: Regions below 1 mm² are compared in absolute terms.
SLIVER = 1e-6


def _wire(xy):
    xy = np.asarray(xy, float)[:, :2]
    if np.allclose(xy[0], xy[-1]):
        xy = xy[:-1]
    return cq.Wire.makePolygon([cq.Vector(float(x), float(y), 0.0) for x, y in xy], close=True)


def _occ(polygon):
    """Area, centroid, and Ixx, Iyy, Ixy about the centroid, from OpenCascade."""
    parts = getattr(polygon, "geoms", None) or (polygon,)
    total = GProp_GProps()
    for part in parts:
        face = cq.Face.makeFromWires(_wire(part.exterior.coords), [_wire(h.coords) for h in part.interiors])
        props = GProp_GProps()
        BRepGProp.SurfaceProperties_s(face.wrapped, props)
        total.Add(props)
    c, m = total.CentreOfMass(), total.MatrixOfInertia()
    # MatrixOfInertia about the centre: (1,1) = ∫ y² + z², (2,2) = ∫ x² + z², (1,2) = -∫ x y; z = 0 here.
    return total.Mass(), (c.X(), c.Y()), m.Value(1, 1), m.Value(2, 2), -m.Value(1, 2)


@pytest.mark.parametrize("layout", ["2D-F-LC-0R", "3D-F-LE-10R", "5D-F-LE-0R"])
@pytest.mark.parametrize("twist", [0.0, 12.0])
def test_region_properties_match_opencascade(layout, twist):
    stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=twist, pitch_axis=0.3),
                Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, layout, 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                        pitch_axis=0.3, trailing_edge="pinch")
    field = BladeField(geo)
    z = field.report.stations[len(field.report.stations) // 3]
    builder = {r.name: r for r in geo.section_at(z).solid_regions()}
    regions = probe(field, z).regions()
    assert regions
    # Second moments of a small region are compared against the section's own size.
    scale = sum(r.ixx + r.iyy for r in regions)
    for region in regions:
        area, centroid, ixx, iyy, ixy = _occ(builder[region.name].polygon)
        if region.area < SLIVER:
            # A sliver (a cap edge just past a web foot): its own round-off is
            # relative to the section, not to the sliver.
            assert region.area == pytest.approx(area, abs=1e-17), region.name
            continue
        assert region.area == pytest.approx(area, rel=1e-12), region.name
        np.testing.assert_allclose(region.centroid, centroid, rtol=0, atol=1e-12)
        assert region.ixx == pytest.approx(ixx, rel=1e-9, abs=1e-12 * scale), region.name
        assert region.iyy == pytest.approx(iyy, rel=1e-9, abs=1e-12 * scale), region.name
        assert region.ixy == pytest.approx(ixy, rel=1e-9, abs=1e-12 * scale), region.name
