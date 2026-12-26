"""The layered solid's region volumes against OpenCascade (plan SR12): an independent integrator.

Between two stations the layered solid of a region is, to its elements' fidelity, the
ruled solid through the region's two polygons. OpenCascade builds that solid from the
kernel's region rings (``BRepOffsetAPI_ThruSections``, ruled) and integrates it with
``BRepGProp``, code that shares nothing with the mesher or its quadrature. A region
is compared where its ring has the same count of vertices at the two stations (the
ruled solid joins them in order).

Needs the ``cad`` extra (CadQuery, which brings OpenCascade); skipped without it.
CI runs it in the ``fuzz`` workflow's ``validation`` job.
"""

from __future__ import annotations

import numpy as np
import pytest

cq = pytest.importorskip("cadquery")
from OCP.BRepGProp import BRepGProp  # noqa: E402
from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections  # noqa: E402
from OCP.GProp import GProp_GProps  # noqa: E402

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import solid_regions  # noqa: E402
from implicit_geometry_kernel.mesh import layered_solid_mesh, column_shell_mesh  # noqa: E402


def _wire(ring, z: float):
    xy = np.asarray(ring, float)[:, :2]
    if np.allclose(xy[0], xy[-1]):
        xy = xy[:-1]
    return cq.Wire.makePolygon([cq.Vector(float(x), float(y), float(z)) for x, y in xy], close=True), len(xy)


def _ruled_volume(p0, z0: float, p1, z1: float) -> float | None:
    """Volume of the ruled solid through two polygons, or ``None`` where their rings do not pair."""
    parts0 = getattr(p0, "geoms", None) or (p0,)
    parts1 = getattr(p1, "geoms", None) or (p1,)
    if len(parts0) != 1 or len(parts1) != 1 or parts0[0].interiors or parts1[0].interiors:
        return None
    w0, n0 = _wire(parts0[0].exterior.coords, z0)
    w1, n1 = _wire(parts1[0].exterior.coords, z1)
    if n0 != n1:
        return None
    loft = BRepOffsetAPI_ThruSections(True, True)
    loft.AddWire(w0.wrapped)
    loft.AddWire(w1.wrapped)
    loft.Build()
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(loft.Shape(), props)
    return float(props.Mass())


@pytest.mark.parametrize("trailing_edge", ["pinch", "medial"])
def test_region_volumes_match_opencascades_ruled_solids(trailing_edge):
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, af, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge=trailing_edge)
    zs = [2.0, 2.25]
    mesh = layered_solid_mesh(geo, column_shell_mesh(geo, h=0.05, zs=zs), h=0.05, order=2)
    lower = {r.name: r for r in solid_regions(geo.section_at(zs[0]))}
    upper = {r.name: r for r in solid_regions(geo.section_at(zs[1]))}
    volumes = mesh.region_volumes()
    total = float(sum(volumes.values()))
    kinds = set()
    compared = 0
    for name, region in lower.items():
        reference = _ruled_volume(region.polygon, zs[0], upper[name].polygon, zs[1])
        if reference is None:
            continue
        compared += 1
        kinds.add(region.kind)
        # R7.4: the elements' fidelity to the rings; a region a thousandth of the solid (the
        # trailing-edge bond, two elements across) carries its edge elements' error whole
        small = reference < 1e-3 * total
        assert volumes[name] == pytest.approx(reference, rel=5e-3 if small else 5e-4), name  # R7.4
    assert compared >= 6 and kinds >= {"skin", "web", "core"}
