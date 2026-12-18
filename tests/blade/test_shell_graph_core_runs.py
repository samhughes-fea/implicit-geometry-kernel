"""Core runs of the shell graph are in the section's frame (BG-119)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.solid_regions import constructive_polygons
from implicit_geometry_kernel.geos.geom import Point, Polygon


@pytest.mark.parametrize("twist", [0.0, 12.0])
def test_core_runs_lie_inside_the_skin_and_on_their_regions(twist):
    foil = Airfoil.naca4("2418")
    stations = [Station(0.0, 2.0, foil, twist=twist, pitch_axis=0.3), Station(8.0, 1.0, foil, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.006, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                        pitch_axis=0.3)
    cut = geo.section_at(4.0)
    graph = cut.shell_graph()
    chain = graph.closed_loop_chain()
    runs = {r.name: r for r in graph.loop}
    ring = np.vstack([np.asarray(runs[n].points, float)[::-1 if rev else 1, :2] for n, _, rev in chain])
    skin = Polygon([(float(x), float(y)) for x, y in ring])
    polygons = constructive_polygons(cut)
    cores = [r for r in graph.solids if r.kind == "core"]
    assert len(cores) == 3
    for run in cores:
        pts = np.asarray(run.points, float)
        np.testing.assert_allclose(pts[:, 2], 4.0)
        # every vertex inside the skin's mid-line loop: the cores fill the cells
        assert all(skin.contains(Point(float(x), float(y))) for x, y in pts[:, :2])
        # and the run is the exterior of the constructive polygon solid_regions splits
        np.testing.assert_allclose(Polygon([(float(x), float(y)) for x, y in pts[:, :2]]).area,
                                   polygons[run.name].area, rtol=1e-12)
