"""Closure checks for the section as a probe of one blade field (decision 0041).

Between the defining stations the truth is one 3D field: patches through the builder's
cuts at stations, refined until every line is within ``EPS`` of the builder (option B,
chosen by the maintainer on 2026-12-12). A section at ``s`` is a probe of that field,
and the shell mesh is an image of the same field, so a probe of the mesh equals the
section at every mesh station.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.field import BladeField, _distance_to_polyline
from implicit_geometry_kernel.blade.probe import probe
from implicit_geometry_kernel.blade.skeleton import run_t
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

EPS = 1.0e-3  # metres
PROBES = (1.25, 1.4)


@pytest.fixture(scope="module")
def geo():
    stations = [Station(0.0, 2.0, Airfoil.naca4("0030"), twist=20.0, pitch_axis=0.3),
                Station(2.0, 1.6, Airfoil.naca4("2424"), twist=10.0, pitch_axis=0.3),
                Station(6.0, 0.8, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.006, spar_cap_thickness=0.02, shear_web_thickness=0.008,
                         pitch_axis=0.3, trailing_edge="pinch")


@pytest.fixture(scope="module")
def field(geo):
    return BladeField(geo, tolerances=DEFAULT_TOLERANCES.with_(fidelity=EPS))


def _runs(geo, z):
    graph = geo.section_at(z).shell_graph()
    return {r.name: np.asarray(r.points, float)[:, :2] for r in (*graph.loop, *graph.webs)}


def test_the_field_is_the_builder_at_its_stations(geo, field):
    """At a station every run point is the field at that point's own arc parameter."""
    for z in field.stations:
        for name, pts in _runs(geo, z).items():
            pts = pts[np.concatenate([[True], np.linalg.norm(np.diff(pts, axis=0), axis=1) > 1e-12])]
            got = field.point(name, run_t(pts), z)[:, :2]
            assert np.abs(got - pts).max() <= 1e-9 * max(1.0, float(np.abs(pts).max())), (z, name)


@pytest.mark.parametrize("z", PROBES)
def test_between_stations_the_field_is_within_eps_of_the_builder(field, z):
    assert not field.report.cap_hit
    gap, run = field.gap(z)
    assert gap <= EPS, run


def test_without_refinement_the_defining_stations_are_far_from_the_builder(geo):
    """The reason for option B: patches through the defining stations alone miss by centimetres."""
    assert BladeField(geo, refine=False).report.max_gap > 10 * EPS


def test_a_probe_of_the_mesh_is_the_section_at_a_mesh_station(geo, field):
    """At a mesh station the mesh's section is made of station nodes on the field's runs."""
    from implicit_geometry_kernel.mesh import probe_mesh as mesh_probe
    from implicit_geometry_kernel.mesh import shell_mesh

    mesh = shell_mesh(geo, h=0.25)
    z = float(mesh.stations[len(mesh.stations) // 2])
    section = mesh_probe(mesh, z)
    assert section.at_station and section.segments
    jet = probe(field, z)
    lines = [run.points for run in jet.runs.values()]
    for p in section.points():
        assert p[2] == z
        d = min(float(_distance_to_polyline(p[None, :2], line)[0]) for line in lines)
        assert d <= EPS, (p, d)
