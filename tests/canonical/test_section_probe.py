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
from implicit_geometry_kernel.blade.patch import PartitionPatch
from implicit_geometry_kernel.blade.skeleton import run_t

EPS = 1.0e-3  # metres
ZS = (0.0, 2.0, 4.0, 6.0)
PROBES = (1.25, 1.4)


@pytest.fixture(scope="module")
def geo():
    stations = [Station(0.0, 2.0, Airfoil.naca4("0030"), twist=20.0, pitch_axis=0.3),
                Station(2.0, 1.6, Airfoil.naca4("2424"), twist=10.0, pitch_axis=0.3),
                Station(6.0, 0.8, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.006, spar_cap_thickness=0.02, shear_web_thickness=0.008,
                         pitch_axis=0.3, trailing_edge="pinch")


def _runs(geo, z):
    graph = geo.section_at(z).shell_graph()
    return {r.name: np.asarray(r.points, float)[:, :2] for r in (*graph.loop, *graph.webs)}


def _distance_to_polyline(q, pts):
    a, b = pts[:-1], pts[1:]
    ab = b - a
    length2 = np.where((ab ** 2).sum(1) > 0.0, (ab ** 2).sum(1), 1.0)
    u = np.clip(((q[:, None, :] - a[None]) * ab[None]).sum(2) / length2[None], 0.0, 1.0)
    return np.linalg.norm(a[None] + u[..., None] * ab[None] - q[:, None, :], axis=2).min(1)


def _largest_offset(geo, z):
    """Largest distance from the field (patches through the station cuts) to the cut at z.

    The patch is a cubic in ``t`` through the run points, so it also bows off the cut's
    straight segments by their sagitta (about 0.2 mm here), well inside ``EPS``.
    """
    runs = _runs(geo, z)
    worst = 0.0
    for name, pts in runs.items():
        patch = PartitionPatch(geo, name, ZS, sampling="flag")
        q = np.array([patch(float(t), z)[:2] for t in np.linspace(0.0, 1.0, 101)])
        worst = max(worst, float(_distance_to_polyline(q, pts).max()))
    return worst


@pytest.mark.xfail(strict=True, reason="decision 0041: PartitionPatch resamples each run at n_t = 33 values of t, "
                                       "so at a station it leaves the builder's points by up to about 0.05 mm here")
@pytest.mark.parametrize("z", ZS)
def test_the_field_is_the_builder_at_its_stations(geo, z):
    """At a station every run point is the field at that point's own arc parameter."""
    for name, pts in _runs(geo, z).items():
        patch = PartitionPatch(geo, name, ZS, sampling="flag")
        field = np.array([patch(float(t), z)[:2] for t in run_t(pts)])
        assert np.abs(field - pts).max() <= 1e-9 * max(1.0, float(np.abs(pts).max())), name


@pytest.mark.xfail(strict=True, reason="decision 0041: the field is not yet refined to EPS on every line; "
                                       "section_at rebuilds and the patches interpolate (14 mm apart here)")
@pytest.mark.parametrize("z", PROBES)
def test_between_stations_the_field_is_within_eps_of_the_builder(geo, z):
    assert _largest_offset(geo, z) <= EPS


@pytest.mark.xfail(strict=True, raises=(ImportError, AttributeError),
                   reason="decision 0041: no public probe of the shell mesh yet (plan CR11)")
def test_a_probe_of_the_mesh_is_the_section_at_a_mesh_station():
    from implicit_geometry_kernel.mesh import probe  # noqa: F401
