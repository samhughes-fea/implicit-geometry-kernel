"""Invariants that hold for any valid blade, on random generic blades (G6, plan RR5).

Hypothesis draws blades from the same generic family as the mesh fuzzer
(``test_mesh_invariants.py``): catalogue layouts, NACA aerofoils, chord, taper,
length, twist and pitch axis. For each, at a station of its blade field and between
two:

* **tiling**: the section's solid regions do not overlap (their union's area is the
  sum of their areas);
* **closure**: at a field station the probe's regions add to the builder's;
* **orientation**: each jet run's unit tangent points along increasing ``t``;
* **frames**: the ply-angle reference frame is orthonormal and right-handed;
* **inverse map**: ``locate`` returns the run, ``t``, ``z`` and offset of a point
  built from them;
* **digest stability**: the same inputs give the same geometry digest, and a rebuilt
  blade gives the digest again.

The short run is derandomized and small, so every pull request runs the same few
blades; ``IGK_FUZZ=1`` runs the long one, which CI's ``fuzz`` workflow does on a
fixed seed.
"""

from __future__ import annotations

import os

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe
from implicit_geometry_kernel.blade.digest import geometry_digest

hypothesis = pytest.importorskip("hypothesis")
shapely = pytest.importorskip("shapely")
from hypothesis import HealthCheck, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

_blades = st.fixed_dictionaries({
    "code": st.sampled_from(["2D-F-LC-0R", "2D-CN-LC-0R", "3D-F-PA-10R", "5D-F-LE-0R", "3D-F-LE-10R"]),
    "root_digits": st.sampled_from(["0018", "0024", "2418", "4421"]),
    "tip_digits": st.sampled_from(["0012", "2412", "4412"]),
    "root": st.floats(0.6, 1.5),
    "taper": st.floats(0.5, 1.0),
    "length": st.floats(2.0, 6.0),
    "twist": st.floats(-10.0, 10.0),
    "pivot": st.floats(0.25, 0.4),
})


def _blade(p):
    stations = [
        Station(0.0, p["root"], Airfoil.naca4(p["root_digits"]), twist=p["twist"], pitch_axis=p["pivot"]),
        Station(p["length"], p["root"] * p["taper"], Airfoil.naca4(p["tip_digits"]), twist=0.0, pitch_axis=p["pivot"]),
    ]
    return BladeGeometry(stations, p["code"], 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=p["pivot"], trailing_edge="pinch")


def _check(p, frac):
    geo = _blade(p)
    field = BladeField(geo)
    stations = list(field.report.stations)
    z_station = stations[len(stations) // 2]
    z_between = p["length"] * frac

    # tiling: no two solid regions overlap
    regions = geo.section_at(z_between).solid_regions()
    polys = [shapely.from_wkb(r.polygon.wkb) for r in regions]
    total = sum(poly.area for poly in polys)
    assert shapely.union_all(polys).area == pytest.approx(total, rel=1e-9)

    # closure: at a field station the probe's regions are the builder's
    builder = sum(r.area for r in geo.section_at(z_station).solid_regions())
    assert sum(r.area for r in probe(field, z_station).regions()) == pytest.approx(builder, rel=1e-9)

    jet = probe(field, z_between)
    for name, run in jet.runs.items():
        # orientation: unit tangents along increasing t
        np.testing.assert_allclose(np.linalg.norm(run.tangent, axis=1), 1.0, atol=1e-12)
        step = np.diff(run.points, axis=0)
        assert np.all(np.einsum("ij,ij->i", step, run.tangent[:-1]) > 0.0), name
        # frames: orthonormal, right-handed
        R = field.reference_frame(name, np.linspace(0.1, 0.9, 5), jet.z)
        np.testing.assert_allclose(np.einsum("nij,nkj->nik", R, R), np.broadcast_to(np.eye(3), R.shape), atol=1e-12)
        np.testing.assert_allclose(np.linalg.det(R), 1.0, atol=1e-12)

    # inverse map
    names = list(jet.runs)
    pts, cases = [], []
    for i, name in enumerate(names):
        t, off = 0.15 + 0.7 * ((i * 0.37) % 1.0), 1e-3 * (-1) ** i
        X, xt, xz = field._tangents(name, t, jet.z)
        N = np.cross(xt, xz)
        pts.append(X + off * N / np.linalg.norm(N))
        cases.append((name, t, off))
    loc = field.locate(np.array(pts))
    for (name, t, off), run, lt, lz, ln in zip(cases, loc.run, loc.t, loc.z, loc.n):
        assert run == name
        assert lt == pytest.approx(t, abs=1e-7) and lz == pytest.approx(jet.z, abs=1e-7)
        assert ln == pytest.approx(off, abs=1e-9)

    # digest stability
    zs = stations[:3]
    assert geometry_digest(geo, zs) == geometry_digest(geo, zs) == geometry_digest(_blade(p), zs)


@settings(max_examples=4, deadline=None, derandomize=True, suppress_health_check=[HealthCheck.too_slow])
@given(p=_blades, frac=st.floats(0.1, 0.9))
def test_generic_blades_keep_their_invariants(p, frac):
    _check(p, frac)


@pytest.mark.skipif(not os.environ.get("IGK_FUZZ"), reason="long fuzz run: set IGK_FUZZ=1")
@settings(max_examples=40, deadline=None, suppress_health_check=[HealthCheck.too_slow])
@given(p=_blades, frac=st.floats(0.05, 0.95))
def test_generic_blades_keep_their_invariants_long(p, frac):
    _check(p, frac)
