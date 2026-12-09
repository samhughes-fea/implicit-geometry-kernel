"""V check of the medial trailing edge against the exact solid (decision 0030, TE5; BG-081).

The shell graph of a ``trailing_edge="medial"`` section, read as thin walls (skin runs
clipped to their available depth, the bond at its node thickness), must give the
section moments of the exact solid: the outer mould line minus its inward offset by
the skin gauge. A blunt face taller than the skin but lower than the two skins
together is the case BG-081 got wrong.
"""

import warnings

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import trailing_edge_measures
from implicit_geometry_kernel.geos import Polygon, dumps, lib, loads

MITRE = 2


def _ring_moments(xy):
    x, y = xy[:, 0], xy[:, 1]
    x1, y1 = np.roll(x, -1), np.roll(y, -1)
    cr = x * y1 - x1 * y
    return np.array([cr.sum() / 2, ((x + x1) * cr).sum() / 6, ((y + y1) * cr).sum() / 6,
                     ((x * x + x * x1 + x1 * x1) * cr).sum() / 12,
                     ((y * y + y * y1 + y1 * y1) * cr).sum() / 12])


def _polygons(g):
    if g is None or g.is_empty:
        return []
    if isinstance(g, Polygon):
        return [g]
    return [p for p in getattr(g, "geoms", []) if isinstance(p, Polygon)]


def _solid_moments(oml: Polygon, t: float):
    inner = loads(lib.buffer(dumps(oml), -t, join_style=MITRE))
    solid = loads(lib.difference(dumps(oml), dumps(inner)))
    out = np.zeros(5)
    for p in _polygons(solid):
        e = _ring_moments(np.asarray(p.exterior.coords)[:-1])
        out += np.sign(e[0]) * e
        for r in p.interiors:
            i = _ring_moments(np.asarray(r.coords)[:-1])
            out -= np.sign(i[0]) * i
    return out


def _wall_moments(pts, thick):
    a, b = pts[:-1], pts[1:]
    d = b - a
    L = np.linalg.norm(d, axis=1)
    m = 0.5 * (a + b)
    c2 = (d[:, 0] / np.maximum(L, 1e-30)) ** 2
    s2 = 1.0 - c2
    A = thick * L
    return np.array([A.sum(), (A * m[:, 0]).sum(), (A * m[:, 1]).sum(),
                     (A * m[:, 0] ** 2 + A * L ** 2 * c2 / 12 + thick ** 3 * L * s2 / 12).sum(),
                     (A * m[:, 1] ** 2 + A * L ** 2 * s2 / 12 + thick ** 3 * L * c2 / 12).sum()])


def _central(M):
    A, Sx, Sy, Ixx, Iyy = M
    return np.array([A, Ixx - Sx ** 2 / A, Iyy - Sy ** 2 / A])


def _shell_moments(geo, z, t):
    graph = geo.section_at(z).shell_graph()
    out = np.zeros(5)
    for run in list(graph.runs()) + list(graph.branches):
        p = np.asarray(run.points)[:, :2]
        if run.kind == "core" or len(p) < 2:
            continue
        if run.node_thickness_m:
            w = np.asarray(run.node_thickness_m)
        elif run.available_depth_m:
            w = np.minimum(t, np.asarray(run.available_depth_m))
        else:
            w = np.full(len(p), run.thickness)
        out += _wall_moments(p, 0.5 * (w[:-1] + w[1:]))
    return _central(out)


def _blunt_blade(t):
    # NACA 2424 with a 40 mm face on a 2 m chord
    af = Airfoil.naca4("2424").with_te_thickness(0.02, spacing="cosine")
    stations = [Station(0.0, 2.0, af, pitch_axis=0.35), Station(1.0, 2.0, af, pitch_axis=0.35)]
    return BladeGeometry(stations, "0A-LC-0R", t, pitch_axis=0.35, trailing_edge="medial")


def _errors(geo, t, z=0.5):
    c, _, _, _, (x, yu, yl) = geo.interpolate(z)
    ring = np.vstack([np.column_stack([x, yu])[::-1], np.column_stack([x, yl])[1:]]) * c
    exact = _central(_solid_moments(Polygon(ring), t))
    return _shell_moments(geo, z, t) / exact - 1.0


@pytest.mark.parametrize("t", [0.012, 0.02, 0.025])
def test_a_blunt_face_taller_than_one_skin_is_a_closure_and_matches_the_solid_bg081(t):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        geo = _blunt_blade(t)
        m = trailing_edge_measures(geo, 0.5)
        assert m.closure and m.margin == pytest.approx(m.face_height - 0.5 * m.required_depth)
        # EA, EI edge, EI flap within 0.2 % of the exact solid (was +2.5 % EI edge at 20 mm)
        assert np.all(np.abs(_errors(geo, t)) < 2e-3)


def test_a_face_the_mid_ring_pinches_off_is_a_bond_within_one_percent():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        geo = _blunt_blade(0.05)
        assert trailing_edge_measures(geo, 0.5).bond
        assert np.all(np.abs(_errors(geo, 0.05)) < 1e-2)
