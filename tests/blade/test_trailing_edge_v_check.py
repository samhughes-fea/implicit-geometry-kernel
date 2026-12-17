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


# Plan TE5: every regime a blade sweeps through, from the root cylinder to a sharp
# OML whose structure is truncated at two plies, against the exact solid.
def _foils():
    naca = Airfoil.naca4
    return {
        "cylinder": (Airfoil.ellipse(1.0), "cylindrical"),
        "round": (Airfoil.cylinder_to_airfoil(naca("2430"), 0.6), "blunt"),
        "flatback": (naca("2430").with_te_thickness(0.07, spacing="cosine"), "truncated"),
        "face": (naca("2424").with_te_thickness(0.02, spacing="cosine"), "truncated"),
        "thin_face": (naca("2418").with_te_thickness(0.004, spacing="cosine"), "truncated"),
        "sharp": (naca("2418"), "truncated"),
    }


def _blade(af, t, **kw):
    stations = [Station(0.0, 2.0, af, pitch_axis=0.35), Station(1.0, 2.0, af, pitch_axis=0.35)]
    kw.setdefault("trailing_edge", "medial")
    return BladeGeometry(stations, "0A-LC-0R", t, pitch_axis=0.35, **kw)


def _oml(geo, z=0.5):
    c, _, _, _, (x, yu, yl) = geo.interpolate(z)
    return Polygon(np.vstack([np.column_stack([x, yu])[::-1], np.column_stack([x, yl])[1:]]) * c)


def _behind(oml, ends):
    # the part of the OML behind the truncation cut (R6.22)
    (xa, ya), (xb, yb) = ends
    d = np.array([xb - xa, yb - ya])
    n = np.array([d[1], -d[0]]) / np.hypot(*d)
    n = n if n[0] > 0 else -n
    a, b, big = np.array([xa, ya]), np.array([xb, yb]), 100.0
    box = Polygon(np.array([a - d * big, b + d * big, b + d * big + n * big, a - d * big + n * big]))
    return loads(lib.intersection(dumps(oml), dumps(box))), loads(lib.difference(dumps(oml), dumps(box)))


@pytest.mark.parametrize("name", list(_foils()))
def test_each_regime_reports_its_shape_r6_23(name):
    af, shape = _foils()[name]
    m = trailing_edge_measures(_blade(af, 0.01), 0.5)
    assert m.structure_shape == shape
    assert m.regime == ("bond" if name in ("thin_face", "sharp") else "closure")


def test_a_sharp_oml_measured_at_zero_ply_thickness_ends_on_a_point():
    m = trailing_edge_measures(_blade(Airfoil.naca4("2418"), 0.01, trailing_edge_ply_thickness=0.0), 0.5)
    assert m.structure_shape == "point" and not m.truncated


@pytest.mark.parametrize("t", [0.004, 0.01, 0.02])
@pytest.mark.parametrize("name", list(_foils()))
def test_every_regime_matches_the_exact_solid(name, t):
    # EA, EI edge, EI flap of the medial shell graph against the OML minus its inward
    # offset: measured at most 9e-4 (the sharp OML at 4 mm, which is the sliver of R6.24)
    geo = _blade(_foils()[name][0], t)
    assert np.all(np.abs(_errors(geo, t)) < 1e-3)  # R6.9: the sliver behind the truncation point


@pytest.mark.parametrize("t_ply", [0.5e-3, 1e-3, 2e-3])
def test_the_sliver_behind_the_truncation_point_is_all_the_shell_loses_r6_24(t_ply):
    t = 0.004
    af = Airfoil.naca4("2418")
    geo = _blade(af, t, trailing_edge_ply_thickness=t_ply)
    m = trailing_edge_measures(geo, 0.5)
    assert m.structure_shape == "truncated"
    oml = _oml(geo)
    sliver, kept = _behind(oml, m.truncation_ends)
    # wedge half-angle of the last 2 % of chord
    xs = np.array([0.98, 1.0])
    su, sl = np.diff(af.surface("upper", xs)) / 0.02, np.diff(af.surface("lower", xs)) / 0.02
    alpha = 0.5 * abs(float(np.arctan(su[0]) - np.arctan(sl[0])))
    t_min = 2.0 * t_ply
    assert sliver.area == pytest.approx(t_min ** 2 / (4.0 * np.tan(alpha)), rel=2e-2)  # R6.9: curved surfaces near the edge
    shell = _shell_moments(geo, 0.5, t)
    full = _central(_solid_moments(oml, t))
    resolved = _central(_solid_moments(kept, t))
    assert shell[0] / full[0] - 1.0 == pytest.approx(-sliver.area / full[0], abs=2e-5)  # R6.9: first order in the sliver
    assert np.all(np.abs(shell / resolved - 1.0) < 1e-4)  # R6.9: the resolved solid
