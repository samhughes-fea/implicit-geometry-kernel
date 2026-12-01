"""airfoil_morph="pchip": the aerofoil C1 in span through all stations (decision 0014, R3.20)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.structure import UnderSampledSpanLaw

CODES = ("0030", "0027", "1824", "2421", "2418", "2415", "2412")


def _blade(rule, codes=CODES, **kw):
    stations = [
        Station(float(z), 1.0 - 0.05 * z, Airfoil.naca4(c), twist=5.0 - z, pitch_axis=0.3)
        for z, c in enumerate(codes)
    ]
    return BladeGeometry(
        stations, "2D-F-LC-0R", 0.004,
        spar_cap_thickness=0.008, shear_web_thickness=0.004, pivot_fraction=0.3, airfoil_morph=rule, **kw,
    )


@pytest.fixture(scope="module")
def blades():
    return _blade("auto"), _blade("pchip")


def _upper(geo, z):
    return np.asarray(geo.interpolate(z)[4][1], float)


def _slope(geo, z, e=1e-6):
    return (_upper(geo, z + e) - _upper(geo, z - e)) / (2.0 * e)


def test_stations_are_reproduced_exactly(blades):
    _auto, geo = blades
    x = geo.interpolate(0.0)[4][0]
    for z, code in enumerate(CODES):
        foil = Airfoil.naca4(code)
        _c, _t, _p, _o, (_x, u, lo) = geo.interpolate(float(z))
        assert np.abs(u - foil.surface("upper", x)).max() == 0.0
        assert np.abs(lo - foil.surface("lower", x)).max() == 0.0


def test_surface_is_c1_across_stations(blades):
    auto, geo = blades
    for z in (1.0, 3.0, 5.0):
        jump_pchip = np.abs(_slope(geo, z - 1e-3) - _slope(geo, z + 1e-3)).max()
        jump_auto = np.abs(_slope(auto, z - 1e-3) - _slope(auto, z + 1e-3)).max()
        assert jump_pchip < 1e-3
        assert jump_auto > 10.0 * jump_pchip


def test_analytic_slope_matches_finite_difference(blades):
    _auto, geo = blades
    morph = geo._pchip_morph()
    du, _dl = morph.surfaces([2.37], order=1)
    assert np.abs(du[0] - _slope(geo, 2.37)).max() < 1e-6


def test_no_overshoot_past_the_stations(blades):
    _auto, geo = blades
    morph = geo._pchip_morph()
    zs = np.linspace(0.0, 6.0, 241)
    up, lo = morph.surfaces(zs)
    k = np.clip(np.searchsorted(morph.z, zs, side="right") - 1, 0, len(morph.z) - 2)
    lo_bound = np.minimum(morph.upper[k], morph.upper[k + 1])
    hi_bound = np.maximum(morph.upper[k], morph.upper[k + 1])
    assert np.all(up >= lo_bound - 1e-12) and np.all(up <= hi_bound + 1e-12)


def test_interpolate_many_matches_interpolate(blades):
    _auto, geo = blades
    zs = [0.3, 2.5, 3.0, 5.9]
    many = geo.interpolate_many(zs)
    for i, z in enumerate(zs):
        _c, _t, _p, _o, (_x, u, lo) = geo.interpolate(z)
        assert np.abs(many[5][i] - u).max() < 1e-15
        assert np.abs(many[6][i] - lo).max() < 1e-15


def test_recorded_and_sections_build(blades):
    _auto, geo = blades
    assert geo.span_law_interp["airfoil"] == "pchip"
    assert {r.name for r in geo.span_sampling_reports} >= {"airfoil t/c", "airfoil TE gap / c"}
    assert geo.section_at(2.5).shell_graph().loop
    assert geo.validate() == []


def test_two_stations_is_the_linear_blend():
    lin = _blade("linear", codes=("0018", "0012"))
    cub = _blade("pchip", codes=("0018", "0012"))
    assert np.abs(_upper(lin, 0.4) - _upper(cub, 0.4)).max() < 1e-15


def test_sparse_thickness_is_refused_or_flagged():
    # A thickness peak in the middle that its neighbours cannot predict.
    codes = ("0012", "0012", "0040", "0012", "0012")
    with pytest.raises(UnderSampledSpanLaw, match="airfoil t/c"):
        _blade("pchip", codes=codes)
    geo = _blade("pchip", codes=codes, span_sampling="flag")
    assert any("airfoil t/c" in m for m in geo.validate())


def test_bay_rules_refuse_pchip_directly():
    from implicit_geometry_kernel.blade.loft.loft_tables import _morph_surfaces

    foil = Airfoil.naca4("0012")
    with pytest.raises(ValueError, match="pchip"):
        _morph_surfaces(foil, foil, 0.5, np.linspace(0, 1, 5), "pchip")


def test_partition_mesher_takes_the_span_sagitta_stations(monkeypatch):
    import importlib

    pm = importlib.import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")

    geo = _blade("pchip")
    real = pm._freeze_sagitta
    calls = []

    def spy(g, zs, h, fraction):
        out, inserted = real(g, zs, h, fraction)
        calls.append(len(out))
        return tuple(sorted(set(out) | {2.345})), inserted

    monkeypatch.setattr(pm, "_freeze_sagitta", spy)
    mesh = pm.partition_mesh(geo, h=0.3)
    assert calls and any(abs(z - 2.345) < 1e-9 for z in mesh.stations)
    explicit = pm.partition_mesh(geo, h=0.3, zs=[0.0, 3.0, 6.0])
    assert len(calls) == 1 and not any(abs(z - 2.345) < 1e-9 for z in explicit.stations)
