"""The "green" property backend: Green's theorem on tagged label boundaries (R7.20)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, resolve_system_type
from implicit_geometry_kernel.section.properties.backend import props_backend_from_env
from implicit_geometry_kernel.section.spec import SectionGeometry, SectionOptions, SectionSpec

CHORD = 2.0
SKINS = ("skin_pressure_surface", "skin_suction_surface")


def _run(n: int, backend: str, layout: str = "2D-F-LC-0R", twist: float = 0.0):
    af = Airfoil.naca4("2418").to_sdf(chord=CHORD, n=n, spacing="uniform")
    spec = SectionSpec.from_kwargs(resolve_system_type(layout), af, skin_thickness=0.008,
                                   spar_cap_thickness=0.03, shear_web_thickness=0.015, twist_rad=twist)
    return SectionGeometry(spec, SectionOptions(outputs=("properties",), props_backend=backend)).execute().get_results()


def _worst(props, ref, q):
    keys = [k for k in ref if ref[k]["area"] > 0.0]
    return max(abs(props[k][q] / ref[k][q] - 1.0) for k in keys)


@pytest.fixture(scope="module")
def reference():
    return _run(4001, "hybrid").properties_map


@pytest.mark.parametrize("n", [161, 321])
def test_green_converges_faster_than_the_polygon(reference, n):
    poly = _run(n, "hybrid").properties_map
    green = _run(n, "green").properties_map
    for q in ("area", "Iyy"):
        assert _worst(green, reference, q) < 0.5 * _worst(poly, reference, q)
    assert _worst(green, reference, "Ixx") < _worst(poly, reference, "Ixx")
    assert _worst(green, reference, "area") < (4e-4 if n == 161 else 1e-4)


def test_coarse_leading_edge_is_not_a_corner(reference):
    # At 81 points per side a uniformly sampled NACA leading edge turns by about
    # 47 degrees, above the old 45-degree corner angle; at 75 it stays smooth.
    poly = _run(81, "hybrid").properties_map
    green = _run(81, "green").properties_map
    assert _worst(green, reference, "area") < 0.6 * _worst(poly, reference, "area")
    assert _worst(green, reference, "area") < 1.5e-3


@pytest.mark.parametrize("layout,twist", [("2D-CN-LC-0R", 0.0), ("2C-CN-LC-0R", 0.0), ("2D-F-LC-0R", 0.25)])
def test_green_is_as_close_as_hybrid_to_a_dense_reference(layout, twist):
    """Numerics check of the Green backend (R7.20) against the polygon backend on a dense outline.

    A sampled outline is off by ``C / n**2``, so a cap's area at 161 points is off by 4/3 of
    its own change from 161 to 321 points: the least any backend can be held to there. At
    321 points the cap is held to 2e-5 of its area.
    """
    ref = _run(2001, "hybrid", layout, twist).properties_map
    hy = _run(161, "hybrid", layout, twist)
    gr = _run(161, "green", layout, twist)
    fine = _run(321, "green", layout, twist).properties_map
    assert set(gr.properties_map) == set(hy.properties_map)
    assert gr.properties_meta.backend == "green"
    residual = set(gr.properties_meta.residual_labels or ())
    # the two skins meet at the nose, the point of the outline furthest forward, which moves
    # with the sampling alike in both backends (about 0.5 mm of wall from 161 points to 2001):
    # one skin gains what the other loses, so the two are compared together
    hy_map, gr_map, ref = (_skins_together(m) for m in (hy.properties_map, gr.properties_map, ref))
    total_g = total_h = 0.0
    for k, h in hy_map.items():
        g, r = gr_map[k], ref[k]
        if not h["area"] > 0.0:
            continue
        if k in residual:
            assert g == h  # residual labels stay on the quadtree
            continue
        err_g, err_h = abs(g["area"] / r["area"] - 1.0), abs(h["area"] / r["area"] - 1.0)
        limit = 2e-5
        if k.startswith("spar_cap"):
            limit = max(limit, 4.0 / 3.0 * abs(fine[k]["area"] - g["area"]) / r["area"])
            assert abs(fine[k]["area"] / r["area"] - 1.0) <= 2e-5, k
        assert err_g <= max(1.5 * err_h, limit), k
        scale = np.sqrt(r["Ixx"] * r["Iyy"])
        for q in ("Ixx", "Iyy", "Ixy"):
            e_g, e_h = abs(g[q] - r[q]) / scale, abs(h[q] - r[q]) / scale
            assert e_g <= 3.0 * e_h + 5e-4, (k, q)
            total_g += e_g
            total_h += e_h
    assert total_g < 0.5 * total_h


def _skins_together(props):
    """The map with the two skins as one entry: their areas and second moments added."""
    out = {k: v for k, v in props.items() if k not in SKINS}
    out["skins"] = {q: sum(props[k][q] for k in SKINS) for q in ("area", "Ixx", "Iyy", "Ixy")}
    return out


def test_green_backend_selected_by_environment(monkeypatch):
    for alias in ("green", "boundary", "green_theorem"):
        monkeypatch.setenv("IGK_PROPS_BACKEND", alias)
        assert props_backend_from_env() == "green"
