"""A leaning web whose side ends beside a spar cap's end corner (R14 Section 3.5, BG-303)."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import section_solid_mesh
from implicit_geometry_kernel.mesh.solid.face_feet import split_inner

WEB = 0.02


def _blade(lean: float, past: float):
    """A 3 m NACA 2430 box whose rear web leans by ``lean`` of its thickness; the caps end ``past`` it."""
    stations = [Station(z, 3.0, Airfoil.naca4("2430"), pitch_axis=0.3) for z in (0.0, 6.0)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.0025, 0.005, WEB, pitch_axis=0.3, web_positions=(0.25, 0.7),
                         web_tilt_deg=(0.0, np.degrees(np.arctan(lean * WEB / 0.54))),
                         cap_windows=((0.25, 0.7 + (0.0008 + past) / 3.0),) * 2, trailing_edge="pinch")


def _section(lean: float, past: float):
    return _blade(lean, past).section_at(3.0)


@pytest.mark.parametrize("lean, past", [(0.78, 0.0003), (0.78, 0.0013), (0.78, 0.0018), (0.78, 0.0023), (-0.78, 0.004)])
@pytest.mark.parametrize("rows, order", [(1, 2), (2, 1)])
def test_a_leaning_webs_side_ends_on_the_caps_end_bg303(lean, past, rows, order):
    """The side stood on the end face's outer corner, up to 1.5 mm out, and the web was up to 3 % too large."""
    cut = _section(lean, past)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mesh = section_solid_mesh(cut, regions="walls", order=order, rows_per_layer=rows)
    want: dict[str, float] = {}
    for r in cut.solid_regions():
        want[r.name] = want.get(r.name, 0.0) + float(r.area)
    got = mesh.region_areas()
    for name in ("shear_web_1", "spar_cap_suction_surface", "spar_cap_pressure_surface"):
        assert got[name] == pytest.approx(want[name], abs=2e-6)       # 2 mm2; the fault was 28 to 320


def test_the_core_beside_such_a_web_is_filled_bg303():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mesh = section_solid_mesh(_section(0.78, 0.0013))
    assert mesh.min_jacobians().min() > 0.0


def test_a_span_mesh_with_such_a_web_is_refused_and_not_returned_too_large_bg303():
    """``layered_solid_mesh`` still puts the side on the end face's outer corner: this web was 3 % too large with no error."""
    from implicit_geometry_kernel.mesh import layered_solid_mesh, shell_mesh

    for past, right in ((0.0013, False), (0.0023, True)):
        blade = _blade(0.78, past)
        shell = shell_mesh(blade, h=0.1, zs=[2.5, 3.0])
        if not right:
            with pytest.raises(ValueError, match="holds .* of region 'shear_web_1'"):
                layered_solid_mesh(blade, shell, order=1)
            continue
        volumes = layered_solid_mesh(blade, shell, order=1).region_volumes()
        web = sum(float(r.area) for r in blade.section_at(3.0).solid_regions() if r.name == "shear_web_1")
        assert volumes["shear_web_1"] == pytest.approx(0.5 * web, rel=1e-3)      # R14.3: 2 mm2 of a 10,800 mm2 web


def test_an_element_is_parted_at_the_feet_on_its_inner_edge():
    X = {0: (0.0, 0.0), 1: (3.0, 0.0), 2: (3.0, 1.0), 3: (0.0, 1.0), 4: (2.5, 1.0), 5: (2.0, 1.0), 6: (0.5, 1.0)}

    def area(ring):
        p = np.array([X[i] for i in ring])
        q = np.roll(p, -1, axis=0)
        return 0.5 * float(np.sum(p[:, 0] * q[:, 1] - q[:, 0] * p[:, 1]))

    parts = split_inner([0, 1, 2, 3], [6], [4, 5])
    assert len(parts) == 4 and min(area(p) for p in parts) > 0.0
    assert sum(area(p) for p in parts) == pytest.approx(3.0)
    assert sum(area(p) for p in split_inner([0, 2, 2, 3], [6], [4]) if len(set(p)) > 2) == pytest.approx(1.5)
