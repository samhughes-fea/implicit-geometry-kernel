"""A web's span window on ``region_graph`` is part of the section, so every mesher follows it (BG-066)."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import replace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil
from implicit_geometry_kernel.blade.loft import BladeGeometry
from implicit_geometry_kernel.blade.stations import Station
from implicit_geometry_kernel.mesh import shell_mesh


def _blade(**kw) -> BladeGeometry:
    kw.setdefault("shear_web_thickness", 0.004)
    stations = [
        Station(0.0, 1.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(6.0, 0.6, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    return BladeGeometry(
        stations, "2D-F-LC-0R", 0.004, pitch_axis=0.3,
        spar_cap_thickness=0.012, **kw,
    )


def _windowed(geo: BladeGeometry, *windows) -> BladeGeometry:
    g = geo.region_graph
    geo.region_graph = replace(g, webs=tuple(replace(w, z0=a, z1=b) for w, (a, b) in zip(g.webs, windows)))
    return geo


def _web_spans(mesh) -> dict[str, tuple[float, float]]:
    zs: dict[str, list[float]] = defaultdict(list)
    nodes = np.asarray(mesh.nodes)
    for i, element in enumerate(mesh.elements):
        if mesh.surface[i] == "web":
            zs[mesh.name[i]].extend(nodes[list(element), 2])
    return {name: (min(v), max(v)) for name, v in zs.items()}


def _webs(cut) -> list[str]:
    return sorted(w.label for w in cut.walls if w.label.startswith("shear_web"))


def test_the_section_leaves_out_a_web_outside_its_window() -> None:
    geo = _windowed(_blade(), (None, None), (1.0, 4.0))
    assert _webs(geo.section_at(0.5)) == ["shear_web_0"]
    assert geo.section_at(0.5).dropped_web_indices == (1,)
    assert "outside_span_window" in geo.section_at(0.5).dropped_webs[0]
    for z in (1.0, 2.5, 4.0):
        assert _webs(geo.section_at(z)) == ["shear_web_0", "shear_web_1"]
    assert _webs(geo.section_at(4.5)) == ["shear_web_0"]


def test_the_partition_mesher_meshes_a_web_over_its_window_only() -> None:
    geo = _windowed(_blade(), (None, None), (1.0, 4.0))
    spans = _web_spans(shell_mesh(geo, h=0.5, strict=True))
    assert spans["shear_web_0"] == pytest.approx((0.0, 6.0))
    assert spans["shear_web_1"] == pytest.approx((1.0, 4.0))


def test_a_web_keeps_its_name_when_an_earlier_web_is_absent() -> None:
    geo = _windowed(_blade(web_x_from_pitch=(-0.1, 0.2)), (2.0, None), (None, 3.0))
    assert _webs(geo.section_at(1.0)) == ["shear_web_1"]
    assert _webs(geo.section_at(4.0)) == ["shear_web_0"]
    spans = _web_spans(shell_mesh(geo, h=0.5, strict=True))
    assert spans["shear_web_0"] == pytest.approx((2.0, 6.0))
    assert spans["shear_web_1"] == pytest.approx((0.0, 3.0))


def test_a_station_with_every_web_outside_its_window_has_no_web() -> None:
    geo = _windowed(_blade(), (4.0, None), (4.0, None))
    cut = geo.section_at(1.0)
    assert _webs(cut) == []
    assert cut.station_webs == 0
    assert not any(w.label.startswith("spar_cap") for w in cut.walls)
    spans = _web_spans(shell_mesh(geo, h=0.5, strict=True))
    assert spans["shear_web_0"][0] == pytest.approx(4.0)


def test_setting_region_graph_clears_the_cached_sections() -> None:
    geo = _blade()
    assert _webs(geo.section_at(0.5)) == ["shear_web_0", "shear_web_1"]
    _windowed(geo, (None, None), (1.0, 4.0))
    assert _webs(geo.section_at(0.5)) == ["shear_web_0"]


@pytest.mark.parametrize("windows", [((None, None), (1.0, 4.0)), ((2.0, None), (None, 3.0))])
def test_a_per_web_thickness_follows_its_web_when_another_is_absent(windows) -> None:
    """BG-070: a per-web thickness list is given for every web; an absent web takes its value with it."""
    geo = _windowed(_blade(web_x_from_pitch=(-0.1, 0.2), shear_web_thickness=(0.004, 0.006)), *windows)
    want = {"shear_web_0": 0.004, "shear_web_1": 0.006}
    for z in (0.5, 2.5, 5.0):
        webs = [w for w in geo.section_at(z).walls if w.label.startswith("shear_web")]
        assert webs
        for w in webs:
            assert w.thickness == pytest.approx(want[w.label])
    shell_mesh(geo, h=0.5, strict=True)
