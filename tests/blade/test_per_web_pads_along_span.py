"""Spar-cap pads at each web along a blade whose aft web nears the trailing edge (BG-241, BG-244)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import BladeGeometry
from implicit_geometry_kernel.blade.concepts import BladeConcept
from tests.test_shell_topology import _09_stations

_SIZE = 0.6
_CAP = 0.008 * _SIZE


@pytest.fixture(scope="module")
def blade() -> BladeGeometry:
    # three webs anchored from the leading edge: the aft ones run into the shallow part of
    # the cavity as the chord shortens along the span
    stations = _09_stations()
    return BladeGeometry.from_concept(
        BladeConcept("3C-F-LE-0R"), stations, 0.004 * _SIZE, spar_cap_thickness=_CAP,
        shear_web_thickness=0.004 * _SIZE,
        pitch_axis=([s.z for s in stations], [s.pitch_axis for s in stations]),
        trailing_edge_ply_thickness=1e-3)


def _caps(blade: BladeGeometry, z: float):
    return blade.section_at(z).walls_of("cap")


def test_a_pad_that_has_run_out_stays_out_along_the_span_bg241(blade) -> None:
    # past 9.6 m the aft pad's band reaches beyond the end of the cavity and its centre has
    # no room for the caps: the pad came back, a few micrometres thick, wherever the last
    # sample that still found a cavity had an allowance above zero
    counts = [len(_caps(blade, z)) for z in (9.6, 9.625, 9.63, 9.65, 9.655, 9.825, 9.83, 9.85)]
    assert counts == [2] * len(counts)


def test_a_pad_thinning_towards_its_run_out_leaves_the_other_pads_their_height_bg244(blade) -> None:
    # at 9.5 m the aft pad is thinned to fit its band (R10.11); the pad at the forward web
    # has room for its whole height and keeps it
    thickness = sorted(float(w.thickness) for w in _caps(blade, 9.5))
    assert len(thickness) == 4
    assert thickness[2:] == pytest.approx([_CAP, _CAP], rel=1e-12)
    assert thickness[0] == pytest.approx(thickness[1], rel=1e-12)
    assert 0.1 * _CAP < thickness[1] < 0.5 * _CAP


def test_the_cap_material_falls_steadily_as_the_aft_pad_runs_out_bg244(blade) -> None:
    # the caps' area took its smallest pad's height everywhere, so it fell by four fifths
    # between 9.2 m and 9.5 m and came back at 9.6 m, where the aft pad is gone
    def area(z: float) -> float:
        return sum(float(w.thickness) * float(np.linalg.norm(np.diff(w.points[:, :2], axis=0), axis=1).sum())
                   for w in _caps(blade, z))

    areas = [area(z) for z in (9.2, 9.3, 9.4, 9.5, 9.6, 9.7)]
    assert all(b < a for a, b in zip(areas, areas[1:]))
    assert areas[-1] > 0.4 * areas[0]
