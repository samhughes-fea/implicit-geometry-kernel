"""A blade's caps are absent where its windIO file gives them no width or no layer (BG-182).

Below a cap's first station, or where its arcs start and end at the same place, the
file says there is no cap. The cap window law then says so with an empty mapping,
and the section has no caps there: it does not fall back to the base layout's
caps, which would add a cap the design does not have.
"""

from collections import Counter

import numpy as np

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.windio_arc import cap_side_windows_fn_from_windio_structure
from implicit_geometry_kernel.mesh import shell_mesh

Z_OF_S = np.array([[0.0, 0.0], [1.0, 3.0]])
#: The span fraction where the synthetic file's cap layers begin (their thickness grid).
CAP_START_S = 0.4


def _stations():
    return [Station(0.0, 1.0, Airfoil.naca4("2418"), twist=10.0), Station(3.0, 0.7, Airfoil.naca4("2415"), twist=2.0)]


def _arc(lo_root, lo, hi):
    """Arcs on a grid from the root: zero width up to s 0.2 (start == end), then a cap."""
    return (
        {"grid": [0.0, 0.2, 0.3, 1.0], "values": [lo_root, lo_root, lo, lo]},
        {"grid": [0.0, 0.2, 0.3, 1.0], "values": [lo_root, lo_root, hi, hi]},
    )


def _structure():
    ss_start, ss_end = _arc(0.29, 0.22, 0.36)
    ps_start, ps_end = _arc(0.72, 0.64, 0.80)
    thickness = {"grid": [CAP_START_S, 1.0], "values": [0.01, 0.004]}
    return {
        "layers": [
            {"name": "spar_cap_ss", "start_nd_arc": ss_start, "end_nd_arc": ss_end, "thickness": thickness},
            {"name": "spar_cap_ps", "start_nd_arc": ps_start, "end_nd_arc": ps_end, "thickness": thickness},
        ]
    }


def _oml():
    return BladeGeometry(_stations(), "0A-LC-0R", 0.003, pitch_axis=0.3)


def test_the_window_law_says_no_cap_where_the_file_has_none():
    fn = cap_side_windows_fn_from_windio_structure(_structure(), _oml(), Z_OF_S)
    assert fn(0.1 * 3.0) == {}  # start == end: no width
    assert fn(0.35 * 3.0) == {}  # arcs give a width, but the layers start further out
    live = fn(0.7 * 3.0)
    assert set(live) == {"suction", "pressure"}
    assert all(hi > lo for lo, hi in live.values())


def _blade():
    fn = cap_side_windows_fn_from_windio_structure(_structure(), _oml(), Z_OF_S)
    return BladeGeometry(
        _stations(),
        "2B-CN-LC-0R",
        0.003,
        spar_cap_thickness=0.008,
        shear_web_thickness=0.004,
        pitch_axis=0.3,
        web_positions=(0.15, 0.6),
        cap_windows=fn,
    )


def test_a_section_has_no_caps_where_the_file_has_none():
    geo = _blade()
    for s in (0.0, 0.1, 0.35):
        assert not geo.section_at(s * 3.0).walls_of("cap"), s
    for s in (0.5, 1.0):
        assert len(geo.section_at(s * 3.0).walls_of("cap")) == 2, s


def test_the_shell_mesher_builds_caps_that_start_partway():
    parts = Counter(shell_mesh(_blade(), h=0.1).partition)
    assert any("cap" in p for p in parts)
