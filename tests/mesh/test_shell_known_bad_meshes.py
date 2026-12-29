"""Two faults a shell mesh shows on a tapered blade, and what cures each (bug log BG-277, BG-278).

The blade is made up: NACA 00xx sections, a chord that shrinks to a third, and a skin that loses a third
of its thickness at one station. The bug log tells how to recognise each fault; these tests hold the signs,
the causes and the cures it states, so that a change to any of them shows here.
"""
from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import column_shell_mesh, shell_mesh
from implicit_geometry_kernel.mesh.quality import class_quality

SPAN, END, H = 0.6, 0.35, 0.03
THICK, THIN = 0.003, 0.002


def _naca(t: float, n: int = 60) -> Airfoil:
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n)))
    y = 5.0 * t * (0.2969 * np.sqrt(x) - 0.126 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    return Airfoil(np.vstack([np.c_[x, y][::-1], np.c_[x, -y][1:]]), name="made-up")


def _skin(z, *_):
    return THIN if z >= END else THICK


def _blade(**trailing_edge) -> BladeGeometry:
    stations = [Station(z, 0.3 - 0.35 * z, _naca(0.2), twist=0.0, pitch_axis=0.3) for z in np.linspace(0.0, SPAN, 4)]
    return BladeGeometry(stations, "2D-F-LC-0R", skin_thickness=_skin, spar_cap_thickness=0.003,
                         shear_web_thickness=0.003, pitch_axis=0.3, n_airfoil_points=80, **trailing_edge)


PINCH = {"trailing_edge": "pinch"}
MEDIAL = {"trailing_edge": "medial", "trailing_edge_ply_thickness": 0.00025}


def _rows(h: float) -> list[float]:
    return sorted({*np.linspace(0.0, SPAN, round(SPAN / h) + 1).round(9).tolist(), END})


def _classes(mesh) -> dict:
    return {q.name: q for q in class_quality(mesh)}


def _meeting_line(mesh) -> tuple[np.ndarray, np.ndarray]:
    """Slope in each bay of the line on which the two skins meet, and of the mesh's aft edge, against the taper."""
    nodes, rows = np.asarray(mesh.nodes, float), np.asarray(mesh.stations, float)
    aft_panel = {n for name, e in zip(mesh.partition, mesh.elements)
                 if name == "skin_suction_surface:trailing_edge" for n in e}
    out = []
    for members in (sorted(aft_panel), range(len(nodes))):
        x = nodes[list(members)]
        aft = np.array([x[np.isclose(x[:, 2], z, rtol=0.0, atol=1e-9), 0].max() for z in rows])
        slope = np.diff(aft) / np.diff(rows)
        out.append(slope - np.median(slope))
    return out[0], out[1]


def test_the_default_mesh_has_sheared_quads_only_where_a_column_count_changes():
    by = _classes(shell_mesh(_blade(**PINCH), h=H))
    assert by["plain"].over_30_degrees == 0
    assert by["in_change"].over_30_degrees > 0  # BG-277 is open: a cure in the defaults ends this line


@pytest.mark.parametrize("zs", [None, _rows(H)], ids=["own rows", "even rows"])
def test_one_column_count_along_the_span_has_no_sheared_quad(zs):
    by = _classes(column_shell_mesh(_blade(**PINCH), h=H, zs=zs, counts="span"))
    assert "in_change" not in by and "beside_change" not in by
    assert by["plain"].over_30_degrees == 0


def test_rows_that_close_in_with_the_chord_do_not_cure_sheared_quads():
    span = np.linspace(0.0, SPAN, 201)
    per_metre = 1.0 / (0.3 - 0.35 * span)  # rows per metre, so that the pitch falls with the chord
    count = np.r_[0.0, np.cumsum(0.5 * (per_metre[1:] + per_metre[:-1]))]
    zs = sorted({*np.interp(np.linspace(0.0, count[-1], 21), count, span).round(9).tolist(), END})
    by_width, by_span = (_classes(column_shell_mesh(_blade(**PINCH), h=H, zs=zs, counts=c)) for c in ("width", "span"))
    assert by_width["in_change"].over_30_degrees > 0
    assert "in_change" not in by_span and by_span["plain"].over_30_degrees == 0


@pytest.mark.parametrize("trailing_edge", [PINCH, MEDIAL], ids=["pinch", "medial"])
def test_the_line_where_the_skins_meet_jumps_aft_at_a_ply_end(trailing_edge):
    """The jump is the thickness lost over twice the sine of the half angle, on either treatment (R9.50)."""
    half_angle = np.arctan(-5.0 * 0.2 * (0.5 * 0.2969 - 0.126 - 2 * 0.3516 + 3 * 0.2843 - 4 * 0.1036))
    jumps, edges = [], []
    for h in (H, 0.5 * H):
        mesh = column_shell_mesh(_blade(**trailing_edge), h=H, zs=_rows(h))
        meeting, edge = _meeting_line(mesh)
        bay = int(np.argmax(np.abs(meeting)))
        length = float(np.diff(mesh.stations)[bay])
        assert mesh.stations[bay + 1] == pytest.approx(END, abs=1e-9)
        # a wedge's shift; the aerofoil's own curvature over the skin's depth is the rest
        shift = (THICK - THIN) / (2.0 * np.sin(half_angle))
        assert meeting[bay] * length == pytest.approx(shift, rel=0.05)  # R9.29, a wedge
        jumps.append(np.degrees(np.arctan(abs(meeting[bay]))))
        edges.append(np.max(np.abs(edge)))
        assert _classes(mesh)["plain"].step_max > 0.9 * np.degrees(np.arctan(abs(meeting[bay])))
    assert jumps[1] > 1.5 * jumps[0]  # a finer mesh resolves the same jump in a shorter bay
    straight = trailing_edge is MEDIAL
    assert all((e < 1e-4) == straight for e in edges)  # slope; the bond keeps the mesh's own aft edge straight (R9.50)


def test_a_skin_that_thins_over_a_length_has_no_step(monkeypatch):
    def ramp(z, *_):
        return THICK - (THICK - THIN) * float(np.clip((z - END + 0.1) / 0.1, 0.0, 1.0))

    monkeypatch.setitem(globals(), "_skin", ramp)
    mesh = column_shell_mesh(_blade(**MEDIAL), h=H, zs=_rows(0.5 * H))
    assert _classes(mesh)["plain"].step_max < 1.0
