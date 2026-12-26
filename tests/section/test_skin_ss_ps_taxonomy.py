"""SS/PS skin solids and nested LE/bay/TE midline taxonomy."""

from __future__ import annotations

import numpy as np

from implicit_geometry_kernel.sdf.shapes.airfoil import AirfoilSDF
from implicit_geometry_kernel.section import (
    MultiCellSection,
)
from implicit_geometry_kernel.section.boundary.walls import emit_wall_solid_polygons
from implicit_geometry_kernel.section.boundary.labels import is_skin_label
from implicit_geometry_kernel.section.midlines.export import (
    build_shell_midline_strips,
)
from implicit_geometry_kernel.section.junctions.prepare import (
    prepare_shell_midline_junctions,
)
from implicit_geometry_kernel.section.cells.loops import (
    build_cell_wall_loops,
)
from implicit_geometry_kernel.section.walls.outer_skin import (
    OuterSkin,
    split_closed_ring_ss_ps,
)


def test_is_skin_label_ss_ps():
    assert is_skin_label("outer_skin")
    assert is_skin_label("skin_suction_surface")
    assert is_skin_label("skin_pressure_surface")
    assert not is_skin_label("shear_web_0")


def test_ss_ps_skin_areas_sum_near_full_annulus():
    from implicit_geometry_kernel.section.boundary.emitters import emit_outer_skin_polygon

    af = AirfoilSDF.from_naca("2412", n_points=120, chord=1.0)
    t = 0.005
    full = OuterSkin(af, t)
    sec = MultiCellSection.twin_web(
        af,
        skin_thickness=t,
        web_thickness=0.006,
        cap_height=(0.014, 0.012),
        structural_family="D",
        core_enabled=False,
    )
    polys = emit_wall_solid_polygons(sec)
    a_ss = float(polys["skin_suction_surface"].area)
    a_ps = float(polys["skin_pressure_surface"].area)
    a_full = float(emit_outer_skin_polygon(full).area)
    assert a_ss > 0.0 and a_ps > 0.0
    # Camber clip + half-plane overlap near LE/TE can leave a small mismatch.
    np.testing.assert_allclose(a_ss + a_ps, a_full, rtol=1e-6, atol=1e-9)


def test_twin_web_hierarchical_skin_arcs():
    af = AirfoilSDF.from_naca("2412", chord=1.0)
    sec = MultiCellSection.twin_web(
        af,
        skin_thickness=0.005,
        web_thickness=0.006,
        cap_height=(0.014, 0.012),
        structural_family="D",
        core_enabled=False,
    )
    raw = build_shell_midline_strips(sec, twist_rad=0.0)
    raw_skins = [s for s in raw if s.kind == "skin"]
    assert len(raw_skins) == 2
    # Asserted on the *raw* strips, which is now a guarantee the emit stage makes
    # rather than one `_ensure_ss_ps_skins` supplies a stage later. An SS/PS
    # half-ring is an open arc, so `closed` must be False here too â€” it used to be
    # True on both and was corrected downstream.
    assert {s.skin_side for s in raw_skins} == {"suction_surface", "pressure_surface"}
    assert all(not s.closed for s in raw_skins)

    topo = prepare_shell_midline_junctions(raw)
    skins = [s for s in topo if s.kind == "skin"]
    assert {s.skin_side for s in skins} == {"suction_surface", "pressure_surface"}
    # Twin-web: LE + bay_0 + TE per side â†’ 6 strips
    assert len(skins) == 6
    labels = {s.label for s in skins}
    assert "skin_suction_surface:leading_edge" in labels
    assert "skin_suction_surface:trailing_edge" in labels
    assert "skin_suction_surface:bay_0" in labels
    assert "skin_pressure_surface:leading_edge" in labels
    assert "skin_pressure_surface:trailing_edge" in labels
    assert "skin_pressure_surface:bay_0" in labels
    for s in skins:
        assert s.skin_side in ("suction_surface", "pressure_surface")
        assert s.skin_arc in ("leading_edge", "bay", "trailing_edge")
        if s.skin_arc == "bay":
            assert s.bay_index == 0
        else:
            assert s.bay_index is None

    loops = build_cell_wall_loops(topo)
    assert len(loops) == 3


def test_flat_trailing_edge_splits_at_one_corner():
    """BG-144: the two corners of a flat trailing edge are equally far aft, and round-off
    once chose between them, so the split jumped across the face from station to station."""
    ring = np.array([[0.0, 0.0], [0.4, -0.2], [1.0, -0.15], [1.0, 0.15], [0.4, 0.2]])
    for eps in (-1e-13, 0.0, 1e-13):
        for start in range(len(ring)):
            pts = ring.copy()
            pts[3, 0] += eps
            ss, ps = split_closed_ring_ss_ps(np.roll(pts, start, axis=0))
            np.testing.assert_allclose(ss[0], [1.0, -0.15], atol=1e-12)
            np.testing.assert_allclose(ps[-1], [1.0, -0.15], atol=1e-12)
            assert len(ss) == 4 and len(ps) == 3
