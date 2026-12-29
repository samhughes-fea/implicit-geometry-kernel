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


def test_base_corners_apart_in_x_still_split_at_the_pressure_corner():
    """BG-301: the mid ring's corners of an upright base were tens of micrometres apart
    in ``x`` on a finely sampled outline, more than the round-off tie, and the base went
    to the pressure side's wall when the suction corner was the further aft. The split is
    now the ring's vertex nearest the outline's own pressure corner, so the whole base is
    the suction side's however its corners or a bulge in it lie."""
    ring = np.array([[0.0, 0.0], [0.4, -0.2], [1.0, -0.15], [1.0, 0.0], [1.0, 0.15], [0.4, 0.2]])
    corner = np.array([1.003, -0.153])                         # the outline's, a half skin outside
    for dx in ((0.0, 0.0, 2e-5), (0.0, 0.0, 3e-3), (2e-5, 0.0, 0.0), (0.0, 0.02, 0.0)):
        for start in range(len(ring)):
            pts = ring.copy()
            pts[2:5, 0] += dx
            ss, ps = split_closed_ring_ss_ps(np.roll(pts, start, axis=0), corner)
            np.testing.assert_allclose(ss[0], pts[2], atol=1e-12)
            np.testing.assert_allclose(ps[-1], pts[2], atol=1e-12)
            assert len(ss) == 5 and len(ps) == 3


def test_a_ring_without_a_corner_keeps_its_furthest_aft_split():
    """BG-301: a closed outline has no corner of its own; its ring is still split at its
    furthest-aft point."""
    t = np.linspace(-np.pi / 2, np.pi / 2, 41)
    aft = np.column_stack([0.9 + 0.1 * np.cos(t), 0.1 * np.sin(t)])
    ring = np.vstack([[[0.0, 0.0], [0.4, -0.1]], aft, [[0.4, 0.1]]])
    ss, ps = split_closed_ring_ss_ps(ring)
    np.testing.assert_allclose(ss[0], [1.0, 0.0], atol=1e-12)


def test_blunt_base_wall_does_not_depend_on_the_number_of_points():
    """BG-301, issue 712: a 0.2 m upright base on a 2 m chord moved to the pressure
    side's wall at 481 aerofoil points."""
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    foil = Airfoil.naca4("2430").with_te_thickness(0.10, spacing="cosine")
    lengths = []
    for n in (161, 481):
        blade = BladeGeometry([Station(z, 2.0, foil, pitch_axis=0.35) for z in (0.0, 5.0)], "0A-LC-0R", 0.006,
                              pitch_axis=0.35, trailing_edge="pinch", n_airfoil_points=n)
        lengths.append({r.name: float(np.linalg.norm(np.diff(np.asarray(r.points)[:, :2], axis=0), axis=1).sum())
                        for r in blade.section_at(2.0).shell_graph().loop})
    assert lengths[0]["skin_suction_surface"] > lengths[0]["skin_pressure_surface"] + 0.15
    for key in lengths[0]:
        assert abs(lengths[0][key] - lengths[1][key]) < 0.01


def test_a_short_base_on_steep_surfaces_splits_at_its_own_corner():
    """BG-301: on a thick section the surfaces beside a short base face aft too, more
    than 45 degrees off the chord, and can be flat; the split stays at the base's own
    corner, not where an aft-facing arc ends down the pressure side."""
    ring = np.array([[0.0, 0.0], [0.5, -0.5], [0.85, -0.25], [1.0, -0.05], [1.0, 0.05], [0.85, 0.25], [0.5, 0.5]])
    for start in range(len(ring)):
        ss, ps = split_closed_ring_ss_ps(np.roll(ring, start, axis=0), np.array([1.004, -0.053]))
        np.testing.assert_allclose(ss[0], [1.0, -0.05], atol=1e-12)
        np.testing.assert_allclose(ps[-1], [1.0, -0.05], atol=1e-12)
