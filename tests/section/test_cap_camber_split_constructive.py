"""Constructive spar-cap solids must split on the cavity midline.

``cap_feasibility_clamp`` already samples ``camber_xy`` and the SDF SparCap path
honours it. CapWall recipes used by ``emit_wall_solid_polygons`` previously
omitted those samples, so constructive emission fell back to the chord line
``y=0`` and suction stole pressure-side material on cambered sections.
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.sdf.shapes.airfoil import AirfoilSDF
from implicit_geometry_kernel.section import (
    SectionGeometry,
    SectionOptions,
    SectionSpec,
    resolve_system_type,
)
from implicit_geometry_kernel.section.boundary.polygons import OPS
from implicit_geometry_kernel.section.boundary.walls import emit_wall_solid_polygons


@pytest.mark.parametrize("twist_deg", [0.0, 3.0])
def test_constructive_caps_follow_cavity_midline_not_y0(twist_deg: float) -> None:
    """Equal-height caps on NACA 2412 must not meet on y=0 with a 2.2x area skew.

    A made-up section, no real design: chord 0.140 m, skin 2.5 mm, caps 5.5 mm,
    webs 4.5 mm. Without the cavity midline the area ratio is 2.20 (measured).
    """
    chord = 0.140
    result = (
        SectionGeometry(
            SectionSpec.from_kwargs(
                resolve_system_type("2D-F-LC-0R"),
                AirfoilSDF.from_naca("2412", chord=chord),
                skin_thickness=0.0025,
                spar_cap_thickness=0.0055,
                shear_web_thickness=0.0045,
                twist_rad=float(np.deg2rad(twist_deg)),
            ),
            SectionOptions(outputs=("properties",)),
        )
        .execute()
        .get_results()
    )
    recipes = result.section.spar_cap_wall_recipes
    assert recipes["spar_cap_suction_surface"].camber_xy is not None
    assert recipes["spar_cap_pressure_surface"].camber_xy is not None

    polys = emit_wall_solid_polygons(result.section)
    su = polys["spar_cap_suction_surface"]
    pr = polys["spar_cap_pressure_surface"]
    assert not su.is_empty and not pr.is_empty
    assert OPS.intersection(su, pr).area < 1e-10

    # Pre-fix: ratio ~ 2.2 with the shared boundary pinned at y=0.
    ratio = float(su.area / pr.area)
    assert 0.75 <= ratio <= 1.35, f"camber split still skewed: area ratio={ratio:.3f}"

    if twist_deg == 0.0:
        cam = np.asarray(recipes["spar_cap_suction_surface"].camber_xy, dtype=float)
        cam_y = float(np.mean(cam[:, 1]))
        assert cam_y > 1e-4
        # Untwisted solids: suction sits above the midline, pressure below it.
        assert su.bounds[1] > 0.5 * cam_y
        assert pr.bounds[3] > 0.5 * cam_y
        assert abs(0.5 * (su.bounds[1] + pr.bounds[3]) - cam_y) < 1e-3
