"""Closure checks for members as records in (s, a) (decision 0043).

Each web, cap, core, band and stringer is one record: its host, a span window with its
ends at crossings, its edges as arc positions in metres and its gauge from its stack.
Both doors compile to records, and the builder and every feasibility gate read the same
record. A catalogue preset compiled to records rebuilds the same cut.
"""

import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station


@pytest.mark.xfail(strict=True, raises=AttributeError, reason="decision 0043: no member records yet (plan G2)")
def test_a_catalogue_blade_compiles_to_member_records_that_rebuild_its_cuts():
    geo = BladeGeometry([Station(0.0, 1.0, Airfoil.naca4("2418"), pitch_axis=0.3),
                         Station(3.0, 0.7, Airfoil.naca4("2412"), pitch_axis=0.3)],
                        "2D-F-LC-0R", 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.004,
                        pitch_axis=0.3, trailing_edge="pinch")
    records = geo.members()
    assert {r.kind for r in records} >= {"web", "cap"}
