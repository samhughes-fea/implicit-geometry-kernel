"""Point records of shell mesh nodes (plan CR8, decisions 0036, 0038)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe
from implicit_geometry_kernel.mesh import node_records, shell_mesh


@pytest.fixture(scope="module")
def prismatic():
    """One section, no twist, a straight axis: the span direction carries no curvature."""
    st = [Station(0.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3), Station(3.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3)]
    geo = BladeGeometry(st, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.01, shear_web_thickness=0.005,
                        pitch_axis=0.3, trailing_edge="pinch")
    mesh = shell_mesh(geo, h=0.1)
    return geo, mesh, node_records(mesh, geo)


def test_every_sheet_node_has_a_frame_and_curvatures(prismatic):
    _, mesh, rec = prismatic
    sheet = {int(k) for i, e in enumerate(mesh.elements) if mesh.surface[i] in ("skin", "web") for k in e}
    idx = np.array(sorted(sheet))
    assert np.all(np.isfinite(rec.frame[idx])) and np.all(np.isfinite(rec.mean[idx]))
    np.testing.assert_allclose(rec.s, mesh.nodes[:, 2], atol=1e-12)  # straight axis: s = z
    np.testing.assert_allclose(rec.area_ratio(0.0)[idx], 1.0)


def test_the_node_metric_is_the_section_metric_on_a_prismatic_blade(prismatic):
    """Closure: with no span curvature, det(1 - n S) at a skin node is the jet's 1 - n κ there.

    The node's curvature comes from the mesh patch, the jet's from the field's spline
    through the same builder points: two fits of one curve, which agree to under 1 %
    of the curvature term away from the run ends.
    """
    geo, mesh, rec = prismatic
    field = BladeField(geo)
    z = mesh.nodes[:, 2]
    k_station = np.unique(np.round(z, 9))
    zs = float(k_station[np.argmin(np.abs(k_station - 1.5))])
    jet = probe(field, zs)
    host = "skin_suction_surface:leading_edge"
    picks = [k for k in range(len(z)) if abs(z[k] - zs) < 1e-9 and rec.partition[k] == host]
    assert len(picks) >= 4
    n = 0.01
    for k in picks:
        where = field.locate(mesh.nodes[k], runs=[host])
        t = float(where.t[0])
        if not 0.1 < t < 0.9:
            continue
        point = jet.point_record(host, [t])
        assert rec.area_ratio(n)[k] == pytest.approx(point.metric(n)[0], abs=1e-2 * n * abs(point.curvature[0]) + 1e-6)  # R11.12: metric 1 + n kappa, mesh vs jet
