"""The ply-angle reference frame of the blade field (decision 0046, plan CR16)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.frames import reference_frames


@pytest.fixture(scope="module")
def blade():
    st = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
          Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(st, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                        pitch_axis=0.3, trailing_edge="pinch")
    return geo, BladeField(geo)


def test_the_frame_is_orthonormal_with_e1_along_the_projected_axis(blade):
    _, field = blade
    name = field.run_names(1.7)[0]
    F = field.reference_frame(name, np.linspace(0.05, 0.95, 7), 1.7)
    np.testing.assert_allclose(np.einsum("nij,nkj->nik", F, F), np.broadcast_to(np.eye(3), F.shape), atol=1e-12)
    np.testing.assert_allclose(np.linalg.det(F), 1.0, atol=1e-12)
    # A straight axis: e1 is +z with its normal part removed, so it leans only by the taper.
    assert np.all(F[:, 0, 2] > 0.99)


def test_fibre_directions_turn_about_the_normal_and_need_an_angle(blade):
    _, field = blade
    name = field.run_names(1.0)[0]
    F = field.reference_frame(name, 0.4, 1.0)[0]
    np.testing.assert_allclose(field.fibre_direction(name, 0.4, 1.0, 0.0)[0], F[0], atol=1e-14)
    np.testing.assert_allclose(field.fibre_direction(name, 0.4, 1.0, np.pi / 2)[0], F[1], atol=1e-14)
    np.testing.assert_allclose(field.fibre_direction(name, 0.4, 1.0, np.pi / 4)[0] @ F[2], 0.0, atol=1e-14)
    with pytest.raises(TypeError):
        field.fibre_direction(name, 0.4, 1.0)  # no default angle: the angle is plybook's


def test_the_field_frame_is_the_mesh_laminate_frame(blade):
    """Closure: at skin nodes, the field's e1 and the mesh frame's e1 agree to the mesh's normal error.

    Every node inside the partition is compared. A node on the partition's end line is
    shared with the next partition, across the leading edge: the mesh's node frame there is
    the mean of both sides and the field's is this side's, and they differ by the turn of
    the surface over half an element (0.03 on this blade at any ``h``).
    """
    geo, field = blade
    mesh = shell_mesh(geo, h=0.2)
    part = "skin_suction_surface:leading_edge"
    rf = reference_frames(mesh, geo, partition=part, at="nodes")
    z = mesh.nodes[rf.node, 2]
    inner = rf.node[(z > 0.1) & (z < 3.9) & ~rf.fallback]  # off the root and the tip closure
    where = field.locate(mesh.nodes[inner])
    inside = (np.asarray(where.t) > 0.01) & (np.asarray(where.t) < 0.99)
    assert int(inside.sum()) >= 60
    rows = {int(n): i for i, n in enumerate(rf.node)}
    worst = 0.0
    for k in np.flatnonzero(inside):
        F = field.reference_frame(where.run[k], where.t[k], where.z[k])[0]
        e1 = rf.frame[rows[int(inner[k])], 0]
        worst = max(worst, float(np.linalg.norm(np.cross(F[0], e1))))
    assert worst < 2e-2
