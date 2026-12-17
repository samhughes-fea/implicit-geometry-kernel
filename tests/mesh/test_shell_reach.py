"""Reach of a shell mesh's offsets (R11.22, plan RB9)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import medial_radii
from implicit_geometry_kernel.mesh import shell_medial_radii, shell_mesh

SKIN = 0.004
RADIUS = 0.5 - SKIN / 2.0  # skin mid-surface radius of the cylinder


def _naca():
    st = [Station(0.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
          Station(3.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3)]
    return BladeGeometry(st, "2D-F-LC-0R", SKIN, spar_cap_thickness=0.01, shear_web_thickness=0.005,
                         pitch_axis=0.3, trailing_edge="pinch")


@pytest.fixture(scope="module")
def cylinder():
    foil = Airfoil.ellipse(1.0)
    st = [Station(0.0, 1.0, foil, pitch_axis=0.5), Station(4.0, 1.0, foil, pitch_axis=0.5)]
    geo = BladeGeometry(st, "2D-F-LC-0R", SKIN, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.5, trailing_edge="pinch")
    return geo, shell_mesh(geo, h=0.1, method="partition")


def test_a_sharp_trailing_edge_bounds_the_inside_and_its_reach_falls_with_h():
    """The two skins meet at a pinched trailing edge, so the inside reach there is zero: the
    sample's reach is set by the nodes nearest the edge and halves with the mesh size."""
    geo = _naca()
    reach = []
    for h in (0.1, 0.05):
        mesh = shell_mesh(geo, h=h)
        m = shell_medial_radii(mesh, geo)
        x = mesh.nodes[m.index]
        assert np.all(m.partner_plus == -1)  # e3 points out of a convex foil: nothing outside
        i = int(np.argmin(m.minus))
        j = int(m.partner_minus[i])
        assert j >= 0 and x[i, 0] > 0.5  # the thinnest place is near the trailing edge ...
        assert np.sign(x[i, 1]) != np.sign(x[j, 1])  # ... bounded by the other skin
        m.check_offset(SKIN / 2.0)
        m.check_offset(-SKIN / 2.0)
        with pytest.raises(ValueError, match="medial axis"):
            m.check_offset(-1.5 * m.reach)
        reach.append(m.reach)
    assert reach[1] < 0.6 * reach[0]


def test_a_cylinder_skin_has_its_radius_inside(cylinder):
    geo, mesh = cylinder
    m = shell_medial_radii(mesh, geo)
    x = mesh.nodes[m.index]
    radial = np.c_[x[:, :2], np.zeros(len(x))]
    radial /= np.linalg.norm(radial, axis=1, keepdims=True)
    assert m.plus.min() > 1e3  # e3 points out: only round-off curvature along the span bounds it
    sample = medial_radii(x, radial)  # the nodes alone: their ring neighbours fix the ball
    assert np.all(np.isinf(sample.plus))
    np.testing.assert_allclose(sample.minus, RADIUS, rtol=1e-2)  # R11.17: node scatter on the ring
    assert np.all(m.minus <= m.focal_minus) and np.all(m.minus <= sample.minus.max() * (1.0 + 1e-2))
    m.check_offset(np.full(len(m), -SKIN / 2.0))


def test_webs_bound_the_skin_inside_when_sampled_together(cylinder):
    geo, mesh = cylinder
    skin = shell_medial_radii(mesh, geo)
    both = shell_medial_radii(mesh, geo, surfaces=("skin", "web"))
    assert both.reach < 0.25 * skin.reach
    with pytest.raises(ValueError, match="unknown surface kinds"):
        shell_medial_radii(mesh, geo, surfaces=("rib",))
