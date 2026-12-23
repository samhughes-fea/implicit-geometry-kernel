"""Curvature contract for shell consumers (decision 0029, plan K3).

``element_curvature`` and ``node_curvature`` give signed principal curvatures,
a right-handed principal frame in the blade frame and the curvature tensor
``b``, measured against the patch normal or, with ``orient="mesh"``, against
each element's own normal (the sense a shell element's local frame uses).
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh.shell.fields import (
    element_curvature,
    element_normals,
    element_tz,
    node_curvature,
)
from implicit_geometry_kernel.mesh.shell.shell_mesh import shell_mesh

SKIN = 0.002
SKIN_LE = "skin_suction_surface:leading_edge"


def _round_blade(chord_of_z, zs):
    """A blade of circular sections (an ellipse aerofoil of thickness 1) centred on the pitch axis."""
    foil = Airfoil.ellipse(1.0)
    stations = [Station(float(z), float(chord_of_z(z)), foil, twist=0.0, pitch_axis=0.5) for z in zs]
    return BladeGeometry(stations, "2D-F-LC-0R", SKIN, spar_cap_thickness=SKIN, shear_web_thickness=SKIN,
                         pitch_axis=0.5, span_interp="pchip")


@pytest.fixture(scope="module")
def cylinder():
    geo = _round_blade(lambda z: 1.0, [0.0, 4.0])
    mesh = shell_mesh(geo, h=0.1, method="partition")
    return geo, mesh


@pytest.fixture(scope="module")
def sphere():
    # A zone of the unit sphere, 0.1 <= z <= 0.8, away from the equator where
    # the chord law has its extremum.
    geo = _round_blade(lambda z: 2.0 * np.sqrt(1.0 - z * z), np.linspace(0.1, 0.8, 15))
    mesh = shell_mesh(geo, h=0.1, method="partition")
    return geo, mesh


def _skin(mesh):
    return np.array([p.startswith("skin_") for p in mesh.partition])


def _interior(mesh, geo):
    """Skin elements away from their partition's ends.

    A run ends on a vertex the section inserted on a chord (a cap edge or a
    web foot), which moves the curvature of the last element or two by up to
    a few per cent (``blade.patch``); the contract is checked inside.
    """
    t, _ = element_tz(mesh, geo)
    inside = {k for k, origin in enumerate(mesh.node_origin) if origin == "transition"}
    plain = np.array([not inside & set(e) for e in mesh.elements])  # a count change's quads are not rectangles
    return _skin(mesh) & (t > 0.15) & (t < 0.85) & plain


def _outward(mesh, normal):
    """+1 where ``normal`` points away from the z axis, -1 where towards it."""
    nodes = np.asarray(mesh.nodes, float)
    c = np.array([nodes[list(e)].mean(axis=0) for e in mesh.elements])
    radial = c.copy()
    radial[:, 2] = 0.0
    return np.sign(np.einsum("ij,ij->i", normal, radial))


def test_mesh_orientation_follows_the_element_normals(cylinder):
    geo, mesh = cylinder
    c = element_curvature(mesh, geo, orient="mesh")
    assert "UNSET" not in set(c["kind"])
    assert np.all(np.einsum("ij,ij->i", c["normal"], element_normals(mesh)) > 0.9)


def test_cylinder_curvature_is_minus_one_over_r_against_an_outward_normal(cylinder):
    geo, mesh = cylinder
    radius = 0.5 - SKIN / 2.0
    c = element_curvature(mesh, geo, orient="mesh")
    skin = _skin(mesh)
    assert set(c["kind"][skin]) == {"SINGLY"}
    skin = _interior(mesh, geo)
    out = _outward(mesh, c["normal"])[skin]
    assert np.all(out != 0.0)
    # Bending away from an outward normal is negative: (k1, k2) = (-1/R, 0);
    # against an inward one (0, +1/R). Either way the curved direction is the ring.
    curved = np.where(out > 0, c["k1"][skin], c["k2"][skin])
    straight = np.where(out > 0, c["k2"][skin], c["k1"][skin])
    assert curved * radius == pytest.approx(-out, rel=5e-3)  # R8.10: curvature of the meshed ring
    assert np.all(straight == 0.0)
    ring = np.where((out > 0)[:, None], c["d1"][skin], c["d2"][skin])
    assert np.abs(ring[:, 2]).max() < 1e-6


def test_patch_and_mesh_orientation_differ_by_a_flip(cylinder):
    geo, mesh = cylinder
    p = element_curvature(mesh, geo, orient="patch")
    m = element_curvature(mesh, geo, orient="mesh")
    flip = np.einsum("ij,ij->i", p["normal"], m["normal"]) < 0.0
    skin = _skin(mesh)
    assert flip[skin].any()
    assert m["k1"][flip] == pytest.approx(-p["k2"][flip], abs=1e-12)
    assert m["k2"][flip] == pytest.approx(-p["k1"][flip], abs=1e-12)
    assert m["b"][flip] == pytest.approx(-p["b"][flip], abs=1e-9)
    assert m["b"][~flip] == pytest.approx(p["b"][~flip], abs=1e-12)


@pytest.mark.parametrize("orient", ["patch", "mesh"])
def test_frame_is_right_handed_and_b_is_the_curvature_tensor(cylinder, orient):
    geo, mesh = cylinder
    c = element_curvature(mesh, geo, orient=orient)
    d1, d2, n, b = c["d1"], c["d2"], c["normal"], c["b"]
    eye = np.einsum("ni,nj->nij", d1, d1) + np.einsum("ni,nj->nij", d2, d2) + np.einsum("ni,nj->nij", n, n)
    assert eye == pytest.approx(np.broadcast_to(np.eye(3), eye.shape), abs=1e-12)
    assert np.cross(n, d1) == pytest.approx(d2, abs=1e-12)
    assert b == pytest.approx(np.swapaxes(b, 1, 2), abs=1e-12)
    assert np.einsum("nij,nj->ni", b, n) == pytest.approx(np.zeros_like(n), abs=1e-12)
    assert np.einsum("ni,nij,nj->n", d1, b, d1) == pytest.approx(c["k1"], abs=1e-12)
    assert np.einsum("ni,nij,nj->n", d2, b, d2) == pytest.approx(c["k2"], abs=1e-12)
    assert np.all(np.abs(c["theta"]) <= np.pi / 2 + 1e-12)


def test_flat_tip_closure_takes_its_element_normal(sphere):
    geo, mesh = sphere
    tip = np.array([s == "tip_closure" for s in mesh.surface])
    assert tip.any()
    c = element_curvature(mesh, geo, orient="mesh")
    assert set(c["kind"][tip]) == {"FLAT"}
    assert np.all(c["b"][tip] == 0.0)
    assert c["normal"][tip] == pytest.approx(element_normals(mesh)[tip], abs=1e-9)


def test_sphere_curves_both_ways_away_from_an_outward_normal(sphere):
    geo, mesh = sphere
    c = element_curvature(mesh, geo, orient="mesh")
    sel = _interior(mesh, geo)
    assert sel.sum() > 50
    out = _outward(mesh, c["normal"])[sel]
    assert np.all(out != 0.0)
    assert np.all(np.sign(c["k1"][sel]) == -out) and np.all(np.sign(c["k2"][sel]) == -out)
    # The ring direction comes from the section spline: 1/R within 0.5 %.
    radius = 1.0 - SKIN / 2.0
    ring = np.cross(np.array([0.0, 0.0, 1.0]), c["normal"][sel])
    ring /= np.linalg.norm(ring, axis=1, keepdims=True)
    kring = np.einsum("ni,nij,nj->n", ring, c["b"][sel], ring)
    assert kring * radius == pytest.approx(-out, rel=5e-3)  # R8.10: curvature of the meshed ring


def test_node_curvature_takes_the_same_contract(cylinder):
    geo, mesh = cylinder
    nc = node_curvature(mesh, geo, partition=SKIN_LE, orient="mesh")
    on = sorted({k for i, p in enumerate(mesh.partition) if p == SKIN_LE for k in mesh.elements[i]})
    assert np.all(np.isfinite(nc["b"][on]))
    inner = _interior(mesh, geo)
    on = sorted({k for i, p in enumerate(mesh.partition) if p == SKIN_LE and inner[i] for k in mesh.elements[i]})
    radius = 0.5 - SKIN / 2.0
    nodes = np.asarray(mesh.nodes, float)[on]
    radial = nodes.copy()
    radial[:, 2] = 0.0
    out = np.sign(np.einsum("ij,ij->i", nc["normal"][on], radial))
    assert nc["k1"][on] + nc["k2"][on] == pytest.approx(-out / radius, rel=5e-3)  # R8.10: curvature of the meshed ring
    patch = node_curvature(mesh, geo, partition=SKIN_LE)
    flip = np.einsum("ij,ij->i", patch["normal"][on], nc["normal"][on]) < 0.0
    assert nc["k1"][on][flip] == pytest.approx(-patch["k2"][on][flip], abs=1e-12)


def test_orient_is_checked(cylinder):
    geo, mesh = cylinder
    with pytest.raises(ValueError, match="orient"):
        element_curvature(mesh, geo, orient="outward")
    with pytest.raises(ValueError, match="orient"):
        node_curvature(mesh, geo, partition=SKIN_LE, orient="outward")
