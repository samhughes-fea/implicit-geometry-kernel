"""Geometric frames: oriented normals, reference frames, directors, seams, reference axis (plan T2)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.reference_axis import reference_axis_frames
from implicit_geometry_kernel.mesh.shell.fields import node_frame
from implicit_geometry_kernel.mesh.shell.frames import (
    check_seams,
    chord_directions,
    element_normals,
    nodal_directors,
    reference_frames,
)
from implicit_geometry_kernel.mesh.shell.shell_mesh import shell_mesh

SKIN_LE = "skin_suction_surface:leading_edge"


def _blade(twist_root=5.0):
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, twist=twist_root, pitch_axis=0.3),
                Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-2R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.fixture(scope="module")
def blade_and_mesh():
    geo = _blade()
    return geo, shell_mesh(geo, h=0.1, method="partition")


def _skin_and_web(mesh):
    return sorted({p for p, s in zip(mesh.partition, mesh.surface) if s in ("skin", "web")})


def test_oriented_frames_agree_with_every_element_normal(blade_and_mesh):
    geo, mesh = blade_and_mesh
    elnorm = element_normals(mesh)
    for part in _skin_and_web(mesh):
        rf = reference_frames(mesh, geo, partition=part, at="centroids")
        assert np.all(np.einsum("ij,ij->i", rf.frame[:, 2], elnorm[rf.element]) > 0.9)
        frame = rf.frame
        assert np.einsum("nij,nkj->nik", frame, frame) == pytest.approx(np.broadcast_to(np.eye(3), frame.shape), abs=1e-12)
        assert np.linalg.det(frame) == pytest.approx(np.ones(len(frame)), abs=1e-12)


def test_node_frame_orient_mesh_flips_to_the_element_sense(blade_and_mesh):
    geo, mesh = blade_and_mesh
    patch = node_frame(mesh, geo, partition=SKIN_LE, orient="patch")
    meshed = node_frame(mesh, geo, partition=SKIN_LE, orient="mesh")
    ok = np.isfinite(patch["normal"][:, 0])
    assert np.allclose(meshed["normal"][ok], -patch["normal"][ok])  # patch normals point inwards here
    assert np.allclose(meshed["e1"][ok], patch["e1"][ok])
    with pytest.raises(ValueError):
        node_frame(mesh, geo, partition=SKIN_LE, orient="up")


def test_span_axis_projects_along_the_span_and_rib_frames_fall_back(blade_and_mesh):
    geo, mesh = blade_and_mesh
    rf = reference_frames(mesh, geo, partition=SKIN_LE, at="gauss")
    assert not rf.fallback.any()
    assert np.all(rf.frame[:, 0, 2] > 0.99)  # e1 close to +z on the skin
    rib = next(p for p, s in zip(mesh.partition, mesh.surface) if s == "rib")
    rr = reference_frames(mesh, geo, partition=rib)
    assert rr.fallback.all()
    # the rib takes the twisted chord of the section it sits in (decision 0026)
    z = np.asarray(mesh.nodes, float)[rr.node, 2]
    tau = np.radians([geo._placement_twist(float(geo.interpolate(float(zi))[1])) for zi in z])
    chord = np.stack([np.cos(tau), -np.sin(tau), np.zeros_like(tau)], axis=1)
    assert rr.frame[:, 0] == pytest.approx(chord)
    assert rr.frame[:, 0] == pytest.approx(chord_directions(geo, z))
    assert np.ptp(tau) == pytest.approx(0.0) and abs(tau[0]) > np.radians(0.5)  # a twisted rib
    assert np.all(rr.frame[:, 0, 0] > 0.0)  # leading edge to trailing edge
    # a given fallback is used as it is; with no geometry the fallback is +x
    rx = reference_frames(mesh, geo, partition=rib, fallback=(1.0, 0.0, 0.0))
    assert rx.frame[:, 0] == pytest.approx(np.tile([1.0, 0.0, 0.0], (len(rx.frame), 1)))
    rn = reference_frames(mesh, None, partition=rib)
    assert rn.frame[:, 0] == pytest.approx(np.tile([1.0, 0.0, 0.0], (len(rn.frame), 1)))
    with pytest.raises(ValueError):
        reference_frames(mesh, geo, partition=rib, at="gauss")


def test_angle_from_t_direction_is_a_quarter_turn_for_the_span_axis(blade_and_mesh):
    geo, mesh = blade_and_mesh
    rf = reference_frames(mesh, geo, partition="spar_cap_suction_surface", at="centroids")
    assert np.abs(np.abs(rf.angle) - np.pi / 2) == pytest.approx(np.zeros(len(rf.angle)), abs=1e-6)


def test_directors_are_shared_inside_a_partition(blade_and_mesh):
    geo, mesh = blade_and_mesh
    d = nodal_directors(mesh, geo, partitions=[SKIN_LE])[SKIN_LE]
    on = np.isfinite(d[:, 0])
    assert on.sum() > 10
    assert np.linalg.norm(d[on], axis=1) == pytest.approx(np.ones(on.sum()))


def test_seams_between_skin_partitions_are_smooth(blade_and_mesh):
    geo, mesh = blade_and_mesh
    report = check_seams(mesh, geo)
    assert report, "the partition mesh has skin partition boundaries"
    for row in report:
        assert row.n_nodes > 0
        assert row.max_angle_deg < 2.0  # smooth outer surface; polyline ends cost up to about 1 degree


def test_reference_axis_twist_rate_on_a_straight_axis():
    geo = _blade(twist_root=20.0)
    a = reference_axis_frames(geo, [0.0, 1.0, 2.5, 4.0], frame="projected")
    assert a.kappa[:, :2] == pytest.approx(np.zeros((4, 2)), abs=1e-9)
    # nose-up twist falls 20 degrees over 4 m: the frame turns by +5 deg/m about +z
    assert a.kappa[:, 2] == pytest.approx(np.full(4, np.radians(5.0)), rel=1e-6)
    assert a.ds_dz == pytest.approx(np.ones(4))


def test_reference_axis_bending_matches_the_axis_curvature():
    foil = Airfoil.naca4("0018")
    zs = np.linspace(0.0, 4.0, 41)
    stations = [Station(float(z), 1.0, foil, twist=0.0, pitch_axis=0.3,
                        offset=(0.01 * float(z) ** 2, 0.02 * float(z) ** 2)) for z in zs]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                        shear_web_thickness=0.004, pitch_axis=0.3, span_interp="pchip")
    for z in (1.05, 2.05, 3.05):
        a = reference_axis_frames(geo, [z], frame="projected")
        h = 1e-3

        def r(zz):
            return np.array([*geo.interpolate(zz)[3], zz])

        d1 = (r(z + h) - r(z - h)) / (2 * h)
        d2 = (r(z + h) - 2 * r(z) + r(z - h)) / h**2
        expected = np.linalg.norm(np.cross(d1, d2)) / np.linalg.norm(d1) ** 3
        assert np.hypot(*a.kappa[0, :2]) == pytest.approx(expected, rel=1e-6)
    with pytest.raises(ValueError):
        reference_axis_frames(geo, [5.0], frame="projected")
