"""Joint angles along each web-to-skin junction: in-plane, dihedral and roll (decision 0017)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import JointAngles, joint_angles, joint_issues


def _blade(chords=(1.0, 0.7), twists=(5.0, 0.0), offset=None, **kw):
    foil = Airfoil.naca4("0018")
    stations = [
        Station(0.0, chords[0], foil, twist=twists[0], pitch_axis=0.3),
        Station(4.0, chords[1], foil, twist=twists[1], pitch_axis=0.3),
    ]
    return BladeGeometry(
        stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
        pitch_axis=0.3, span_interp="linear", **kw,
    )


ZS = [0.0, 1.0, 2.0, 3.0, 4.0]


@pytest.fixture(scope="module")
def tapered():
    return joint_angles(_blade(), ZS)


def test_one_record_per_web_foot(tapered):
    assert all(isinstance(a, JointAngles) for a in tapered)
    assert {a.key for a in tapered} == {("junction", w, e) for w in ("shear_web_0", "shear_web_1") for e in (0, 1)}
    for a in tapered:
        assert a.key == ("junction", a.member, a.end)
        assert a.z.tolist() == ZS
        for values in (a.phi_deg, a.dihedral_deg, a.roll_deg):
            assert values.shape == (len(ZS),) and np.all(np.isfinite(values))


def test_dihedral_is_constant_down_a_prism_and_close_to_the_in_plane_angle():
    """No taper, twist or sweep: every junction runs straight down the span.

    ``phi_deg`` comes from the polyline's central-difference tangent and the
    dihedral from the analytic patch tangents, so they agree to a fraction of a
    degree, not exactly.
    """
    for a in joint_angles(_blade(chords=(1.0, 1.0), twists=(0.0, 0.0)), ZS):
        assert np.ptp(a.dihedral_deg) < 1e-6
        assert a.dihedral_deg == pytest.approx(a.phi_deg, abs=0.5)  # R8.8: mesh vs analytic tangents
        assert a.roll_deg == pytest.approx(0.0, abs=1e-9)


def test_dihedral_follows_the_in_plane_angle_on_a_tapered_twisted_blade(tapered):
    for a in tapered:
        assert np.ptp(a.dihedral_deg) > 0.1  # it changes along the span
        assert a.dihedral_deg == pytest.approx(a.phi_deg, abs=1.0)  # R8.8: mesh vs analytic tangents


def test_roll_is_the_web_tilt_on_an_untwisted_blade():
    angles = joint_angles(_blade(twists=(0.0, 0.0), web_tilt_deg=15.0), ZS)
    for a in angles:
        assert np.abs(a.roll_deg) == pytest.approx(15.0, abs=1e-6)


def test_roll_follows_the_chord_where_the_web_does_not_twist(tapered):
    """Untilted webs stay square to the blade frame, so against the chord they roll by the twist."""
    twist = np.interp(ZS, [0.0, 4.0], [5.0, 0.0])
    for a in tapered:
        assert np.abs(a.roll_deg) == pytest.approx(twist, abs=1e-6)


def test_joint_issues_flags_a_dihedral_out_of_range(tapered):
    assert joint_issues(tapered) == []
    narrow = joint_issues(tapered, (89.0, 91.0))
    assert narrow and all("dihedral" in m for m in narrow)


def test_angles_line_up_with_the_mesh_skeleton():
    from implicit_geometry_kernel.mesh.shell.partition_mesh import partition_mesh

    geo = _blade()
    mesh = partition_mesh(geo, h=0.25)
    angles = {a.key: a for a in joint_angles(geo, mesh.stations)}
    # web feet; the trailing-edge bond's root has no foot angle
    feet = [line for line in mesh.skeleton if line.kind == "junction" and line.member != "trailing_edge_bond"]
    assert {line.key for line in feet} == set(angles)
    for line in feet:
        a = angles[line.key]
        assert len(a.z) == len(line.node)
        assert np.all(np.isfinite(a.dihedral_deg))
