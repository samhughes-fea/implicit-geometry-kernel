"""Fibre rules on layer extents and the layer angles they give each element (decision 0051)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import apply_layer_extents, assign_layer_extents, shell_mesh
from implicit_geometry_kernel.mesh.shell.frames import element_axes
from implicit_geometry_kernel.structure import AlongDirection, GeodesicFrom, LayerExtent, wrap_fibre_angle

LE = "skin_suction_surface:leading_edge"
ALPHA = np.radians(10.0)
Z0 = 0.4
#: The band the tows sweep from Z0 holds this window: they drift about 0.18 of the host's width by z = 0 and 0.8.
WINDOW, SPAN = (0.3, 0.7), (0.0, 0.8)


def _blade(tip_chord):
    # a circle of diameter = chord about its centre: the skin is a cylinder or a cone about z
    foil = Airfoil.ellipse(1.0)
    stations = [Station(0.0, 1.0, foil, pitch_axis=0.5), Station(4.0, tip_chord, foil, pitch_axis=0.5)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.5, trailing_edge="pinch")


def _extents():
    return [
        LayerExtent("tow", LE, WINDOW, 0.001, SPAN, fibre=GeodesicFrom(ALPHA, z0=Z0, n_tows=9)),
        LayerExtent("chord", LE, WINDOW, 0.001, SPAN, position=1, fibre=AlongDirection((1.0, 0.0, 0.0))),
        LayerExtent("axial", LE, WINDOW, 0.001, SPAN, position=2, fibre=AlongDirection((0.0, 0.0, 1.0), 0.3)),
        LayerExtent("plain", LE, WINDOW, 0.001, SPAN, position=3),
    ]


def _build(tip_chord):
    geo = _blade(tip_chord)
    ex = _extents()
    mesh = shell_mesh(geo, h=0.12, method="partition", sub_partitions=ex)
    return geo, mesh, apply_layer_extents(mesh, geo, ex)


@pytest.fixture(scope="module")
def cylinder():
    return _build(1.0)


@pytest.fixture(scope="module")
def cone():
    return _build(0.5)


def _angles(mesh, key):
    idx = [i for i, keys in enumerate(mesh.layers) if key in keys]
    nodes = np.asarray(mesh.nodes, float)
    z = np.array([nodes[list(mesh.elements[i]), 2].mean() for i in idx])
    a = np.array([mesh.layer_angles[i][mesh.layers[i].index(key)] for i in idx])
    return np.asarray(idx), z, a


def test_rules_check_their_inputs():
    with pytest.raises(ValueError):
        AlongDirection((0.0, 0.0, 0.0))
    with pytest.raises(ValueError):
        GeodesicFrom(np.radians(85.0))
    with pytest.raises(ValueError):
        GeodesicFrom(0.1, n_tows=2)
    with pytest.raises(TypeError):
        LayerExtent("x", LE, (0.0, 1.0), 0.001, fibre=0.5)  # an angle is the ply book's, not a rule


def test_angles_wrap_to_half_turns():
    a = wrap_fibre_angle(np.array([0.0, np.pi, 0.5 * np.pi, -0.5 * np.pi, 0.75 * np.pi, -0.2]))
    assert a == pytest.approx([0.0, 0.0, 0.5 * np.pi, 0.5 * np.pi, -0.25 * np.pi, -0.2])


def test_without_a_rule_the_kernel_reports_no_angles(cylinder):
    geo, mesh, _ = cylinder
    assert mesh.layer_angles == ()
    ex = [LayerExtent("plain", LE, WINDOW, 0.001, SPAN)]
    plain = apply_layer_extents(mesh, geo, ex)
    assert plain.layer_angles == ()
    assert assign_layer_extents(mesh, geo, ex).layer_angles == ()


def test_angles_line_up_with_the_layers(cylinder):
    _, mesh, ruled = cylinder
    assert len(ruled.layer_angles) == len(ruled.elements)
    for keys, angles in zip(ruled.layers, ruled.layer_angles):
        assert len(angles) == len(keys)
    idx, _, a = _angles(ruled, "plain")
    assert len(idx) and np.isnan(a).all()
    # elements the extents miss keep their layers, and report no angle for them
    other = [i for i, keys in enumerate(ruled.layers) if "tow" not in keys]
    assert all(np.isnan(ruled.layer_angles[i]).all() for i in other)


def test_along_direction_is_measured_from_the_laminate_frame(cylinder):
    geo, _, ruled = cylinder
    _, _, axial = _angles(ruled, "axial")
    assert axial == pytest.approx(np.full(len(axial), 0.3), abs=1e-12)  # E's e1 is the projected +z
    idx, _, chord = _angles(ruled, "chord")
    ax = element_axes(ruled, geo)
    for i, a in zip(idx, chord):
        e1, e3 = ax.e1[i], ax.e3[i]
        fibre = np.cos(a) * e1 + np.sin(a) * np.cross(e3, e1)
        x = np.array([1.0, 0.0, 0.0]) - e3[0] * e3
        assert abs(np.cross(fibre, x / np.linalg.norm(x)) @ e3) < 1e-12  # parallel to the projected chord


def test_a_geodesic_on_a_cylinder_keeps_its_angle(cylinder):
    _, _, ruled = cylinder
    _, _, a = _angles(ruled, "tow")
    assert np.degrees(a) == pytest.approx(np.full(len(a), 10.0), abs=1e-6)  # a helix


def test_a_geodesic_on_a_cone_follows_clairaut(cone):
    """``r sin(a) = r0 sin(a0)`` on each tow; on a cone about z every tow has the same angle at a span."""
    _, _, ruled = cone
    _, z, a = _angles(ruled, "tow")
    radius = lambda zz: 0.5 * (1.0 - 0.125 * zz) - 0.002  # skin mid-surface  # noqa: E731
    expected = np.arcsin(radius(Z0) * np.sin(ALPHA) / radius(z))
    assert (z < Z0).any() and (z > Z0).any()  # tows run both ways from the start station
    assert np.degrees(np.ptp(expected)) > 0.8  # the taper turns the tows by a measurable amount
    assert np.degrees(a) == pytest.approx(np.degrees(expected), abs=1e-4)  # R8.12: integrated path


def test_an_element_outside_the_tows_band_raises(cylinder):
    geo, mesh, _ = cylinder
    wide = [LayerExtent("tow", LE, (0.0, 1.0), 0.001, SPAN, fibre=GeodesicFrom(ALPHA, z0=0.0, n_tows=5))]
    with pytest.raises(ValueError, match="outside the band"):
        assign_layer_extents(mesh, geo, wide)


def test_the_angle_frame_is_element_axes_on_covered_elements(cylinder):
    """``mesh.shell.fibre`` projects +z itself (it may not import ``frames``); it must stay E's e1."""
    from implicit_geometry_kernel.mesh.shell.fibre import _Axes
    from implicit_geometry_kernel.mesh.shell.fields import element_normals

    geo, _, ruled = cylinder
    idx = [i for i, keys in enumerate(ruled.layers) if "tow" in keys]
    ours, theirs = _Axes(element_normals(ruled)), element_axes(ruled, geo)
    assert ours.e1[idx] == pytest.approx(theirs.e1[idx], abs=1e-12)
    assert ours.e3[idx] == pytest.approx(theirs.e3[idx], abs=1e-12)
