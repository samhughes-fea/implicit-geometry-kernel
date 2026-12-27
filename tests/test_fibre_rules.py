"""Fibre rules on layer extents and the layer angles they give each element (decision 0051)."""

from types import SimpleNamespace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe
from implicit_geometry_kernel.blade.cut_layers import _project_t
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


def _radius(z):
    return 0.5 * (1.0 - 0.125 * z) - 0.002  # the cone's skin mid-surface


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
    expected = np.arcsin(_radius(Z0) * np.sin(ALPHA) / _radius(z))
    assert (z < Z0).any() and (z > Z0).any()  # tows run both ways from the start station
    assert np.degrees(np.ptp(expected)) > 0.8  # the taper turns the tows by a measurable amount
    assert np.degrees(a) == pytest.approx(np.degrees(expected), abs=1e-4)  # R8.12: integrated path


def test_tows_cross_partitions_and_cover_the_whole_host(cone):
    """The host's own tows leave a wedge at each edge; tows from the partitions beside it fill it."""
    geo, mesh, _ = cone
    host = "spar_cap_suction_surface"
    whole = [LayerExtent("tow", host, (0.0, 1.0), 0.001, (0.0, 4.0), fibre=GeodesicFrom(ALPHA, z0=Z0, n_tows=9))]
    ruled = apply_layer_extents(mesh, geo, whole)
    _, z, a = _angles(ruled, "tow")
    assert z.max() > 3.8
    expected = np.arcsin(_radius(Z0) * np.sin(ALPHA) / _radius(z))  # Clairaut, whichever partition a tow is from
    assert np.degrees(a) == pytest.approx(np.degrees(expected), abs=2e-2)  # R8.12: partition ends are fits (R8.8)


def test_a_place_no_tow_reaches_raises():
    """A sharp trailing edge is a fold: no tow comes round it, so the wedge behind it has none."""
    foil = Airfoil.naca4("2424")
    geo = BladeGeometry([Station(0.0, 1.0, foil, pitch_axis=0.3), Station(4.0, 0.8, foil, pitch_axis=0.3)],
                        "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004, pitch_axis=0.3,
                        trailing_edge="pinch")
    cut = probe(BladeField(geo), 2.0)
    for host in ("skin_suction_surface:trailing_edge", "shear_web_0"):
        ends = []
        for angle in (ALPHA, -ALPHA):
            ex = [LayerExtent("tow", host, (0.0, 1.0), 0.001, (0.0, 4.0), fibre=GeodesicFrom(angle, n_tows=5))]
            try:
                cut.layer_assignment(ex)
                ends.append("covered")
            except ValueError as err:
                assert "outside the band" in str(err)
                ends.append("missed")
        # skin: tows come in over the cap one way and would have to round the trailing edge the other; a web has
        # no partition beside it, so tows leave a wedge at one foot either way
        assert sorted(ends) == (["covered", "missed"] if host.startswith("skin") else ["missed", "missed"])


def test_a_cut_reports_the_mesh_s_angles(cone):
    """#289: the angle of a layer on a wall segment, from the same evaluator as the mesh."""
    geo, _, _ = cone
    ex = _extents()[:3] + [LayerExtent("plain", LE, WINDOW, 0.001, SPAN, position=3)]
    fld = BladeField(geo)
    for z in (0.2, 0.7):
        jet = probe(fld, z)
        cut = jet.layer_assignment(ex)
        segs = jet.mid_surface()
        P = np.asarray(segs.points, float)[:, :2]
        assert [len(a) for a in cut.layer_angles] == [len(k) for k in cut.layers]
        on = [i for i, keys in enumerate(cut.layers) if "tow" in keys]
        assert on
        lean = np.arctan(0.0625)  # the cone's half angle: its wall normal tips by this
        run = np.asarray(next(r for r in geo.section_at(z).shell_graph().loop if r.name == LE).points, float)[:, :2]
        arc = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(run, axis=0), axis=1))]
        partial = 0
        for i in on:
            got = dict(zip(cut.layers[i], cut.layer_angles[i]))
            assert np.degrees(got["tow"]) == pytest.approx(
                np.degrees(np.arcsin(_radius(Z0) * np.sin(ALPHA) / _radius(z))), abs=1e-3)  # R8.12: integrated path
            assert got["axial"] == pytest.approx(0.3, abs=1e-9)
            assert np.isnan(got["plain"])
            # the chord projected onto the cone, from the generator, about the outward normal
            d = P[segs.segments[i].end] - P[segs.segments[i].start]
            phi = np.arctan2(d[0], -d[1])  # outward normal (cos phi, sin phi)
            t0, t1 = sorted(_project_t(run, P[k])[0] for k in (segs.segments[i].start, segs.segments[i].end))
            if not WINDOW[0] <= 0.5 * (t0 + t1) <= WINDOW[1]:
                # BG-207: the cap runs on past the web's foot, so the leading-edge panel is
                # shorter and the window's edge cuts a segment whose middle is outside it.
                # The cut gives it the angle where the layer is, at the window's edge: the
                # cone's exact angle at that point, not the segment chord's.
                share = (min(t1, WINDOW[1]) - max(t0, WINDOW[0])) / (t1 - t0)
                assert 0.0 < share < 0.5
                partial += 1
                tq = min(max(0.5 * (t0 + t1), WINDOW[0]), WINDOW[1])
                x, y = (np.interp(tq * arc[-1], arc, run[:, k]) for k in (0, 1))
                phi = np.arctan2(y, x)  # the circle's centre is on the axis
            e3 = np.array([np.cos(phi) * np.cos(lean), np.sin(phi) * np.cos(lean), np.sin(lean)])
            e1 = np.array([0.0, 0.0, 1.0]) - e3[2] * e3
            e1 /= np.linalg.norm(e1)
            want = float(wrap_fibre_angle(np.arctan2(np.cross(e3, e1)[0], e1[0])))  # x on e2 and on e1
            assert np.degrees(got["chord"]) == pytest.approx(np.degrees(want), abs=0.1)  # R6.2: segment against surface
        assert partial <= 2  # at most the segment at each end of the window


def test_cut_and_mesh_measure_web_angles_about_the_same_normal(cylinder):
    geo, mesh, _ = cylinder
    ex = [LayerExtent("w", "shear_web_0", (0.0, 1.0), 0.001, SPAN, fibre=AlongDirection((0.0, 1.0, 1.0))),
          LayerExtent("s", LE, WINDOW, 0.001, SPAN, fibre=AlongDirection((0.0, 0.0, 1.0), 0.4))]
    ruled = apply_layer_extents(mesh, geo, ex)
    cut = probe(BladeField(geo), 0.5).layer_assignment(ex)
    for key in ("w", "s"):
        _, _, on_mesh = _angles(ruled, key)
        on_cut = [a[k.index(key)] for k, a in zip(cut.layers, cut.layer_angles) if key in k]
        assert len(on_cut) and on_cut == pytest.approx(np.full(len(on_cut), on_mesh[0]), abs=1e-9)
        assert on_mesh == pytest.approx(np.full(len(on_mesh), on_mesh[0]), abs=1e-9)
        assert abs(on_mesh[0]) > 0.3


def test_points_of_a_cut_report_the_segments_angles(cone):
    geo, _, _ = cone
    ex = _extents()
    jet = probe(BladeField(geo), 0.7)
    seg, pts = jet.layer_assignment(ex), jet.point_layers(ex, LE, [0.35, 0.5, 0.65])
    tow = next(a[k.index("tow")] for k, a in zip(seg.layers, seg.layer_angles) if "tow" in k)
    assert [len(a) for a in pts.layer_angles] == [4, 4, 4]
    assert [a[0] for a in pts.layer_angles] == pytest.approx([tow] * 3, abs=1e-5)  # R8.12: integrated path
    # a point outside the windows has no layer, and without a rule nothing is reported
    assert jet.point_layers(ex, LE, [0.1]).layer_angles == ((),)
    assert jet.layer_assignment(ex[3:]).layer_angles == () == jet.point_layers(ex[3:], LE, [0.5]).layer_angles


class _Sheets:
    """A closed flat tube of four sheets; the edge between ``a`` and ``b`` runs along ``x = 1 + 0.3 max(z - 1, 0)``.

    The tube's folds are sharp, so tows cross only between ``a`` and ``b``.
    """

    span_interp = "linear"
    stations = ()

    def section_at(self, z):
        m = 1.0 + 0.3 * max(z - 1.0, 0.0)
        corners = {"a": ((0.0, 0.0), (m, 0.0)), "b": ((m, 0.0), (3.0, 0.0)), "c": ((3.0, 0.0), (1.5, -1.0)),
                   "d": ((1.5, -1.0), (0.0, 0.0))}
        runs = [SimpleNamespace(name=n, points=np.linspace(p, q, 9)) for n, (p, q) in corners.items()]
        return SimpleNamespace(shell_graph=lambda: SimpleNamespace(loop=tuple(runs), webs=()))


@pytest.mark.parametrize("host, angle", [("a", 0.5), ("b", -0.5)])
def test_tows_over_a_flat_joint_stay_straight(host, angle):
    """On a flat sheet every tow is a straight line, however the partitions' shared edge runs."""
    from implicit_geometry_kernel.blade.tows import tow_angles

    t = np.array([0.5, 0.8, 1.0]) if host == "a" else np.array([0.0, 0.1, 0.3])
    a = tow_angles(_Sheets(), host, [0.0, 1.0, 2.0], 0.0, angle, np.array([0.0, 0.0, 1.0]), 5, np.radians(30.0),
                   np.repeat(t, 3), np.tile([0.4, 1.0, 1.7], 3))
    assert a == pytest.approx(np.full(9, angle), abs=1e-9)


def _centroid_z(mesh):
    nodes = np.asarray(mesh.nodes, float)
    return np.array([nodes[list(e), 2].mean() for e in mesh.elements])


def test_the_angle_frame_is_element_axes_on_covered_elements(cylinder):
    """``mesh.shell.fibre`` projects the axis tangent itself (it may not import ``frames``); it must stay E's e1."""
    from implicit_geometry_kernel.mesh.shell.fibre import _Axes, _tangents
    from implicit_geometry_kernel.mesh.shell.fields import element_normals

    geo, _, ruled = cylinder
    idx = [i for i, keys in enumerate(ruled.layers) if "tow" in keys]
    ours, theirs = _Axes(element_normals(ruled), _tangents(geo, _centroid_z(ruled))), element_axes(ruled, geo)
    assert ours.e1[idx] == pytest.approx(theirs.e1[idx], abs=1e-12)
    assert ours.e3[idx] == pytest.approx(theirs.e3[idx], abs=1e-12)


@pytest.fixture(scope="module")
def bent():
    """The circle-foil tube on a flapwise-bent axis (offset y = 0.03 z^2): the axis tangent leans up to 13 degrees."""
    foil = Airfoil.ellipse(1.0)
    stations = [Station(float(z), 1.0, foil, pitch_axis=0.5, offset=(0.0, 0.03 * float(z) ** 2))
                for z in np.linspace(0.0, 4.0, 9)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.5, span_interp="pchip", trailing_edge="pinch")
    ex = [
        LayerExtent("tow", LE, WINDOW, 0.001, (0.2, 0.6), fibre=GeodesicFrom(ALPHA, z0=Z0, n_tows=9)),
        LayerExtent("along", LE, WINDOW, 0.001, (0.2, 3.6), position=1, fibre=AlongDirection((0.0, 0.0, 1.0))),
    ]
    mesh = shell_mesh(geo, h=0.12, method="partition", sub_partitions=ex)
    return geo, apply_layer_extents(mesh, geo, ex)


def test_on_a_bent_axis_angles_are_from_the_projected_axis_tangent(bent):
    """Decision 0044: E's e1 follows the axis, so a fibre along global +z is off e1 where the axis leans."""
    from implicit_geometry_kernel.blade import reference_axis
    from implicit_geometry_kernel.mesh.shell.fibre import _Axes, _tangents
    from implicit_geometry_kernel.mesh.shell.fields import element_normals

    geo, mesh = bent
    idx, z, a = _angles(mesh, "along")
    axes = element_axes(mesh, geo)
    ours = _Axes(element_normals(mesh), _tangents(geo, _centroid_z(mesh)))
    assert ours.e1[idx] == pytest.approx(np.asarray(axes.e1)[idx], abs=1e-12)
    # the reported angle turns e1 onto the projected +z
    e1, e3 = np.asarray(axes.e1)[idx], np.asarray(axes.e3)[idx]
    fibre = np.cos(a)[:, None] * e1 + np.sin(a)[:, None] * np.cross(e3, e1)
    pz = np.array([0.0, 0.0, 1.0]) - e3[:, 2:3] * e3
    pz /= np.linalg.norm(pz, axis=1)[:, None]
    assert np.abs(np.einsum("ij,ij->i", fibre, pz)) == pytest.approx(1.0, abs=1e-12)
    # and it is not zero: the axis leans by atan(0.06 z), up to 12 degrees at z = 3.6
    lean = np.degrees(np.arctan(0.06 * z))
    assert np.degrees(np.abs(a)).max() > 0.5 * lean.max()
    tangent = np.asarray(reference_axis(geo).tangent(list(z)), float)
    assert np.degrees(np.arccos(tangent[:, 2])) == pytest.approx(lean, abs=0.2)  # R8.12: pchip offset law


def test_on_a_bent_axis_a_geodesic_starts_at_its_angle_from_e1(bent):
    _, mesh = bent
    _, z, a = _angles(mesh, "tow")
    near = np.abs(z - Z0) < 0.07
    assert near.any()
    # read within half an element of the start station, where the tow has turned little from its start angle
    assert np.degrees(a[near]) == pytest.approx(np.degrees(ALPHA), abs=0.5)  # R8.12: integrated path


def test_crossing_tows_match_one_patch_over_the_joined_partitions():
    """A twisted, tapered, bent blade: tows over three partitions against geodesics on one patch of the three."""
    from implicit_geometry_kernel.blade import PartitionPatch, geodesic_path, reference_axis
    from implicit_geometry_kernel.blade.tows import tow_angles

    foil = Airfoil.naca4("2424")
    stations = [Station(5.0 * s, 1.2 - 0.6 * s, foil, pitch_axis=0.3, twist=12.0 * (1.0 - s) ** 2, offset=(0.0, 0.3 * s * s))
                for s in np.linspace(0.0, 1.0, 17)]  # the two rulings are one surface as the stations close up
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004, pitch_axis=0.3)
    cap = "spar_cap_suction_surface"
    names = (LE, cap, "skin_suction_surface:trailing_edge")
    zs = [float(s.z) for s in stations]

    def pieces(z):
        runs = {r.name: np.asarray(r.points, float)[:, :2] for r in geo.section_at(z).shell_graph().loop}
        return [runs[n] for n in names]

    def joined(z):
        a, b, c = pieces(z)
        run = SimpleNamespace(name="all", points=np.vstack([a, b[1:], c[1:]]))
        return SimpleNamespace(shell_graph=lambda: SimpleNamespace(loop=(run,), webs=()))

    one = PartitionPatch(SimpleNamespace(section_at=joined, span_interp="linear"), "all", zs, n_t=65)
    axis = np.asarray(reference_axis(geo).tangent([1.0]), float).reshape(3)
    z, t = 3.75, np.array([0.02, 0.1, 0.5, 0.9, 1.0])  # at a station, so a piece's length is its run's own
    paths = [geodesic_path(one, t0, 1.0, 8.0, axis=tuple(axis), step=0.05) for t0 in np.linspace(0.36, 0.84, 9)]
    at = np.array([(np.interp(z, p.z, p.t), np.interp(z, p.z, p.angle)) for p in paths if p.z[-1] > z])
    length = [np.linalg.norm(np.diff(p, axis=0), axis=1).sum() for p in pieces(z)]
    where = (length[0] + t * length[1]) / sum(length)
    assert at[0, 0] < where[0] and where[-1] < at[-1, 0]
    got = tow_angles(geo, cap, zs, 1.0, np.radians(8.0), axis, 17, np.radians(30.0), t, np.full(t.size, z))
    assert np.degrees(got) == pytest.approx(np.degrees(np.interp(where, at[:, 0], at[:, 1])), abs=0.02)  # R8.8: end fits
    # tows from both neighbours are among them: the host's own 17 tows do not cover it
    assert np.degrees(np.ptp(got)) > 0.02
