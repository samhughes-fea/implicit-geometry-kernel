"""Closure checks for typed vectors and tensors (plan CR14, issue #295).

Every vector or tensor the kernel returns carries its frame, its kind (vector or
pseudo-vector, decision 0025) and, written as a column, its Voigt order and shear
factor. These checks hold the maps to one definition: a round trip through any pair of
frames is the identity, a cross product taken in any frame's own components agrees with
the map of the cross product, a tensor acting on a vector commutes with every map, and
the typed maps agree with the kernel's older named transforms.
"""

import dataclasses
import itertools
import math

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import reference_axis
from implicit_geometry_kernel.blade.cut import CellPolygon, SectionWall
from implicit_geometry_kernel.blade.field import RunCurve
from implicit_geometry_kernel.blade.patch import PatchDistance, SurfaceTensors
from implicit_geometry_kernel.blade.probe import JetPlacement
from implicit_geometry_kernel.blade.reference_axis import AxisFrames
from implicit_geometry_kernel.frames import (
    FRAME_TAGS,
    MAPPED_FRAMES,
    CoordinateFrameTransforms,
    FrameAtlas,
    TypedTensors,
    TypedVectors,
    VoigtVectors,
    rotate_B_to_S,
    transform_vectors_swapped_to_B,
    typed_field,
)
from implicit_geometry_kernel.frames.tensors.typed import check_field_frames, field_unit, parse_unit
from implicit_geometry_kernel.integration.boundary.green import SecondMomentTensor
from implicit_geometry_kernel.mesh.shell.fields import CURVATURE_FIELD_FRAMES, NODE_FRAME_FIELD_FRAMES
from implicit_geometry_kernel.mesh.shell.frames import ElementAxes, ReferenceFrames
from implicit_geometry_kernel.mesh.shell.sizing import CurvatureMetric
from implicit_geometry_kernel.mesh.solid import SectionSolidMesh
from implicit_geometry_kernel.mesh.shell.types import ShellMesh

N = 7
RNG = np.random.default_rng(20261212)


def _rotations(n, *, reflect=False):
    q, r = np.linalg.qr(RNG.normal(size=(n, 3, 3)))
    q = q * np.sign(np.diagonal(r, axis1=1, axis2=2))[:, None, :]
    q = q * np.sign(np.linalg.det(q))[:, None, None]
    if reflect:
        q[:, 2] *= -1.0
    return q


ATLAS = FrameAtlas(twist=RNG.uniform(-1.5, 1.5, N), D=_rotations(N), C=_rotations(N, reflect=True), E=_rotations(N))
PAIRS = list(itertools.product(MAPPED_FRAMES, repeat=2))
VECTOR_KINDS = ("vector", "pseudo")


def _sym(n, dim=3):
    a = RNG.normal(size=(n, dim, dim))
    return a + np.swapaxes(a, -1, -2)


@pytest.mark.parametrize("kind", VECTOR_KINDS)
@pytest.mark.parametrize("source,target", PAIRS)
def test_vectors_round_trip_through_every_frame_pair(source, target, kind):
    v = TypedVectors(RNG.normal(size=(N, 3)), source, kind, ATLAS)
    there = v.to(target)
    assert there.frame == target and there.kind == kind
    assert there.to(source).values == pytest.approx(v.values, abs=1e-12)
    assert np.linalg.norm(there.values, axis=1) == pytest.approx(np.linalg.norm(v.values, axis=1), abs=1e-12)


@pytest.mark.parametrize("source,target", PAIRS)
def test_tensors_and_voigt_columns_round_trip_through_every_frame_pair(source, target):
    t = TypedTensors(_sym(N), source, ATLAS)
    assert t.to(target).to(source).values == pytest.approx(t.values, abs=1e-12)
    for shear in (1.0, 2.0, math.sqrt(2.0)):
        col = t.voigt(shear=shear)
        back = col.to(target).to(source)
        assert back.order == col.order and back.shear == shear and back.frame == source
        assert back.values == pytest.approx(col.values, abs=1e-12)


@pytest.mark.parametrize("source,target", PAIRS)
def test_cross_products_commute_with_every_map(source, target):
    """``(u x v)`` taken in the target's own components is the map of ``u x v``: the pseudo-vector sign."""
    u = TypedVectors(RNG.normal(size=(N, 3)), source, "vector", ATLAS)
    v = TypedVectors(RNG.normal(size=(N, 3)), source, "vector", ATLAS)
    w = u.cross(v)
    assert w.kind == "pseudo"
    assert u.to(target).cross(v.to(target)).values == pytest.approx(w.to(target).values, abs=1e-12)
    # a moment arm crossed with a pseudo-vector is a vector again
    m = u.cross(w)
    assert m.kind == "vector"
    assert u.to(target).cross(w.to(target)).values == pytest.approx(m.to(target).values, abs=1e-12)


@pytest.mark.parametrize("source,target", PAIRS)
def test_a_tensor_acting_on_a_vector_commutes_with_every_map(source, target):
    t = TypedTensors(_sym(N), source, ATLAS)
    v = TypedVectors(RNG.normal(size=(N, 3)), source, "vector", ATLAS)
    tv = np.einsum("nij,nj->ni", t.values, v.values)
    got = np.einsum("nij,nj->ni", t.to(target).values, v.to(target).values)
    assert got == pytest.approx(TypedVectors(tv, source, "vector", ATLAS).to(target).values, abs=1e-12)


PLANAR = ("xyz", "B", "S", "S'")


@pytest.mark.parametrize("source,target", list(itertools.product(PLANAR, repeat=2)))
def test_in_plane_components_round_trip_between_frames_sharing_the_span_axis(source, target):
    t = TypedTensors(_sym(N, 2), source, ATLAS)
    v = TypedVectors(RNG.normal(size=(N, 2)), source, "vector", ATLAS)
    assert t.to(target).to(source).values == pytest.approx(t.values, abs=1e-12)
    assert v.to(target).to(source).values == pytest.approx(v.values, abs=1e-12)
    assert t.voigt().to(target).tensor().values == pytest.approx(t.to(target).values, abs=1e-12)


def test_in_plane_components_refuse_a_frame_with_another_third_axis():
    with pytest.raises(ValueError, match="third axis"):
        TypedTensors(_sym(N, 2), "B", ATLAS).to("D")


def test_the_swapped_order_matches_R1_27_and_R1_28():
    v = RNG.normal(size=(N, 3))
    for kind, pseudo in (("vector", False), ("pseudo", True)):
        got = TypedVectors(v, "xyz", kind).to("B").values
        assert got == pytest.approx(transform_vectors_swapped_to_B(v, pseudo=pseudo), abs=0.0)


def test_station_frame_S_matches_the_named_twist_maps():
    th = ATLAS.twist
    v = RNG.normal(size=(N, 3))
    s = TypedVectors(v, "B", "vector", ATLAS).to("S").values
    for i in range(N):
        assert s[i, :2] == pytest.approx(rotate_B_to_S(v[i:i + 1, :2], th[i])[0], abs=1e-12)
        assert s[i, 2] == v[i, 2]
    # second moments (R1.19)-(R1.21): Ixx = int Y^2, Iyy = int X^2 in B
    tf = CoordinateFrameTransforms()
    ixx, iyy, ixy = 3.0, 1.5, -0.4
    for theta in (0.3, -1.1):
        tb = TypedTensors(np.array([[iyy, ixy], [ixy, ixx]]), "B", FrameAtlas(twist=theta))
        ts = tb.to("S").values
        sxx, syy, sxy = tf.transform_second_moments_B_to_S(ixx, iyy, ixy, twist_deg=math.degrees(theta))
        assert (ts[1, 1], ts[0, 0], ts[0, 1]) == pytest.approx((sxx, syy, sxy), abs=1e-12)
    # bending moments (R1.16), argument order (M_Y, M_X); a proper rotation keeps the pseudo-vector sign
    my, mx = 2.0, -0.7
    for theta in (0.3, -1.1):
        ms = TypedVectors(np.array([mx, my, 0.0]), "B", "pseudo", FrameAtlas(twist=theta)).to("S").values
        my_s, mx_s = tf.transform_moments_B_to_S(my, mx, twist_deg=math.degrees(theta))
        assert (ms[1], ms[0]) == pytest.approx((my_s, mx_s), abs=1e-12)


def test_voigt_columns_say_their_order_and_shear():
    t = np.array([[1.0, 0.25, 0.0], [0.25, 2.0, 0.5], [0.0, 0.5, 3.0]])
    col = TypedTensors(t, "xyz").voigt(shear=2.0)
    assert col.order == ("11", "22", "33", "23", "13", "12")
    assert col.values == pytest.approx([1.0, 2.0, 3.0, 1.0, 0.0, 0.5])
    other = TypedTensors(t, "xyz").voigt(order=("11", "22", "33", "12", "13", "23"))
    assert other.values == pytest.approx([1.0, 2.0, 3.0, 0.25, 0.0, 0.5])
    assert other.tensor().values == pytest.approx(t)
    with pytest.raises(ValueError, match="each of the 6"):
        TypedTensors(t, "xyz").voigt(order=("11", "22", "33", "12", "12", "23"))
    with pytest.raises(ValueError, match="positive"):
        TypedTensors(t, "xyz").voigt(shear=0.0)
    with pytest.raises(ValueError):
        VoigtVectors(np.zeros(4), "xyz", ("11", "22", "12"), 1.0)


def test_the_kernel_maps_only_its_own_frames():
    for foreign in ("M", "R"):
        with pytest.raises(ValueError, match="does not map"):
            TypedVectors(np.ones(3), "B", "vector").to(foreign)
        with pytest.raises(ValueError, match="does not map"):
            TypedTensors(np.eye(3), foreign).to("B")
    assert set(MAPPED_FRAMES) | {"M", "R"} == set(FRAME_TAGS)


def test_points_map_only_between_frames_with_one_origin():
    p = TypedVectors(RNG.normal(size=(N, 3)), "xyz", "point", ATLAS)
    assert p.to("B").values == pytest.approx(p.values[:, [1, 0, 2]])
    with pytest.raises(ValueError, match="one origin"):
        p.to("S")


def test_a_frame_without_its_basis_says_what_it_needs():
    with pytest.raises(ValueError, match="needs the twist"):
        TypedVectors(np.ones(3), "B", "vector").to("S")
    with pytest.raises(ValueError, match="needs its basis"):
        TypedVectors(np.ones(3), "B", "vector").to("E")
    with pytest.raises(ValueError, match="orthonormal"):
        FrameAtlas(E=2.0 * np.eye(3))


# ----------------------------------------------------------------------------- kernel outputs

DECLARED = (AxisFrames, SurfaceTensors, PatchDistance, ReferenceFrames, ElementAxes, CurvatureMetric,
            SecondMomentTensor, SectionWall, CellPolygon, ShellMesh, JetPlacement, RunCurve, SectionSolidMesh)


@pytest.mark.parametrize("cls", DECLARED, ids=lambda c: c.__name__)
def test_every_array_field_of_a_kernel_output_declares_its_frame(cls):
    assert check_field_frames(cls) == []
    arrays = {f.name for f in dataclasses.fields(cls) if "ndarray" in str(f.type)}
    assert arrays <= set(cls.FIELD_FRAMES), sorted(arrays - set(cls.FIELD_FRAMES))
    names = {f.name for f in dataclasses.fields(cls)} | {n for n in dir(cls) if isinstance(getattr(cls, n, None), property)}
    assert set(cls.FIELD_FRAMES) <= names
    assert set(getattr(cls, "FIELD_ATLAS", {}).values()) <= names


def test_dict_outputs_declare_their_frames():
    for decl in (CURVATURE_FIELD_FRAMES, NODE_FRAME_FIELD_FRAMES):
        holder = type("Declared", (), {"FIELD_FRAMES": decl})
        assert check_field_frames(holder) == []


def _blade(offset):
    foil = Airfoil.naca4("0018")
    zs = np.linspace(0.0, 4.0, 21)
    stations = [Station(float(z), 1.0, foil, twist=20.0 - 3.0 * float(z), pitch_axis=0.3, offset=tuple(offset(z)))
                for z in zs]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3, span_interp="pchip", trailing_edge="pinch")


@pytest.mark.parametrize("offset", [lambda z: (0.0, 0.0), lambda z: (0.03 * z * z, 0.04 * z * z)],
                         ids=["straight", "bent"])
def test_the_darboux_vector_reads_in_B_without_help(offset):
    """``AxisFrames.kappa`` is in D; typed, it carries D's bases and maps to ``xyz`` and B (decision 0035)."""
    frames = reference_axis(_blade(offset)).frames([0.5, 1.5, 2.5, 3.5])
    kappa = typed_field(frames, "kappa")
    assert kappa.frame == "D" and kappa.kind == "pseudo"
    omega = np.einsum("ni,nij->nj", frames.kappa, frames.frame)  # sum_i k_i d_i in xyz
    assert kappa.to("xyz").values == pytest.approx(omega, abs=1e-12)
    assert kappa.to("B").values == pytest.approx(transform_vectors_swapped_to_B(omega, pseudo=True), abs=1e-12)
    # the frame's own axes read as the identity in D
    rows = typed_field(frames, "frame")
    assert rows.to("D").values == pytest.approx(np.broadcast_to(np.eye(3), rows.values.shape), abs=1e-12)


def test_a_curvature_tensor_in_its_principal_frame_is_diagonal_in_voigt():
    """``b = k1 d1 d1^T + k2 d2 d2^T`` (decision 0029) in E with rows (d1, d2, n): (k1, k2, 0, 0, 0, 0)."""
    q = _rotations(N)
    k1, k2 = RNG.normal(size=N), RNG.normal(size=N)
    b = k1[:, None, None] * np.einsum("ni,nj->nij", q[:, 0], q[:, 0]) + k2[:, None, None] * np.einsum("ni,nj->nij", q[:, 1], q[:, 1])
    out = {"b": b, "d1": q[:, 0], "d2": q[:, 1], "normal": q[:, 2]}
    col = typed_field(out, "b", declared=CURVATURE_FIELD_FRAMES).to("E", FrameAtlas(E=q)).voigt(shear=2.0)
    want = np.zeros((N, 6))
    want[:, 0], want[:, 1] = k1, k2
    assert col.values == pytest.approx(want, abs=1e-12)


def test_second_moments_read_in_B_by_their_frame_not_their_names():
    t = SecondMomentTensor(2.0, np.array([0.1, -0.2]), np.array([[5.0, 0.3], [0.3, 1.0]]))
    in_b = typed_field(t, "matrix").to("B").values
    assert in_b == pytest.approx(np.array([[t.Ixx, t.Ixy], [t.Ixy, t.Iyy]]))
    assert typed_field(t, "centroid").to("B").values == pytest.approx([-0.2, 0.1])


# ----------------------------------------------------------------------------- units (plan RB11)

@pytest.mark.parametrize("unit, exp, canonical", [
    ("1", {}, "1"), ("m", {"m": 1}, "m"), ("m^4", {"m": 4}, "m^4"), ("1/m", {"m": -1}, "1/m"),
    ("1/m^2", {"m": -2}, "1/m^2"), ("rad/m", {"rad": 1, "m": -1}, "rad/m"), ("m.m/m", {"m": 1}, "m"),
    ("m.rad", {"m": 1, "rad": 1}, "m.rad"), ("m/m", {}, "1"),
])
def test_units_parse_to_exponents_of_the_metre_and_the_radian(unit, exp, canonical):
    assert parse_unit(unit) == exp
    assert TypedVectors(np.ones(3), "xyz", "vector", unit=unit).unit == canonical


@pytest.mark.parametrize("bad", ["", "kg", "m^-1", "m^0", "1/", "m/m/m", "meters", "m^x"])
def test_a_unit_outside_the_grammar_is_refused(bad):
    with pytest.raises(ValueError):
        parse_unit(bad)


def test_a_label_is_not_a_unit_of_components():
    assert parse_unit("index") is None and parse_unit("mixed") is None
    with pytest.raises(ValueError, match="labels"):
        TypedTensors(np.eye(3), "xyz", unit="index")


def test_maps_keep_the_unit_and_a_cross_product_multiplies_units():
    q = _rotations(N)
    x = TypedVectors(RNG.normal(size=(N, 3)), "xyz", "vector", unit="m")
    k = TypedVectors(RNG.normal(size=(N, 3)), "xyz", "pseudo", unit="1/m")
    assert x.to("E", FrameAtlas(E=q)).unit == "m" and x.to("B").unit == "m"
    assert x.cross(k).unit == "1" and x.cross(x).unit == "m^2" and k.cross(k).unit == "1/m^2"
    assert x.cross(TypedVectors(np.ones(3), "xyz", "vector")).unit is None  # unstated stays unstated
    t = TypedTensors(np.eye(3), "xyz", unit="m^4")
    col = t.to("B").voigt(shear=2.0)
    assert col.unit == "m^4" and col.tensor().unit == "m^4" and col.to("xyz").unit == "m^4"


@pytest.mark.parametrize("cls", DECLARED, ids=lambda c: c.__name__)
def test_every_declared_field_states_its_unit_and_typed_fields_carry_it(cls):
    for name, (_frame, kind, unit) in cls.FIELD_FRAMES.items():
        assert field_unit(cls, name) == unit
        if kind in ("point", "vector", "pseudo", "tensor"):
            assert parse_unit(unit) is not None, (cls.__name__, name)


def test_typed_fields_carry_their_declared_units():
    t = SecondMomentTensor(2.0, np.array([0.1, -0.2]), np.array([[5.0, 0.3], [0.3, 1.0]]))
    assert typed_field(t, "matrix").to("B").unit == "m^4"
    frames = reference_axis(_blade(lambda z: (0.0, 0.0))).frames([1.0])
    assert typed_field(frames, "kappa").unit == "1/m" and typed_field(frames, "point").unit == "m"
    assert field_unit(frames, "s") == "m" and field_unit(frames, "ds_dz") == "1"
    assert field_unit({}, "theta", declared=CURVATURE_FIELD_FRAMES) == "rad"
    with pytest.raises(KeyError):
        field_unit(frames, "nonexistent")


def test_a_declaration_without_a_unit_or_with_a_wrong_one_is_a_problem():
    two = type("Old", (), {"FIELD_FRAMES": {"x": ("xyz", "point")}})
    assert "declare (frame, kind, unit)" in check_field_frames(two)[0]
    bad = type("Bad", (), {"FIELD_FRAMES": {"x": ("xyz", "point", "1/m"), "i": ("xyz", "vector", "index"),
                                              "f": (None, "scalar", "mixed"), "u": (None, "scalar", "kg")}})
    problems = " ".join(check_field_frames(bad))
    assert "a point is in m" in problems and "only scalars are 'index'" in problems
    assert "only parameter components are 'mixed'" in problems and "'kg'" in problems
