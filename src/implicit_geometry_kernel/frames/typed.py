"""Typed vectors and symmetric tensors: components that carry their frame (plan CR14).

A bare ``(n, 3)`` array does not say which frame its components are in, whether it
is a point, a vector or a pseudo-vector, or, for a symmetric tensor written as a
column, in which order and with which shear factor. Each caller then supplies the
missing half of the convention, and a wrong guess is a sign error (CF-004, CF-005).
The types here carry all of it, so :meth:`TypedVectors.to` and
:meth:`TypedTensors.to` need nothing from the caller but the target frame.

Frames
------
Every kernel frame is an orthonormal basis given by its rows in the kernel's
Cartesian order ``xyz`` (R1, Section 2, item 11): components in frame ``F`` are
``v_F = Q_F v_xyz``. The maps follow (R1.27)-(R1.29) and (R1.4):

``xyz``
    ``Q = I``. Cuts, meshes, the reference axis and every 3D output are built here.
``B``
    ``Q = P3`` (swap the first two components). A reflection: ``det Q = -1``.
``S``, ``S'``
    B turned back by the twist ``theta`` (frames sign, R1.3) about ``Z``. Free
    vectors read the same in S and S′; only points differ (their origins).
``D``
    The axis section frame of decision 0035: rows ``d1`` (chord, towards the
    trailing edge), ``d2 = d3 x d1``, ``d3`` the axis tangent, as
    :class:`~implicit_geometry_kernel.blade.reference_axis.AxisFrames` returns them.
``C``, ``E``
    The contour and laminate frames, one basis per point, given by their rows.

``M`` (ply material) belongs to the constitutive package and ``R`` (rotor) needs the
turbine, which the kernel does not hold; a map into or out of either is refused. The kernel moves geometry only: these maps carry components between its
frames and never make, sum or apply a load, a strain or a stiffness (decision 0022).

Kinds
-----
``"vector"`` (displacement, tangent, normal, force) maps by ``Q``. ``"pseudo"``
(moment, rotation, curvature vector, twist rate, Darboux vector) maps by
``det(Q) Q``, so a cross product taken in any frame's own components agrees with
the one taken in ``xyz`` (decision 0025). ``"point"`` maps like a vector but only
between frames that share an origin (``xyz`` and ``B``); use
:func:`~implicit_geometry_kernel.frames.transform_points_S_to_B` and its relatives
for the others. A symmetric 2-tensor (second moment of area, curvature tensor,
metric) maps by ``Q T Q^T``.

Voigt order and shear factor
----------------------------
:meth:`TypedTensors.voigt` writes a symmetric tensor as a column in a stated
``order`` (pairs of 1-based indices, ``("11", "22", "12")`` by default in 2D and
``("11", "22", "33", "23", "13", "12")`` in 3D) with a stated ``shear`` factor on
the off-diagonal entries (1: tensor components; 2: engineering shear;
``sqrt(2)``: Mandel). The column remembers both, so it converts back without help.
This is notation for the kernel's own geometric tensors; a laminate's or a
material's Voigt convention stays with the constitutive package.

Public API
----------
TypedVectors, TypedTensors, VoigtVectors, FrameAtlas, typed_field, MAPPED_FRAMES,
FOREIGN_FRAMES, VOIGT_2D, VOIGT_3D.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import Any, Literal, Mapping, Optional, Union

import numpy as np
import numpy.typing as npt

from implicit_geometry_kernel.frames.frame_tags import FRAME_TAGS, FrameTag, require_frame_tag
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

VectorKind = Literal["point", "vector", "pseudo"]
VECTOR_KINDS: tuple[str, ...] = ("point", "vector", "pseudo")

#: Frames the kernel maps between: one global basis, two station frames, three per-point bases.
MAPPED_FRAMES: tuple[FrameTag, ...] = ("xyz", "B", "S", "S'", "D", "C", "E")
#: Frames the kernel names but never maps into, and why: they are not geometry.
FOREIGN_FRAMES: Mapping[str, str] = {
    "M": "M (ply material) belongs to the constitutive package: it needs a ply angle, which is not geometry",
    "R": "R (rotor) needs the turbine (hub, azimuth, precone), which the kernel does not hold",
}
#: Frames whose origin is the same, so points map between them.
_POINT_FRAMES = frozenset({"xyz", "B"})
#: Per-point frames given by their rows in ``xyz``.
_BASIS_FRAMES = ("D", "C", "E")

#: Default Voigt orders: pairs of 1-based indices.
VOIGT_2D: tuple[str, ...] = ("11", "22", "12")
VOIGT_3D: tuple[str, ...] = ("11", "22", "33", "23", "13", "12")

_P3 = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
#: A basis is orthonormal, and two frames share their third axis, to round-off.
_ORTHO_TOL = DEFAULT_TOLERANCES.coincident


def _check_mapped(tag: str) -> FrameTag:
    t = require_frame_tag(tag)
    if t in FOREIGN_FRAMES:
        raise ValueError(f"ERROR: the kernel does not map into or out of {t}: {FOREIGN_FRAMES[t]}")
    return t


@dataclass(frozen=True)
class FrameAtlas:
    """What the station and per-point frames need: the twist and the bases.

    Attributes
    ----------
    twist:
        ``theta`` in radians, the frames sign of (R1.3) (``BladeGeometry``'s
        ``tau`` is ``-theta``), scalar or one per point. Needed for ``S`` and ``S'``.
    D, C, E:
        Bases, ``(3, 3)`` or ``(n, 3, 3)``, rows the frame's unit axes in ``xyz``.
        Each must be orthonormal; its determinant (+1 or -1) is kept, so a
        left-handed basis carries pseudo-vectors correctly too.
    """

    twist: Optional[npt.NDArray[np.float64]] = None
    D: Optional[npt.NDArray[np.float64]] = None
    C: Optional[npt.NDArray[np.float64]] = None
    E: Optional[npt.NDArray[np.float64]] = None

    def __post_init__(self) -> None:
        if self.twist is not None:
            object.__setattr__(self, "twist", np.asarray(self.twist, dtype=np.float64))
        for tag in _BASIS_FRAMES:
            rows = getattr(self, tag)
            if rows is None:
                continue
            q = np.asarray(rows, dtype=np.float64)
            if q.shape[-2:] != (3, 3):
                raise ValueError(f"basis {tag} must have shape (..., 3, 3); got {q.shape}")
            err = np.abs(np.einsum("...ij,...kj->...ik", q, q) - np.eye(3)).max(initial=0.0)
            if err > _ORTHO_TOL:
                raise ValueError(f"basis {tag} is not orthonormal (largest error {err:.3g})")
            object.__setattr__(self, tag, q)

    def merged(self, other: Optional["FrameAtlas"]) -> "FrameAtlas":
        """This atlas with every entry ``other`` sets taken from ``other``.

        Parameters
        ----------
        other : FrameAtlas or None
            Atlas whose set entries win.

        Returns
        -------
        FrameAtlas
            The merged atlas; ``self`` when ``other`` is None.
        """
        if other is None:
            return self
        return FrameAtlas(**{k: (getattr(other, k) if getattr(other, k) is not None else getattr(self, k))
                             for k in ("twist", "D", "C", "E")})

    def basis(self, tag: str) -> npt.NDArray[np.float64]:
        """``Q_F``, ``(3, 3)`` or ``(n, 3, 3)``: components in ``tag`` are ``Q_F v_xyz``.

        Parameters
        ----------
        tag : str
            Frame tag.

        Returns
        -------
        numpy.ndarray
            ``Q_F``, ``(3, 3)`` or ``(n, 3, 3)``.
        """
        t = _check_mapped(tag)
        if t == "xyz":
            return np.eye(3)
        if t == "B":
            return _P3.copy()
        if t in ("S", "S'"):
            if self.twist is None:
                raise ValueError(f"frame {t} needs the twist: FrameAtlas(twist=theta)")
            th = self.twist
            c, s = np.cos(th), np.sin(th)
            q = np.zeros(th.shape + (3, 3))
            # v_S = Q(theta)^T v_B with Q(theta) of (R1.4); v_B = P3 v_xyz
            q[..., 0, 0], q[..., 0, 1] = c, -s
            q[..., 1, 0], q[..., 1, 1] = s, c
            q[..., 2, 2] = 1.0
            return q @ _P3
        rows = getattr(self, t)
        if rows is None:
            raise ValueError(f"frame {t} needs its basis: FrameAtlas({t}=rows in xyz)")
        return np.asarray(rows)

    @classmethod
    def from_axis_frames(cls, frames: Any) -> "FrameAtlas":
        """The ``D`` bases of an :class:`~implicit_geometry_kernel.blade.reference_axis.AxisFrames`."""
        return cls(D=np.asarray(frames.frame, dtype=np.float64))


def _expand(q: npt.NDArray[np.float64], lead: tuple[int, ...]) -> npt.NDArray[np.float64]:
    """Per-point ``q`` ``(n, 3, 3)`` broadcast against values whose leading shape starts with ``n``."""
    if q.ndim == 2:
        return q
    extra = len(lead) - (q.ndim - 2)
    if extra < 0:
        raise ValueError(f"{q.shape[:-2]} bases for values of leading shape {lead}")
    return q.reshape(q.shape[:-2] + (1,) * extra + (3, 3))


def _map(q_from: npt.NDArray[np.float64], q_to: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """``Q_to Q_from^T``: components in the source frame to the target frame."""
    return q_to @ np.swapaxes(q_from, -1, -2)


def _plane_check(m: npt.NDArray[np.float64], what: str) -> None:
    """Both frames must share their third axis (up to sign) to carry in-plane components."""
    if np.abs(np.abs(m[..., 2, 2]) - 1.0).max(initial=0.0) > _ORTHO_TOL:
        raise ValueError(f"{what}: the two frames do not share their third axis, so in-plane components do not map")


@dataclass(frozen=True)
class TypedVectors:
    """Vector components with their frame and kind.

    Attributes
    ----------
    values:
        Components, ``(..., 3)``, or ``(..., 2)`` for in-plane components on the
        frame's first two axes.
    frame:
        A ``FrameTag``.
    kind:
        ``"point"``, ``"vector"`` or ``"pseudo"``.
    atlas:
        Twist and bases the frame needs, carried with the values.
    """

    values: npt.NDArray[np.float64]
    frame: FrameTag
    kind: VectorKind
    atlas: FrameAtlas = field(default_factory=FrameAtlas)

    def __post_init__(self) -> None:
        v = np.asarray(self.values, dtype=np.float64)
        if v.shape[-1:] not in ((3,), (2,)):
            raise ValueError(f"values must have shape (..., 3) or (..., 2); got {v.shape}")
        if self.kind not in VECTOR_KINDS:
            raise ValueError(f"kind must be one of {VECTOR_KINDS}; got {self.kind!r}")
        object.__setattr__(self, "values", v)
        object.__setattr__(self, "frame", require_frame_tag(self.frame))

    def to(self, frame: str, atlas: Optional[FrameAtlas] = None) -> "TypedVectors":
        """The same vectors in ``frame``; ``atlas`` adds or overrides what the frames need.

        Parameters
        ----------
        frame : str
            Target frame tag.
        atlas : FrameAtlas, optional
            Bases that add to or override the carried atlas.

        Returns
        -------
        TypedVectors
            The vectors in ``frame``.
        """
        target = _check_mapped(frame)
        _check_mapped(self.frame)
        at = self.atlas.merged(atlas)
        if self.kind == "point" and not {self.frame, target} <= _POINT_FRAMES:
            raise ValueError(
                f"points map only between frames with one origin {sorted(_POINT_FRAMES)}; "
                "use frames.transform_points_* for S, S' and the per-point frames")
        if target == self.frame:
            return replace(self, atlas=at)
        v = self.values
        planar = v.shape[-1] == 2
        v3 = np.concatenate([v, np.zeros(v.shape[:-1] + (1,))], axis=-1) if planar else v
        lead = v3.shape[:-1]
        m = _map(_expand(at.basis(self.frame), lead), _expand(at.basis(target), lead))
        if planar:
            _plane_check(m, f"{self.frame} to {target}")
        out = np.einsum("...ij,...j->...i", m, v3)
        if self.kind == "pseudo":
            out = out * np.linalg.det(m)[..., None]
        return TypedVectors(out[..., :2] if planar else out, target, self.kind, at)

    def cross(self, other: "TypedVectors") -> "TypedVectors":
        """``self x other`` in this frame's own components; a pseudo-vector if both are vectors.

        Parameters
        ----------
        other : TypedVectors
            Vectors in the same frame.

        Returns
        -------
        TypedVectors
            The cross product.
        """
        o = other.to(self.frame, self.atlas)
        if self.values.shape[-1] != 3 or o.values.shape[-1] != 3:
            raise ValueError("cross needs three components")
        kinds = {self.kind, o.kind}
        if "point" in kinds:
            raise ValueError("cross of a point is not frame-independent; take differences first")
        kind: VectorKind = "pseudo" if self.kind == o.kind else "vector"
        return TypedVectors(np.cross(self.values, o.values), self.frame, kind, self.atlas)


def _pairs(order: tuple[str, ...]) -> list[tuple[int, int]]:
    out = []
    for p in order:
        if len(p) != 2 or not p.isdigit():
            raise ValueError(f"a Voigt entry is two 1-based indices such as '12'; got {p!r}")
        i, j = int(p[0]) - 1, int(p[1]) - 1
        out.append((min(i, j), max(i, j)))
    return out


def _check_order(order: tuple[str, ...], dim: int) -> list[tuple[int, int]]:
    pairs = _pairs(order)
    want = {(i, j) for i in range(dim) for j in range(i, dim)}
    if set(pairs) != want or len(pairs) != len(want):
        raise ValueError(f"order {order} must list each of the {len(want)} independent entries of a {dim}x{dim} tensor once")
    return pairs


@dataclass(frozen=True)
class TypedTensors:
    """Symmetric 2-tensor components with their frame.

    Attributes
    ----------
    values:
        ``(..., 3, 3)``, or ``(..., 2, 2)`` in the plane of the frame's first two axes.
    frame:
        A ``FrameTag``.
    atlas:
        Twist and bases the frame needs.
    """

    values: npt.NDArray[np.float64]
    frame: FrameTag
    atlas: FrameAtlas = field(default_factory=FrameAtlas)

    def __post_init__(self) -> None:
        t = np.asarray(self.values, dtype=np.float64)
        if t.shape[-2:] not in ((3, 3), (2, 2)):
            raise ValueError(f"values must have shape (..., 3, 3) or (..., 2, 2); got {t.shape}")
        object.__setattr__(self, "values", t)
        object.__setattr__(self, "frame", require_frame_tag(self.frame))

    @property
    def dim(self) -> int:
        return int(self.values.shape[-1])

    def to(self, frame: str, atlas: Optional[FrameAtlas] = None) -> "TypedTensors":
        """The same tensors in ``frame``: ``M T M^T`` with ``M`` the map between the frames.

        Parameters
        ----------
        frame : str
            Target frame tag.
        atlas : FrameAtlas, optional
            Bases that add to or override the carried atlas.

        Returns
        -------
        TypedTensors
            The tensors in ``frame``.
        """
        target = _check_mapped(frame)
        _check_mapped(self.frame)
        at = self.atlas.merged(atlas)
        if target == self.frame:
            return replace(self, atlas=at)
        t = self.values
        planar = self.dim == 2
        if planar:
            t3 = np.zeros(t.shape[:-2] + (3, 3))
            t3[..., :2, :2] = t
        else:
            t3 = t
        lead = t3.shape[:-2]
        m = _map(_expand(at.basis(self.frame), lead), _expand(at.basis(target), lead))
        if planar:
            _plane_check(m, f"{self.frame} to {target}")
        out = m @ t3 @ np.swapaxes(m, -1, -2)
        return TypedTensors(out[..., :2, :2] if planar else out, target, at)

    def voigt(self, order: Optional[tuple[str, ...]] = None, shear: float = 1.0) -> "VoigtVectors":
        """The tensors as columns in ``order`` with ``shear`` times each off-diagonal entry.

        Parameters
        ----------
        order : tuple of str, optional
            Component order as index pairs; default the 2-D or 3-D Voigt order.
        shear : float, optional
            Factor on each off-diagonal entry: 1, 2 or sqrt(2) (default 1).

        Returns
        -------
        VoigtVectors
            The columns.

        Raises
        ------
        ValueError
            If ``shear`` is not a positive number or ``order`` is not a valid order.
        """
        order = tuple(order) if order is not None else (VOIGT_2D if self.dim == 2 else VOIGT_3D)
        pairs = _check_order(order, self.dim)
        if not (shear > 0.0 and math.isfinite(shear)):
            raise ValueError(f"shear must be a positive number; got {shear!r}")
        t = self.values
        cols = [t[..., i, j] * (1.0 if i == j else shear) for i, j in pairs]
        return VoigtVectors(np.stack(cols, axis=-1), self.frame, order, float(shear), self.atlas)


@dataclass(frozen=True)
class VoigtVectors:
    """A symmetric tensor as a column, with the order and shear factor that read it back.

    Attributes
    ----------
    values:
        ``(..., 3)`` (2D) or ``(..., 6)`` (3D).
    frame:
        A ``FrameTag``.
    order:
        Pairs of 1-based indices, one per column entry.
    shear:
        The factor on each off-diagonal entry (1 tensor, 2 engineering, ``sqrt(2)`` Mandel).
    atlas:
        Twist and bases the frame needs.
    """

    values: npt.NDArray[np.float64]
    frame: FrameTag
    order: tuple[str, ...]
    shear: float
    atlas: FrameAtlas = field(default_factory=FrameAtlas)

    def __post_init__(self) -> None:
        v = np.asarray(self.values, dtype=np.float64)
        dim = {3: 2, 6: 3}.get(v.shape[-1]) if v.ndim else None
        if dim is None:
            raise ValueError(f"values must have shape (..., 3) or (..., 6); got {v.shape}")
        _check_order(tuple(self.order), dim)
        object.__setattr__(self, "values", v)
        object.__setattr__(self, "order", tuple(self.order))
        object.__setattr__(self, "frame", require_frame_tag(self.frame))

    def tensor(self) -> TypedTensors:
        """The full symmetric tensor.

        Returns
        -------
        TypedTensors
            The tensor.
        """
        dim = 2 if self.values.shape[-1] == 3 else 3
        t = np.zeros(self.values.shape[:-1] + (dim, dim))
        for k, (i, j) in enumerate(_pairs(self.order)):
            val = self.values[..., k] / (1.0 if i == j else self.shear)
            t[..., i, j] = val
            t[..., j, i] = val
        return TypedTensors(t, self.frame, self.atlas)

    def to(self, frame: str, atlas: Optional[FrameAtlas] = None) -> "VoigtVectors":
        """The column in ``frame``, same order and shear factor.

        Parameters
        ----------
        frame : str
            Target frame tag.
        atlas : FrameAtlas, optional
            Bases that add to or override the carried atlas.

        Returns
        -------
        VoigtVectors
            The column in ``frame``.
        """
        return self.tensor().to(frame, atlas).voigt(self.order, self.shear)


Typed = Union[TypedVectors, TypedTensors]

#: Kinds a field declaration may name.
FIELD_KINDS: tuple[str, ...] = VECTOR_KINDS + ("tensor", "scalar", "parametric")


def _atlas_of(obj: Any) -> FrameAtlas:
    names = getattr(type(obj), "FIELD_ATLAS", {})
    return FrameAtlas(**{tag: np.asarray(getattr(obj, name)) for tag, name in names.items()})


def typed_field(obj: Any, name: str, *, declared: Optional[Mapping[str, Any]] = None) -> Typed:
    """A declared array field of a kernel output, typed.

    The output's class declares ``FIELD_FRAMES`` (field name to ``(frame, kind)``)
    and, for per-point frames, ``FIELD_ATLAS`` (frame tag to the field holding its
    bases), so the result carries everything its ``to`` needs. An output returned
    as a dict is read with its module's declaration passed as ``declared``
    (``mesh.shell.fields.CURVATURE_FIELD_FRAMES``, ``NODE_FRAME_FIELD_FRAMES``).

    Parameters
    ----------
    obj : object
        A kernel output, or a dict of arrays.
    name : str
        Field name.
    declared : collections.abc.Mapping, optional
        Declaration to use for a dict output.

    Returns
    -------
    TypedVectors or TypedTensors
        The field, typed.

    Raises
    ------
    KeyError
        If ``name`` is not declared on the output.
    ValueError
        If the field is a scalar or in patch parameters, not in a frame.
    """
    decl = declared if declared is not None else getattr(type(obj), "FIELD_FRAMES", None)
    if decl is None or name not in decl:
        raise KeyError(f"{type(obj).__name__} declares no frame for {name!r}")
    frame, kind = decl[name]
    if kind in ("scalar", "parametric"):
        raise ValueError(f"{type(obj).__name__}.{name} is {kind}, not in a frame")
    raw = obj[name] if isinstance(obj, Mapping) else getattr(obj, name)
    values = np.asarray(raw, dtype=np.float64)
    atlas = FrameAtlas() if isinstance(obj, Mapping) else _atlas_of(obj)
    if kind == "tensor":
        return TypedTensors(values, frame, atlas)
    return TypedVectors(values, frame, kind, atlas)  # type: ignore[arg-type]


def check_field_frames(cls: type) -> list[str]:
    """Problems with ``cls``'s ``FIELD_FRAMES`` and ``FIELD_ATLAS`` declarations (empty when sound)."""
    problems = []
    decl = getattr(cls, "FIELD_FRAMES", None)
    if decl is None:
        return [f"{cls.__name__} has no FIELD_FRAMES"]
    for name, spec in decl.items():
        frame, kind = spec
        if kind not in FIELD_KINDS:
            problems.append(f"{cls.__name__}.{name}: kind {kind!r} not in {FIELD_KINDS}")
        if kind in ("scalar", "parametric"):
            if frame is not None:
                problems.append(f"{cls.__name__}.{name}: a {kind} field has no frame")
        elif frame not in FRAME_TAGS:
            problems.append(f"{cls.__name__}.{name}: frame {frame!r} is not a FrameTag")
    for tag, name in getattr(cls, "FIELD_ATLAS", {}).items():
        if tag not in _BASIS_FRAMES:
            problems.append(f"{cls.__name__}: FIELD_ATLAS key {tag!r} is not one of {_BASIS_FRAMES}")
    return problems


__all__ = [
    "FIELD_KINDS",
    "FOREIGN_FRAMES",
    "FrameAtlas",
    "MAPPED_FRAMES",
    "TypedTensors",
    "TypedVectors",
    "VECTOR_KINDS",
    "VOIGT_2D",
    "VOIGT_3D",
    "VoigtVectors",
    "check_field_frames",
    "typed_field",
]
