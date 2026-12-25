"""Batched SDF evaluation with integer feature ids (``meta``).

Contract (2.5-D): ``evaluate`` takes ``(N, 3)`` points ``(x, y, z)``. ``phi`` is
1-Lipschitz in ``(x, y)`` at fixed ``z``. ``meta`` is a feature id or ``NO_FEATURE``.
This is not a Euclidean 3-D SDF: ``d phi / d z`` follows the planform.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Sequence
from dataclasses import dataclass, field
from enum import Enum

import numpy as np

NO_FEATURE = -1


class FeatureKind(str, Enum):
    """Member kind stamped into ``FeatureSpec`` (same vocabulary as section labels).

    ``core`` fills a bay, ``stringer`` is a branch with a free end, ``transverse`` is a
    member lying in a section plane (rib, bulkhead, frame) and ``bond`` is an adhesive
    region. Where members overlap, the higher ``KIND_PRIORITY`` owns the point.
    """

    CAP = "cap"
    WEB = "web"
    SKIN = "skin"
    CORE = "core"
    STRINGER = "stringer"
    TRANSVERSE = "transverse"
    BOND = "bond"


KIND_PRIORITY = {
    FeatureKind.CORE.value: 0,
    FeatureKind.SKIN.value: 1,
    FeatureKind.WEB.value: 2,
    FeatureKind.STRINGER.value: 2,
    FeatureKind.CAP.value: 3,
    FeatureKind.TRANSVERSE.value: 4,
    FeatureKind.BOND.value: 5,
}


@dataclass(frozen=True)
class FieldSample:
    """``phi`` (signed distance), ``meta`` (feature id) and ``margin``, all shape ``(N,)``.

    ``margin`` is the smallest amount by which each point's label wins every
    combinator that chose it (decision 0056): positive where the label is settled,
    zero on a line where two labels switch, ``+inf`` where no combinator chose (a
    leaf, a tag). It is a value of the fields, not a length; where both children are
    1-Lipschitz, half of it bounds the distance to the switch line from below.
    ``None`` (the default) means ``+inf`` everywhere.
    """

    phi: np.ndarray
    meta: np.ndarray
    margin: np.ndarray | None = None

    def __post_init__(self) -> None:
        phi = np.asarray(self.phi, dtype=np.float64).reshape(-1)
        meta = np.asarray(self.meta, dtype=np.int32).reshape(-1)
        if phi.shape != meta.shape:
            raise ValueError(f"phi {phi.shape} and meta {meta.shape} shapes differ")
        if self.margin is None:
            margin = np.full(phi.shape, np.inf)
        else:
            margin = np.asarray(self.margin, dtype=np.float64).reshape(-1)
            if margin.shape != phi.shape:
                raise ValueError(f"phi {phi.shape} and margin {margin.shape} shapes differ")
        object.__setattr__(self, "phi", phi)
        object.__setattr__(self, "meta", meta)
        object.__setattr__(self, "margin", margin)



@dataclass(frozen=True)
class FeatureSpec:
    """One named region; ``id`` is the integer stamped into ``FieldSample.meta``."""

    id: int
    name: str
    kind: str = "skin"
    priority: int = 0


@dataclass
class FeatureTable:
    """Stable integer ids for wall labels (geometry only; no layup)."""

    _specs: list[FeatureSpec] = field(default_factory=list)
    _by_name: dict[str, FeatureSpec] = field(default_factory=dict)

    def add(self, name: str, kind: str = "skin", priority: int | None = None) -> FeatureSpec:
        """Add a label, or return the entry it already has.

        Parameters
        ----------
        name : str
            Wall label.
        kind : str, optional
            Region kind (default ``"skin"``), which sets the default priority.
        priority : int, optional
            Priority in a :class:`~implicit_geometry_kernel.sdf.nodes.tagged.PriorityUnionNode`; default from the kind.

        Returns
        -------
        FeatureSpec
            The entry (an existing one when ``name`` is already in the table).
        """
        hit = self._by_name.get(name)
        if hit is not None:
            return hit
        pri = KIND_PRIORITY.get(kind, 0) if priority is None else int(priority)
        spec = FeatureSpec(len(self._specs), name, kind, pri)
        self._specs.append(spec)
        self._by_name[name] = spec
        return spec

    def __getitem__(self, fid: int) -> FeatureSpec:
        return self._specs[fid]

    def by_name(self, name: str) -> FeatureSpec:
        """The entry of a label.

        Parameters
        ----------
        name : str
            Wall label.

        Returns
        -------
        FeatureSpec
            Its entry.

        Raises
        ------
        KeyError
            If the label is not in the table.
        """
        return self._by_name[name]

    def __len__(self) -> int:
        return len(self._specs)

    def __iter__(self):
        return iter(self._specs)


class EvalCache:
    """Memoises node results for one batch of points."""

    __slots__ = ("_store", "points")

    def __init__(self, points: np.ndarray) -> None:
        self.points = points
        self._store: dict[int, FieldSample] = {}

    def lookup(self, node: object) -> FieldSample | None:
        return self._store.get(id(node))

    def store(self, node: object, sample: FieldSample) -> None:
        self._store[id(node)] = sample


class SDFNode(ABC):
    """Implicit leaf or combinator: ``(N, 3) -> FieldSample``."""

    def evaluate(self, points: np.ndarray, cache: EvalCache | None = None) -> FieldSample:
        """Evaluate the field at 3-D points.

        Parameters
        ----------
        points : numpy.ndarray
            Query points in xyz, shape ``(N, 3)``.
        cache : implicit_geometry_kernel.sdf.nodes.base.EvalCache, optional
            Shared results of one batch of points, so a node used twice is evaluated
            once.

        Returns
        -------
        FieldSample
            ``phi`` and ``meta`` per point.

        Raises
        ------
        ValueError
            If ``points`` is not ``(N, 3)``.
        """
        pts = np.asarray(points, dtype=np.float64)
        if pts.ndim != 2 or pts.shape[1] != 3:
            raise ValueError(f"points must have shape (N, 3), got {pts.shape}")
        if cache is None or cache.points is not pts:
            cache = EvalCache(pts)
        hit = cache.lookup(self)
        if hit is not None:
            return hit
        sample = self._evaluate(pts, cache)
        cache.store(self, sample)
        return sample

    def evaluate_plane(self, xy: np.ndarray, z: float) -> FieldSample:
        """Evaluate the field at in-plane points of one ``z`` plane.

        Parameters
        ----------
        xy : numpy.ndarray
            In-plane points, shape ``(N, 2)``.
        z : float
            Plane position.

        Returns
        -------
        FieldSample
            ``phi`` and ``meta`` per point.
        """
        xy = np.asarray(xy, dtype=np.float64)
        pts = np.column_stack([xy[:, 0], xy[:, 1], np.full(xy.shape[0], float(z))])
        return self.evaluate(pts)

    @abstractmethod
    def _evaluate(self, points: np.ndarray, cache: EvalCache) -> FieldSample:
        ...

    def children(self) -> Sequence[SDFNode]:
        """The node's direct children.

        Returns
        -------
        tuple
            Child nodes; empty for a leaf.
        """
        return ()

    def as_xy(self, z: float = 0.0):
        """``f(x, y) -> phi`` adapter at fixed ``z`` (unifies ``SDFCallable`` and ``SDFNode``).

        Parameters
        ----------
        z : float, optional
            Plane position (default 0).

        Returns
        -------
        collections.abc.Callable
            ``f(x, y) -> phi``.
        """
        node, zc = self, float(z)

        def _fn(x, y):
            xa = np.asarray(x, dtype=np.float64)
            ya = np.asarray(y, dtype=np.float64)
            xa, ya = np.broadcast_arrays(xa, ya)
            xy = np.column_stack([xa.ravel(), ya.ravel()])
            return node.evaluate_plane(xy, zc).phi.reshape(xa.shape)

        return _fn


class LeafNode(SDFNode):
    """A leaf with a constant metadata id."""

    def __init__(self, meta: int = NO_FEATURE) -> None:
        self.meta_id = int(meta)

    def _meta(self, n: int) -> np.ndarray:
        return np.full(n, self.meta_id, dtype=np.int32)

    def _evaluate(self, points: np.ndarray, cache: EvalCache) -> FieldSample:
        return FieldSample(self._phi(points), self._meta(points.shape[0]))

    @abstractmethod
    def _phi(self, points: np.ndarray) -> np.ndarray:
        ...


__all__ = [
    "EvalCache", "FeatureKind", "FeatureSpec", "FeatureTable", "FieldSample", "KIND_PRIORITY",
    "LeafNode", "NO_FEATURE", "SDFNode",
]
