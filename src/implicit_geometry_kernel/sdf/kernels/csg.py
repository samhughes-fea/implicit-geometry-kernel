"""
Constructive Solid Geometry (CSG) operations on SDF fields.

Boolean operations use both sharp (exact) and smooth (C-infinity) variants.
Smooth operations use the polynomial blending kernel from Inigo Quilez.

All operations accept either:
  - Pre-evaluated ndarray fields (phi_a, phi_b already evaluated on a grid), OR
  - Callables  f(x, y) → ndarray  (lazy evaluation)
"""

import numpy as np


def _eval(f, x, y):
    if callable(f):
        return f(x, y)
    return np.asarray(f, dtype=float)


def union(f_a, f_b):
    """Boolean union: φ = min(φ_a, φ_b).

    Parameters
    ----------
    f_a, f_b : collections.abc.Callable or ndarray
        Signed distance field, ``f(x, y) -> ndarray``, or its values on the query points.

    Returns
    -------
    collections.abc.Callable
        ``f(x, y) -> ndarray``, evaluated lazily.
    """
    def _op(x, y):
        return np.minimum(_eval(f_a, x, y), _eval(f_b, x, y))
    return _op


def intersect(f_a, f_b):
    """Boolean intersection: φ = max(φ_a, φ_b).

    Parameters
    ----------
    f_a, f_b : collections.abc.Callable or ndarray
        Signed distance field, ``f(x, y) -> ndarray``, or its values on the query points.

    Returns
    -------
    collections.abc.Callable
        ``f(x, y) -> ndarray``, evaluated lazily.
    """
    def _op(x, y):
        return np.maximum(_eval(f_a, x, y), _eval(f_b, x, y))
    return _op


def subtract(f_base, f_cutter):
    """Boolean subtraction: remove f_cutter from f_base.  φ = max(φ_base, −φ_cutter).

    Parameters
    ----------
    f_base : collections.abc.Callable or ndarray
        Field to cut from. Signed distance field, ``f(x, y) -> ndarray``, or its values on the query points.
    f_cutter : collections.abc.Callable or ndarray
        Field removed from ``f_base``.

    Returns
    -------
    collections.abc.Callable
        ``f(x, y) -> ndarray``, evaluated lazily.
    """
    def _op(x, y):
        return np.maximum(_eval(f_base, x, y), -_eval(f_cutter, x, y))
    return _op


def smooth_union(f_a, f_b, k=0.1):
    """Smooth union with blending radius k (Quilez polynomial smin).

    Parameters
    ----------
    f_a, f_b : collections.abc.Callable or ndarray
        Signed distance field, ``f(x, y) -> ndarray``, or its values on the query points.
    k : float, optional
        Blend radius in length units (default 0.1); the result departs from the sharp operation only where the two fields are within ``k`` of each other.

    Returns
    -------
    collections.abc.Callable
        ``f(x, y) -> ndarray``, evaluated lazily.
    """
    def _op(x, y):
        a = _eval(f_a, x, y)
        b = _eval(f_b, x, y)
        if k <= 0.0:
            return np.minimum(a, b)
        h = np.clip(0.5 + 0.5 * (b - a) / k, 0.0, 1.0)
        return a * h + b * (1.0 - h) - k * h * (1.0 - h)
    return _op


def smooth_intersect(f_a, f_b, k=0.1):
    """Smooth intersection (smooth-max).

    Parameters
    ----------
    f_a, f_b : collections.abc.Callable or ndarray
        Signed distance field, ``f(x, y) -> ndarray``, or its values on the query points.
    k : float, optional
        Blend radius in length units (default 0.1); the result departs from the sharp operation only where the two fields are within ``k`` of each other.

    Returns
    -------
    collections.abc.Callable
        ``f(x, y) -> ndarray``, evaluated lazily.
    """
    def _op(x, y):
        a = _eval(f_a, x, y)
        b = _eval(f_b, x, y)
        if k <= 0.0:
            return np.maximum(a, b)
        h = np.clip(0.5 - 0.5 * (b - a) / k, 0.0, 1.0)
        return a * h + b * (1.0 - h) + k * h * (1.0 - h)
    return _op


def smooth_subtract(f_base, f_cutter, k=0.1):
    """Smooth subtraction: smooth intersection of ``f_base`` with ``-f_cutter``.

    Parameters
    ----------
    f_base : collections.abc.Callable or ndarray
        Field to cut from. Signed distance field, ``f(x, y) -> ndarray``, or its values on the query points.
    f_cutter : collections.abc.Callable or ndarray
        Field removed from ``f_base``.
    k : float, optional
        Blend radius in length units (default 0.1); the result departs from the sharp operation only where the two fields are within ``k`` of each other.

    Returns
    -------
    collections.abc.Callable
        ``f(x, y) -> ndarray``, evaluated lazily.
    """
    def _neg_cutter(x, y):
        return -_eval(f_cutter, x, y)
    return smooth_intersect(f_base, _neg_cutter, k=k)


def offset(f, amount):
    """Offset (dilate if amount > 0, erode if amount < 0): φ − amount.

    Parameters
    ----------
    f : collections.abc.Callable or ndarray
        Signed distance field, ``f(x, y) -> ndarray``, or its values on the query points.
    amount : float
        Offset distance in length units.

    Returns
    -------
    collections.abc.Callable
        ``f(x, y) -> ndarray``, evaluated lazily.
    """
    def _op(x, y):
        return _eval(f, x, y) - amount
    return _op


def shell(f, thickness):
    """Extract a shell of given thickness around a surface.  ``φ_shell = |φ_f| − thickness / 2``.

    Parameters
    ----------
    f : collections.abc.Callable or ndarray
        Field whose zero set is the shell's mid-surface. Signed distance field, ``f(x, y) -> ndarray``, or its values on the query points.
    thickness : float
        Shell thickness in length units.

    Returns
    -------
    collections.abc.Callable
        ``f(x, y) -> ndarray``, evaluated lazily.
    """
    half = thickness / 2.0
    def _op(x, y):
        return np.abs(_eval(f, x, y)) - half
    return _op


def blend(f_a, f_b, t):
    """Linear blend: φ = (1-t)*φ_a + t*φ_b.  Result is NOT a true SDF.

    Parameters
    ----------
    f_a, f_b : collections.abc.Callable or ndarray
        Signed distance field, ``f(x, y) -> ndarray``, or its values on the query points.
    t : float
        Blend weight: 0 gives ``f_a``, 1 gives ``f_b``.

    Returns
    -------
    collections.abc.Callable
        ``f(x, y) -> ndarray``, evaluated lazily.
    """
    def _op(x, y):
        return (1.0 - t) * _eval(f_a, x, y) + t * _eval(f_b, x, y)
    return _op


def union_all(fields):
    """Union of an arbitrary list of SDF callables.

    Parameters
    ----------
    fields : collections.abc.Sequence of collections.abc.Callable or ndarray
        Fields to unite; a single field is returned unchanged.

    Returns
    -------
    collections.abc.Callable
        ``f(x, y) -> ndarray``, evaluated lazily.

    Raises
    ------
    ValueError
        If ``fields`` is empty.
    """
    if not fields:
        raise ValueError("fields must be non-empty.")
    if len(fields) == 1:
        f = fields[0]
        if callable(f):
            return f

        def _single(x, y):
            return _eval(f, x, y)

        return _single

    def _op(x, y):
        return np.min(np.broadcast_arrays(*[_eval(f, x, y) for f in fields]), axis=0)

    return _op


def intersect_all(fields):
    """Intersection of an arbitrary list of SDF callables.

    Parameters
    ----------
    fields : collections.abc.Sequence of collections.abc.Callable or ndarray
        Fields to intersect; a single field is returned unchanged.

    Returns
    -------
    collections.abc.Callable
        ``f(x, y) -> ndarray``, evaluated lazily.

    Raises
    ------
    ValueError
        If ``fields`` is empty.
    """
    if not fields:
        raise ValueError("fields must be non-empty.")
    if len(fields) == 1:
        f = fields[0]
        if callable(f):
            return f

        def _single(x, y):
            return _eval(f, x, y)

        return _single

    def _op(x, y):
        return np.max(np.broadcast_arrays(*[_eval(f, x, y) for f in fields]), axis=0)

    return _op
