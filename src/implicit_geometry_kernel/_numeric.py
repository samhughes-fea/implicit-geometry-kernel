"""Exact handling of the degenerate cases of small geometric divisions (decision 0048, plan RB7).

The kernel once wrote ``num / max(den, 1e-30)`` or ``num / (den + 1e-30)`` wherever a
denominator could vanish. Those guards hid the degenerate case behind an arbitrary
epsilon. The helpers here test the case exactly (``den == 0``) and give the answer that
is exact for it, or raise where no answer exists.
"""

from __future__ import annotations

import re

import numpy as np
from numpy.typing import ArrayLike, NDArray


def segment_param(num: ArrayLike, den: ArrayLike, *, clamp: bool = True) -> NDArray[np.float64]:
    """Foot parameter ``num / den`` of a point on segments, ``0`` on a zero-length segment.

    Parameters
    ----------
    num : array_like
        ``(p - a) . (b - a)`` for each point and segment.
    den : array_like
        ``|b - a|^2`` for each segment, broadcastable against ``num``.
    clamp : bool, optional
        Clip the result to ``[0, 1]`` (the closest point of the segment). Default True.

    Returns
    -------
    ndarray
        The parameter. A zero-length segment is the single point ``a``, which is its own
        closest point, so ``0`` is exact there.
    """
    num = np.asarray(num, dtype=float)
    den = np.asarray(den, dtype=float)
    out = np.zeros(np.broadcast_shapes(num.shape, den.shape))
    np.divide(num, den, out=out, where=den > 0.0)
    if clamp:
        np.clip(out, 0.0, 1.0, out=out)
    return out


def unit_rows(v: ArrayLike, *, what: str = "vector") -> NDArray[np.float64]:
    """Each row of ``v`` (last axis) divided by its length; a zero-length row raises.

    Parameters
    ----------
    v : array_like
        Vectors along the last axis.
    what : str, optional
        Name of the vectors, for the error message.

    Returns
    -------
    ndarray
        Unit vectors, the shape of ``v``.

    Raises
    ------
    ValueError
        If any row has zero length: it has no direction.
    """
    v = np.asarray(v, dtype=float)
    length = np.linalg.norm(v, axis=-1, keepdims=True)
    if np.any(length == 0.0):
        bad = np.argwhere(length[..., 0] == 0.0)
        raise ValueError(f"zero-length {what} at index {tuple(int(i) for i in bad[0])}: it has no direction")
    return v / length


_NUMBER = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?")


def parse_number(text: str) -> float | None:
    """The finite decimal number ``text`` spells, or ``None`` if it spells none.

    Parameters
    ----------
    text : str
        One token of a data file (a coordinate, a count).

    Returns
    -------
    float or None
        The number; ``None`` for a header word, a label or ``nan``/``inf``, which no
        coordinate file means as a coordinate. The test is explicit, so a parser skips
        exactly the tokens that are not numbers and nothing else.
    """
    token = text.strip()
    return float(token) if _NUMBER.fullmatch(token) else None


__all__ = ["parse_number", "segment_param", "unit_rows"]
