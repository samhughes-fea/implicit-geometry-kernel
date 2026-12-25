"""A strip's columns faired along the span.

Each station places its skin nodes by its own graded edge measure (decision
0052, R9 Section 3.3). Taken alone that lets the nodes of two neighbouring
rows sit at different places across a strip, where a refinement comes and goes
along the span: the columns lean and the quads between the rows shear.
:func:`fair_columns` moves the nodes of a run of rows that share a count so
that no column leans more than a set angle, and leaves every other run as it
was placed.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

__all__ = ["LEAN", "fair_columns"]

#: Largest lean of a column from the normal to its rows that is left alone (tangent; about 27 degrees).
LEAN = 0.5
#: Longest fairing length, in spans of the mean bay.
_MOST = 64.0


def _lean(f: np.ndarray, z: np.ndarray, width: np.ndarray) -> float:
    """Largest tangent of a line's lean over the bays: its move across the strip over the bay's length."""
    move = np.abs(np.diff(f, axis=0)).max(axis=1) * 0.5 * (width[1:] + width[:-1])
    return float((move / np.diff(z)).max())


def fair_columns(rows: Sequence[np.ndarray], z: Sequence[float], width: Sequence[float],
                 lean: float = LEAN) -> Sequence[np.ndarray]:
    """A strip's node places faired along the span until no line of the strip leans more than ``lean``.

    Each entry of ``rows`` holds the places of one station's nodes across a
    strip, as fractions of the strip's width there. With ``n`` edges at a
    station, node ``i`` stands on the line ``xi = i / n`` of the strip, and
    between its nodes a row's lines stand in proportion; stations with the same
    count share their columns as lines. A line that moves across the strip
    from one row to the next leans, and the quads between the rows shear. The
    faired places of each line minimise

    ``sum_j |f_j - f0_j|^2 + l^2 sum_j |f_(j+1) - f_j|^2 / (z_(j+1) - z_j)^2``

    with the smallest length ``l`` (doubled from half the shortest bay) for
    which every line leans at most ``lean``. Each faired row is a weighted
    mean of the given rows with weights that are not negative and sum to one,
    so the nodes keep their order and the strip's two edges stay where they are.

    Parameters
    ----------
    rows : sequence of numpy.ndarray
        Per station, the node fractions across the strip, increasing from 0 to 1.
        The stations' counts may differ.
    z : sequence of float
        The stations' span positions (metres), increasing.
    width : sequence of float
        The strip's width at each station (metres).
    lean : float
        Largest tangent of the lean that is left alone.

    Returns
    -------
    sequence of numpy.ndarray
        The faired fractions, row by row; ``rows`` itself where no line leans more than ``lean``.
    """
    given = rows
    rows = [np.asarray(r, float) for r in rows]
    zz, w = np.asarray(z, float), np.asarray(width, float)
    if len(rows) < 2 or max(len(r) for r in rows) < 3:
        return given
    at = [np.linspace(0.0, 1.0, len(r)) for r in rows]
    xi = np.unique(np.round(np.concatenate(at), 12))
    f = np.array([np.interp(xi, a, r) for a, r in zip(at, rows)])
    if _lean(f, zz, w) <= lean:
        return given
    dz = np.diff(zz)
    length = 0.5 * float(dz.min())
    out = f
    while length <= _MOST * float(dz.mean()):
        k = (length / dz) ** 2
        a = np.eye(len(f))
        for j, kj in enumerate(k):
            a[j, j] += kj
            a[j + 1, j + 1] += kj
            a[j, j + 1] -= kj
            a[j + 1, j] -= kj
        out = np.linalg.solve(a, f)
        if _lean(out, zz, w) <= lean:
            break
        length *= 2.0
    faired = [np.interp(a, xi, o) for a, o in zip(at, out)]
    for r in faired:
        r[0], r[-1] = 0.0, 1.0
    return faired
