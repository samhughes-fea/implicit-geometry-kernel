"""A strip's columns faired along the span.

Each station places its skin nodes by its own graded edge measure (decision
0052, R9 Section 3.3). Taken alone that lets the nodes of two neighbouring
rows sit at different places across a strip, where a refinement comes and goes
along the span: the columns lean and the quads between the rows shear.
:func:`fair_strip` moves the nodes of a strip along the span, through the bays
where its count changes too, so that no column leans more than a set angle, and
leaves a strip that meets the bound as it was placed.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

__all__ = ["GROW", "KEEP", "LEAN", "Join", "Place", "fair_strip", "same_columns"]

#: Largest lean of a column from the normal to its rows that is left alone (tangent; about 27 degrees).
LEAN = 0.5
#: Longest fairing length, in spans of the mean bay.
_MOST = 64.0


#: A faired edge is kept at least this share of its placed length ...
KEEP = 0.75
#: ... and at most this multiple of it.
GROW = 1.3

#: A place on a bay's root-side row joined to a place on its tip-side row, each a node
#: or a weighted mean of nodes: ``(((node, weight), ...), ((node, weight), ...), allowed)``.
#: ``allowed`` is the lean the join may keep, in units of the lean of a plain column
#: (0: the join is not held to a lean).
Place = tuple[tuple[int, float], ...]
Join = tuple[Place, Place, float]


def same_columns(n: int) -> list[Join]:
    """The joins of a bay whose two rows share their ``n + 1`` columns."""
    return [(((i, 1.0),), ((i, 1.0),), 1.0) for i in range(n + 1)]


def _leans(rows: Sequence[np.ndarray], zz: np.ndarray, w: np.ndarray, joins: Sequence[Sequence[Join] | None]) -> float:
    worst = 0.0
    for j, bay in enumerate(joins):
        for root, tip, allowed in bay or ():
            if allowed > 0.0:
                here = sum(weight * rows[j][i] for i, weight in root)
                there = sum(weight * rows[j + 1][q] for q, weight in tip)
                move = abs(float(there - here)) * 0.5 * float(w[j] + w[j + 1]) / float(zz[j + 1] - zz[j])
                worst = max(worst, move / allowed)
    return worst


def fair_strip(rows: Sequence[np.ndarray], z: Sequence[float], width: Sequence[float],
               joins: Sequence[Sequence[Join] | None], lean: float = LEAN) -> Sequence[np.ndarray]:
    """A strip's node places faired along the span, through the bays where its count changes.

    Each entry of ``rows`` holds the places of one station's nodes across a
    strip, as fractions of the strip's width there. A column that moves across
    the strip from one row to the next leans, and the quads between the rows
    shear. ``joins`` says which places face each other across each bay: in a
    bay of one count node ``i`` faces node ``i`` (:func:`same_columns`); in a
    bay where the count changes a node that runs through faces its node on the
    other row, and a node that ends in a transition pattern faces the place on
    the narrow edge it stands under, a weighted mean of that edge's two nodes.
    The faired places minimise

    ``sum |f - f0|^2 + l^2 sum_joins |f_(j+1)(join) - f_j(node)|^2 / (z_(j+1) - z_j)^2``

    with the smallest length ``l`` (doubled from half the shortest bay) for
    which every join leans at most ``lean`` times what it is allowed. The doubling stops
    where an edge would leave ``[KEEP, GROW]`` times its placed length,
    so a transition's lean is shared between the lean itself, shorter edges
    on its wide row and longer ones on its narrow row. Where every bay has one
    count the system parts by column and each faired row is a weighted mean of
    the placed rows, with weights that are not negative and sum to one.

    Parameters
    ----------
    rows : sequence of numpy.ndarray
        Per station, the node fractions across the strip, increasing from 0 to 1.
    z : sequence of float
        The stations' span positions (metres), increasing.
    width : sequence of float
        The strip's width at each station (metres).
    joins : sequence
        Per bay, its joins ``(root place, tip place, allowed)``, or ``None``
        for a bay the fairing does not cross. A join is held to ``allowed * lean``;
        0 leaves it free.
    lean : float
        Largest tangent of the lean that is left alone.

    Returns
    -------
    sequence of numpy.ndarray
        The faired fractions, row by row; ``rows`` itself where no join leans more than it is allowed.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    given = rows
    rows = [np.asarray(r, float) for r in rows]
    zz, w = np.asarray(z, float), np.asarray(width, float)
    if len(rows) < 2 or _leans(rows, zz, w, joins) <= lean:
        return given
    start = np.concatenate([[0], np.cumsum([len(r) for r in rows])])
    f0 = np.concatenate(rows)
    fixed = np.zeros(len(f0), bool)
    for j in range(len(rows)):
        fixed[start[j]] = fixed[start[j + 1] - 1] = True
    terms: list[tuple[list[int], list[float], float]] = []  # unknowns, their weights, 1 / dz
    for j, bay in enumerate(joins):
        for root, tip, _allowed in bay or ():
            terms.append(([*(int(start[j]) + i for i, _ in root), *(int(start[j + 1]) + q for q, _ in tip)],
                          [*(-weight for _, weight in root), *(weight for _, weight in tip)],
                          1.0 / float(zz[j + 1] - zz[j])))
    dz = np.diff(zz)
    length = 0.5 * float(dz.min())
    out = rows
    while length <= _MOST * float(dz.mean()):
        ii, jj, vv = list(range(len(f0))), list(range(len(f0))), [1.0] * len(f0)
        for nodes, weights, inv in terms:
            k = (length * inv) ** 2
            for a, wa in zip(nodes, weights):
                for b, wb in zip(nodes, weights):
                    ii.append(a)
                    jj.append(b)
                    vv.append(k * wa * wb)
        a_mat = coo_matrix((vv, (ii, jj)), shape=(len(f0), len(f0))).tolil()
        rhs = f0.copy()
        for n in np.flatnonzero(fixed):
            a_mat.rows[n], a_mat.data[n] = [int(n)], [1.0]
        trial_flat = spsolve(a_mat.tocsc(), rhs)
        trial = [trial_flat[start[j]:start[j + 1]].copy() for j in range(len(rows))]
        for r in trial:
            r[0], r[-1] = 0.0, 1.0
        ratio = np.concatenate([np.diff(t) / np.diff(r) for t, r in zip(trial, rows) if len(r) > 1])
        if ratio.min() < KEEP or ratio.max() > GROW:
            # Go the part of the way from the last accepted places at which the first edge meets its bound.
            had = np.concatenate([np.diff(o) / np.diff(r) for o, r in zip(out, rows) if len(r) > 1])
            step = ratio - had
            with np.errstate(divide="ignore", invalid="ignore"):
                reach = np.where(step < 0.0, (KEEP - had) / step, np.where(step > 0.0, (GROW - had) / step, np.inf))
            share = float(np.clip(reach.min(), 0.0, 1.0))
            out = [o + share * (t - o) for o, t in zip(out, trial)]
            break
        out = trial
        if _leans(out, zz, w, joins) <= lean:
            break
        length *= 2.0
    return out
