"""A web row line's foot on a spar cap's end face (R14 Section 3.5, BG-303).

A leaning web can stand on a cap's inner face with one side past the cap's end. That side
runs down to the cap's end face and meets it between the face's two corners. The face is
one column of the loop, so its feet share one arc coordinate and differ in depth. Where
the face overhangs, the cap's inner face runs on past the last column that is normal to
the wall, and a foot there is a node on that face's edge.
"""

from __future__ import annotations

from typing import Any, Iterable, Sequence

import numpy as np

__all__ = ["FaceFoot", "corner_lines", "foot_on_face", "foot_point", "share_of", "split_inner"]


class FaceFoot(float):
    """The arc coordinate of an end face's column, with how far down the face the foot is.

    ``share`` is 0 on the face's outer corner, on the layers that run on, and 1 on its
    inner corner, on the cap's inner face. Past 1 the foot is on that inner face, as many
    lengths of the end face back from the corner.
    """

    share: float

    def __new__(cls, a: float, share: float) -> FaceFoot:
        foot = super().__new__(cls, a)
        foot.share = float(share)
        return foot


def share_of(a: float) -> float | None:
    """How far down its end face a foot is, or none for a foot that is on no face."""
    return a.share if isinstance(a, FaceFoot) else None


def foot_point(face: Any, share: float, into: np.ndarray) -> np.ndarray:
    """The point ``share`` stands for on ``face``; ``into`` is the wall's unit tangent towards the cap."""
    down = np.asarray(face.inner - face.outer, float)
    if share <= 1.0:
        return np.asarray(face.outer + share * down)
    return np.asarray(face.inner + (share - 1.0) * float(np.linalg.norm(down)) * into)


def foot_on_face(face: Any, into: np.ndarray, overhang: float, offset: float, w0: np.ndarray, m: np.ndarray,
                 merge: float) -> FaceFoot | None:
    """The foot of the web line at ``offset`` along ``m`` on ``face``, or none where it does not end there.

    ``into`` is the wall's unit tangent towards the cap, and ``overhang`` how far the
    face's inner corner is past its column. The line comes from the cavity. It ends on the
    face where it passes beside the inner corner on the free side and the outer corner on
    the cap's side, each by more than ``merge``, and on the cap's inner face beside the
    corner where no column normal to the wall reaches its place.
    """
    slope = float(into @ m)
    free = -float(np.sign(slope))
    inner, outer = (free * (offset - float((p - w0) @ m)) for p in (face.inner, face.outer))
    if inner < -merge and -inner < (overhang + merge) * abs(slope):
        return FaceFoot(face.a, 1.0 - inner / abs(slope) / float(np.linalg.norm(face.inner - face.outer)))
    if not (inner > merge and outer < -merge):
        return None
    return FaceFoot(face.a, outer / (outer - inner))


def corner_lines(feet: Sequence[float], faces: Iterable[tuple[Any, Sequence[float]]], w0: np.ndarray, m: np.ndarray,
                 length: float, merge: float) -> list[tuple[float, FaceFoot]]:
    """``(offset, foot)`` of the row lines a web needs where some of its ``feet`` are on an end face.

    The web's end runs over the cap's inner corner and down the face, so the corner and
    each of the cap's row lines (``faces`` gives their shares) above the lowest foot is a
    node of the web's end.
    """
    out = []
    for face, shares in faces:
        on = [f.share for f in feet if isinstance(f, FaceFoot) and f.share < 1.0 and abs((f - face.a + 0.5 * length) % length - 0.5 * length) <= merge]
        for s in shares if on else ():
            if s > min(on):
                p = face.outer + s * (face.inner - face.outer)
                out.append((float((p - w0) @ m), FaceFoot(face.a, s)))
    return out


def split_inner(corners: Sequence[int], left: Sequence[int], right: Sequence[int]) -> list[list[int]]:
    """A strip's innermost element parted at the feet on its inner edge.

    ``corners`` are its nodes on the outer edge, left then right, and on the inner edge,
    right then left. ``left`` and ``right`` are the feet beside each inner corner, the
    nearest to the corner first. A triangle goes to each foot from the outer edge.
    """
    l0, r0, r1, l1 = corners
    out = []
    for p in right:
        out.append([r0 if r0 != r1 else l0, r1, p])
        r0, r1 = (r0, p) if r0 != r1 else (p, p)
    for p in left:
        out.append([l0 if l0 != l1 else r0, p, l1])
        l0, l1 = (l0, p) if l0 != l1 else (p, p)
    return [*out, [l0, r0, r1, l1]]
