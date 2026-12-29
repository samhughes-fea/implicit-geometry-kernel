"""Refuse a layered section solid whose layers do not have the areas they were given (R14 Section 4, BG-302).

A layer given as an extent covers its window of the wall's outline at its own thickness, so
its area is known before a mesh is made. A mesh can tile the material without a hole or an
overlap and still hold one layer where another was given. The area by layer shows that; it
says nothing about a hole that an overlap cancels, which is
:mod:`~implicit_geometry_kernel.mesh.solid.overlaps`'s part.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import Any

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__ = ["GivenAreas"]

#: positions per element length at which the given stack is read
_PER_ELEMENT = 4
#: relative error of the area read at those positions on a wall of varying curvature
_ROUND = DEFAULT_TOLERANCES.fidelity


class GivenAreas:
    """The area each layer was given on each run of the loop, read before any layer's edge is moved.

    Between depths ``d0`` and ``d1`` a wall whose outline turns by ``dtheta`` over ``ds``
    holds ``(d1 - d0) ds - dtheta ((d1 - n)^2 - (d0 - n)^2) / 2``, with ``n`` the depth of the
    line the lengths are measured on (R14.14).

    Parameters
    ----------
    loop:
        The section's skin loop.
    h:
        The element length along the wall.
    breaks:
        Per run, the loop positions of the layers' edges and the caps' end faces.
    stack:
        ``stack(run index, loop position)``: the layers there as ``(key, thickness)``, innermost first.
    """

    def __init__(self, loop: Any, h: float, breaks: Sequence[Sequence[float]],
                 stack: Callable[[int, float], Sequence[tuple[str, float]]]) -> None:
        self.runs = [r.name for r in loop.runs]
        self._length = float(loop.length)
        #: ``(run index, layer key, loop position, area, the angle one element turns by there)``
        self._parts: list[tuple[int, str, float, float, float]] = []
        #: per run and layer, the sum over the steps in its thickness of the step times the wall's depth
        self._ends: dict[tuple[int, str], float] = {}
        for k in range(len(self.runs)):
            self._read(loop, h, k, breaks[k], stack)

    def _read(self, loop: Any, h: float, k: int, breaks: Sequence[float], stack: Any) -> None:
        a0, a1, eps = float(loop.a0[k]), float(loop.a1[k]), 4.0 * loop.tol
        even = np.linspace(a0, a1, int(np.ceil(_PER_ELEMENT * (a1 - a0) / h)) + 1)
        edge = np.unique(np.concatenate([even, [b for b in breaks if a0 + eps < b < a1 - eps]]))
        T = loop.at(np.clip(edge, a0 + eps, a1 - eps))[1]
        turn = np.arctan2(T[:-1, 0] * T[1:, 1] - T[:-1, 1] * T[1:, 0], (T[:-1] * T[1:]).sum(axis=1))
        turn = turn if loop.ccw else -turn
        before: dict[str, float] = {}
        depth = 0.0
        for a, ds, dtheta in zip(0.5 * (edge[:-1] + edge[1:]), np.diff(edge), turn):
            here: dict[str, float] = {}
            d = 0.0
            for key, t in reversed(stack(k, float(a))):
                off = d + 0.5 * t - 0.5 * float(loop.gauge[k])
                bend = abs(float(dtheta)) * min(h / float(ds), float(_PER_ELEMENT))
                self._parts.append((k, key, float(a), t * float(ds) - float(dtheta) * t * off, bend))
                here[key] = here.get(key, 0.0) + t
                d += t
            self._step(k, before, here, max(d, depth))
            before, depth = here, d
        self._step(k, before, {}, depth)

    def _step(self, k: int, before: dict[str, float], here: dict[str, float], depth: float) -> None:
        for key in {*before, *here}:
            change = abs(here.get(key, 0.0) - before.get(key, 0.0))
            self._ends[k, key] = self._ends.get((k, key), 0.0) + change * depth

    def misfits(self, mesh: Any, closing: Sequence[tuple[float, float]] = (), linear: bool = False,
                past: Sequence[tuple[int, str, float]] = ()) -> list[tuple[str, str, float, float, float]]:
        """``(run, layer key, given area, meshed area, allowance)`` of every layer that is off by more than its allowance.

        An edge of a layer may lean by up to the wall's own depth ``D``, as on a cap's
        slanted end face or a mitre, so a step ``dt`` in a layer's thickness allows ``dt D``.
        A straight-sided element over an arc of angle ``b`` holds ``1 - b^2 / 8`` of its layer
        or more. In the ``closing`` ranges of the loop, where the two skins meet, a layer may
        be cut to nothing, and is never larger than it was given. ``past`` holds what the
        walls have past the end of the loop there, ``(run index, layer key, area)``.
        """
        L = self._length
        given: dict[tuple[int, str], float] = {}
        allow = dict(self._ends)
        pressed: dict[tuple[int, str], float] = {}
        for k, key, a, area, bend in self._parts:
            q = (k, key)
            given[q] = given.get(q, 0.0) + area
            if linear:
                allow[q] = allow.get(q, 0.0) + max(area, 0.0) * bend * bend / 8.0
            if any((a - lo) % L <= (hi - lo) % L for lo, hi in closing):
                pressed[q] = pressed.get(q, 0.0) + area
        for k, key, area in past:
            given[k, key] = given.get((k, key), 0.0) + area
            pressed[k, key] = pressed.get((k, key), 0.0) + max(area, 0.0)
        index = {name: k for k, name in enumerate(self.runs)}
        meshed: dict[tuple[int, str], float] = {}
        for run, layer, area in zip(mesh.region, mesh.layer, mesh.element_areas()):
            if run in index:
                q = (index[run], str(layer))
                meshed[q] = meshed.get(q, 0.0) + float(area)
        off = []
        for q in sorted({*given, *meshed}):
            want, got, room = given.get(q, 0.0), meshed.get(q, 0.0), allow.get(q, 0.0)
            room += _ROUND * max(want, got)
            if got > want + room or got < want - room - pressed.get(q, 0.0):
                off.append((self.runs[q[0]], q[1], want, got, room))
        return off

    def lost(self, mesh: Any, closing: Sequence[tuple[float, float]], past: Sequence[tuple[int, str, float]]
             ) -> list[tuple[str, str, float, float]]:
        """``(run, layer key, given area, meshed area)`` of the layers that reach into the ``closing`` ranges.

        A layer with no element left raises ``ValueError``: the walls close before it starts.
        """
        L = self._length
        given: dict[tuple[int, str], float] = {}
        cut = set()
        for k, key, a, area, _bend in self._parts:
            given[k, key] = given.get((k, key), 0.0) + area
            if area > 0.0 and any((a - lo) % L <= (hi - lo) % L for lo, hi in closing):
                cut.add((k, key))
        for k, key, area in past:
            given[k, key] = given.get((k, key), 0.0) + area
        meshed: dict[tuple[str, str], float] = {}
        for run, layer, area in zip(mesh.region, mesh.layer, mesh.element_areas()):
            meshed[run, str(layer)] = meshed.get((run, str(layer)), 0.0) + float(area)
        out = []
        for k, key in sorted(cut):
            got = meshed.get((self.runs[k], key), 0.0)
            if got <= 0.0:
                raise ValueError(f"section_solid_mesh: layer {key!r} on {self.runs[k]!r} ({given[k, key]:.4e} m²) is nowhere in the "
                                 "mesh: the two walls meet before its depth everywhere it lies. End it before the trailing "
                                 "edge closes, or give the walls less there")
            out.append((self.runs[k], key, given[k, key], got))
        return out

    def check(self, mesh: Any, closing: Sequence[tuple[float, float]] = (), linear: bool = False,
              past: Sequence[tuple[int, str, float]] = ()) -> None:
        """Raise ``ValueError`` when a layer's meshed area is not the area it was given (:meth:`misfits`)."""
        off = self.misfits(mesh, closing, linear, past)
        if off:
            run, key, want, got, room = max(off, key=lambda m: abs(m[3] - m[2]))
            raise ValueError(
                f"the section solid mesh holds {got:.4e} m² of layer {key!r} on {run!r} where {want:.4e} m² was given and its "
                f"edges account for {room:.1e} m². The fault is the mesher's. Where the layers given do not add up to the "
                "section's own skin or cap thickness, give the section the thickness they add up to (BG-302)")
