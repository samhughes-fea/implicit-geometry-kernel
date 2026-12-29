"""Every layer given on a wall is in the section solid mesh without a hole (R14 Section 3.7, BG-276).

A layer's elements cover arcs of the loop. Between its first and its last element there is
no arc without one, inside the layer's own window: a hole is a piece of the layer that
another wall's elements took, or that has none. Where a layer starts and ends is not asked
here, since a cap's layers end on the cap's end faces.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any

import numpy as np

__all__ = ["holes"]


def holes(mesh: Any, windows: Iterable[tuple[str, str, float, float]], length: float, slack: float
          ) -> list[tuple[str, str, float, float]]:
    """``(layer, run, start, end)`` of each hole wider than ``slack``, in metres along the loop.

    ``windows`` are ``(layer, run, start, end)`` of each layer on each loop run, in the loop's
    mid-line coordinate; ``length`` is the loop's.
    """
    windows = [w for w in windows]
    runs = {run for _, run, _, _ in windows}
    arcs: dict[str, list[tuple[float, float]]] = {}
    for el, run, layer, kind in zip(mesh.elements, mesh.region, mesh.layer, mesh.kinds):
        if run not in runs:
            continue
        a = mesh.node_a[np.asarray(el)[:4 if kind[0] == "Q" else 3]]
        if np.isfinite(a).all():
            d = (a - a[0] + 0.5 * length) % length - 0.5 * length
            arcs.setdefault(layer, []).append((float(a[0] + d.min()), float(a[0] + d.max())))
    out = []
    for layer, run, start, end in windows:
        here = sorted((max(u + turn, start), min(v + turn, end)) for u, v in arcs.get(layer, ())
                      for turn in (-length, 0.0, length) if v + turn > start and u + turn < end)
        reached = here[0][1] if here else end
        for u, v in here:
            if u - reached > slack:
                out.append((layer, run, reached, u))
            reached = max(reached, v)
    return out
