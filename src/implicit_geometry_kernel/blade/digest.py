"""A content digest of the blade geometry a mesh was built from.

:func:`geometry_digest` hashes what a mesher reads from the blade at its span
stations: each station's shell graph (every skin, web and stringer run with its
mid-line points, thickness, eccentricity and layers) and the transverse members
and tip closure at those stations. Two blades with the same digest at the same
stations give a mesher the same input, whatever classes or files they came from.
A mesh's :meth:`~implicit_geometry_kernel.mesh.shell.ShellMesh.provenance`
carries it, so a result can be traced to its geometry as well as to its mesh.

Geometry only: points in metres, rounded to 12 decimals before hashing.
"""

from __future__ import annotations

import hashlib
from typing import Iterable

from implicit_geometry_kernel.blade.loft.parallel_cuts import shell_graph_at
import numpy as np


def geometry_digest(geo, zs: Iterable[float]) -> str:
    """SHA-256 of the blade's shell graphs, transverse members and tip closure at ``zs``.

    Parameters
    ----------
    geo:
        The blade (anything with ``section_at(z).shell_graph()``).
    zs:
        Span stations, metres; normally a mesh's ``stations``.

    Returns
    -------
    str
        64 hex characters. Values are rounded to 12 decimals first, so noise
        in the last bits changes the digest only on a rounding boundary.
    """
    h = hashlib.sha256()

    def floats(values) -> None:
        arr = np.round(np.asarray(values, dtype=np.float64), 12) + 0.0  # +0.0 folds -0.0
        h.update(np.asarray(arr.shape, dtype="<i8").tobytes())
        h.update(np.ascontiguousarray(arr, dtype="<f8").tobytes())

    def text(*values) -> None:
        h.update("\x1f".join(str(v) for v in values).encode("utf-8"))
        h.update(b"\x1e")

    members = tuple(getattr(geo, "transverse", ()) or ())
    tip = getattr(geo, "tip_closure", None)
    for z in (float(v) for v in zs):
        floats([z])
        graph = shell_graph_at(geo, z)
        for group, runs in (("loop", graph.loop), ("web", graph.webs), ("branch", getattr(graph, "branches", ()))):
            for run in runs:
                text(group, run.name, tuple(getattr(run, "layers", ())))
                floats(np.asarray(run.points, float))
                floats([float(getattr(run, "thickness", 0.0)), float(getattr(run, "eccentricity_m", 0.0))])
                floats(np.asarray(getattr(run, "layer_thicknesses_m", ()), float))
        for m in members:
            if abs(float(m.z) - z) <= 1e-8:
                text("transverse", m.name)
                floats([float(m.z), float(m.thickness)])
    if tip is not None:
        text("tip_closure", getattr(tip, "name", ""), getattr(tip, "partition", ""))
        floats([float(getattr(geo, "tip_closure_z", np.nan))])
    return h.hexdigest()


__all__ = ["geometry_digest"]
