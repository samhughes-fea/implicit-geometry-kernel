"""Point records of shell mesh nodes (decision 0036, 0038; plan CR8).

The section jet's :class:`~implicit_geometry_kernel.blade.probe.PointRecord` gives a
section point its arc position, frame, curvature and the through-thickness metric. A
mesh node gets the same from :func:`node_records`: its host and arc position from the
mesh (decision 0038, :func:`~implicit_geometry_kernel.mesh.node_parameters`), its axis
arc length ``s``, the laminate frame E (``mesh.shell.frames.reference_frames``) and the
mean and Gaussian curvature of its partition's patch, so ``area_ratio(n)`` is the
area of the parallel surface at ``n`` per unit mid-surface area, ``det(1 - n S)``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

__all__ = ["NodeRecords", "node_records"]


@dataclass(frozen=True)
class NodeRecords:
    """Per node of a shell mesh: where it is and the geometry a wall model needs there.

    Attributes
    ----------
    host, a:
        The node's host (``"loop"``, a web's name, or ``""`` inside a rib or the tip)
        and arc position in metres on it (decision 0038).
    s:
        Axis arc length of the node's span position, metres.
    partition:
        The partition the frame and curvatures were read on (``""`` where none: a rib or
        tip interior). A node on a seam takes the first partition in name order.
    frame:
        ``(n, 3, 3)`` rows ``e1``, ``e2``, ``e3`` of the laminate frame E; NaN where none.
    mean, gaussian:
        Mean and Gaussian curvature of the patch at the node, 1/m and 1/m²; NaN where none.
    """

    host: tuple[str, ...]
    a: np.ndarray
    s: np.ndarray
    partition: tuple[str, ...]
    frame: np.ndarray
    mean: np.ndarray
    gaussian: np.ndarray

    def area_ratio(self, n: Any) -> np.ndarray:
        """``det(1 - n S) = 1 - 2 H n + K n²``: parallel-surface area at ``n`` per unit area.

        Parameters
        ----------
        n : float or array_like
            Offset along the node normal in metres; broadcast against the nodes.

        Returns
        -------
        ndarray
            Area ratio per node.
        """
        z = np.asarray(n, float)
        return 1.0 - 2.0 * self.mean * z + self.gaussian * z * z

    def band_area(self, n0: Any, n1: Any) -> np.ndarray:
        """``∫ det(1 - n S) dn`` from ``n0`` to ``n1``: a layer's volume per unit mid-surface area.

        Parameters
        ----------
        n0, n1 : float or array_like
            Band ends along the node normal in metres.

        Returns
        -------
        ndarray
            Volume per unit mid-surface area per node, in metres.
        """
        a, b = np.asarray(n0, float), np.asarray(n1, float)
        return (b - a) - self.mean * (b * b - a * a) + self.gaussian * (b**3 - a**3) / 3.0


def node_records(mesh: Any, geo: Any) -> NodeRecords:
    """The point record of every node of ``mesh`` built from ``geo`` (plan CR8).

    Parameters
    ----------
    mesh : ShellMesh
        The blade's shell mesh.
    geo : BladeGeometry
        The blade the mesh was built from.

    Returns
    -------
    NodeRecords
        One record per node.
    """
    from implicit_geometry_kernel.blade.reference_axis import reference_axis
    from implicit_geometry_kernel.mesh.shell.fields import node_parameters, surface_tensors
    from implicit_geometry_kernel.mesh.shell.frames import reference_frames

    nodes = np.asarray(mesh.nodes, float)
    n = len(nodes)
    if len(getattr(mesh, "node_host", ())) == n:
        host, arc = tuple(mesh.node_host), np.asarray(mesh.node_arc, float)
    else:
        host, arc = node_parameters(mesh, geo)
    axis = reference_axis(geo)
    s = np.asarray(axis.arc_length(np.clip(nodes[:, 2], axis.z_root, axis.z_tip)), float)
    part = [""] * n
    frame = np.full((n, 3, 3), np.nan)
    mean = np.full(n, np.nan)
    gauss = np.full(n, np.nan)
    sheets = sorted({p for p, srf in zip(mesh.partition, mesh.surface) if srf in ("skin", "web")})
    for name in sheets:
        rf = reference_frames(mesh, geo, partition=name, at="nodes")
        st = surface_tensors(mesh, geo, partition=name, at="nodes")
        rows = {int(k): i for i, k in enumerate(st.node)}
        for i, k in enumerate(rf.node):
            k = int(k)
            if part[k]:
                continue
            part[k] = name
            frame[k] = rf.frame[i]
            j = rows.get(k)
            if j is not None:
                sign = 1.0 if float(st.tensors.normal[j] @ rf.frame[i, 2]) >= 0.0 else -1.0
                mean[k] = sign * float(st.tensors.mean[j])
                gauss[k] = float(st.tensors.gaussian[j])
    return NodeRecords(host, arc, s, tuple(part), frame, mean, gauss)
