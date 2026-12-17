"""Global reach of a shell mesh's offsets (decision 0048, plan RB9).

:func:`shell_medial_radii` runs :func:`~implicit_geometry_kernel.blade.medial_radii`
on the nodes of a shell mesh's sheets, with each node's laminate normal ``e3``
(:func:`~implicit_geometry_kernel.mesh.reference_frames`) and the
principal curvatures of its partition's patch signed to that normal. The result says
how far each node may be offset along ``e3`` (the outer mould line at ``+t/2``, a cap
stack's mid-plane, a solid layer's face) before the offset meets another part of the
blade or passes a centre of curvature: :meth:`MedialRadii.check_offset
<implicit_geometry_kernel.blade.MedialRadii.check_offset>`.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from implicit_geometry_kernel.blade.reach import MedialRadii, medial_radii

__all__ = ["shell_medial_radii"]


def shell_medial_radii(mesh: Any, geo: Any, *, surfaces: Sequence[str] = ("skin",),
                       r_max: float | None = None) -> MedialRadii:
    """Medial radii on both sides of every node of the chosen sheets of ``mesh`` (R11.22).

    Parameters
    ----------
    mesh : ShellMesh
        The blade's shell mesh.
    geo : BladeGeometry
        The blade the mesh was built from.
    surfaces : sequence of str
        Sheet kinds sampled together, from ``"skin"``, ``"web"`` and ``"stringer"``.
        The default, the skin alone, gives the reach of the outer mould line and of
        the skin laminate's inner face; adding ``"web"`` makes a web a wall the skin's
        inward offset must not cross (a web foot then bounds the skin at its joint).
    r_max : float, optional
        Largest radius searched (default: the mesh's bounding-box diagonal).

    Returns
    -------
    MedialRadii
        ``plus`` along each node's ``e3``, ``minus`` against it; ``index`` holds node
        numbers. A node on a seam takes the first partition in name order.

    Raises
    ------
    ValueError
        If a surface kind is unknown or no node lies on the chosen sheets.
    """
    from implicit_geometry_kernel.mesh.shell.fields import surface_tensors
    from implicit_geometry_kernel.mesh.shell.frames import reference_frames

    kinds = tuple(surfaces)
    unknown = sorted(set(kinds) - {"skin", "web", "stringer"})
    if unknown:
        raise ValueError(f"unknown surface kinds {unknown}: use 'skin', 'web' or 'stringer'")
    nodes = np.asarray(mesh.nodes, float)
    seen: dict[int, int] = {}
    normal: list[np.ndarray] = []
    k1: list[float] = []
    k2: list[float] = []
    for name in sorted({p for p, srf in zip(mesh.partition, mesh.surface) if srf in kinds}):
        rf = reference_frames(mesh, geo, partition=name, at="nodes")
        st = surface_tensors(mesh, geo, partition=name, at="nodes")
        rows = {int(k): i for i, k in enumerate(st.node)}
        for i, k in enumerate(rf.node):
            k = int(k)
            j = rows.get(k)
            if k in seen or j is None:
                continue
            e3 = rf.frame[i, 2]
            a, b = float(st.tensors.k1[j]), float(st.tensors.k2[j])
            if float(st.tensors.normal[j] @ e3) < 0.0:
                a, b = -b, -a  # the patch normal is against e3: curvatures change sign
            seen[k] = len(normal)
            normal.append(e3)
            k1.append(a)
            k2.append(b)
    if not seen:
        raise ValueError(f"no node of the mesh lies on a sheet of kind {list(kinds)}")
    ids = np.fromiter(seen.keys(), dtype=np.int64, count=len(seen))
    nrm = np.asarray(normal, float)
    nrm = nrm / np.linalg.norm(nrm, axis=1, keepdims=True)
    return medial_radii(nodes[ids], nrm, k1=np.asarray(k1), k2=np.asarray(k2), r_max=r_max, index=ids)
