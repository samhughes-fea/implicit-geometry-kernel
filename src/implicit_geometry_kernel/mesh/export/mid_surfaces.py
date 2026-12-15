"""Mid-surface export of a shell mesh: OBJ groups, STL solids or STEP shells, one per mesh region."""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

import numpy as np

from implicit_geometry_kernel.mesh.shell.types import ShellMesh


def _keeps(mesh: ShellMesh, i: int, want: set[str] | None) -> bool:
    if want is None:
        return True
    name = mesh.name[i]
    keys = {name, name.split(":", 1)[0], mesh.partition[i], mesh.surface[i]}
    return bool(keys & want)


def mid_surface_groups(mesh: ShellMesh, members: Iterable[str] | None = None) -> list[tuple[str, np.ndarray, list[tuple[int, ...]]]]:
    """The mesh's elements grouped by region name, each with its own node block.

    Returns ``[(name, nodes, faces)]`` in first-seen order: ``nodes`` is
    ``(n, 3)`` in metres and each face indexes ``nodes`` with the element's own
    corner order (quads stay quads). ``members`` keeps an element when it names
    the element's region (``"rib_mid:cell_0"``), the region before its ``:``
    (``"rib_mid"``, ``"tip_closure"``), its partition or its surface
    (``"skin"``, ``"web"``, ``"rib"``, ``"tip_closure"``, ...).
    """
    want = None if members is None else {str(m) for m in members}
    order: list[str] = []
    elems: dict[str, list[int]] = {}
    for i in range(len(mesh.elements)):
        if not _keeps(mesh, i, want):
            continue
        name = mesh.name[i]
        if name not in elems:
            elems[name] = []
            order.append(name)
        elems[name].append(i)
    nodes = np.asarray(mesh.nodes, float)
    groups = []
    for name in order:
        corner_ids = sorted({n for i in elems[name] for n in mesh.elements[i]})
        local = {n: k for k, n in enumerate(corner_ids)}
        faces = [tuple(local[n] for n in mesh.elements[i]) for i in elems[name]]
        groups.append((name, nodes[corner_ids], faces))
    return groups


def _write_obj(path: Path, groups) -> None:
    lines: list[str] = []
    base = 0
    for name, verts, faces in groups:
        lines.append(f"g {name}")
        lines += [f"v {x:.9g} {y:.9g} {z:.9g}" for x, y, z in verts]
        lines += ["f " + " ".join(str(base + i + 1) for i in face) for face in faces]
        base += len(verts)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_stl(path: Path, groups) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for name, verts, faces in groups:
            fh.write(f"solid {name}\n")
            for face in faces:
                for k in range(1, len(face) - 1):
                    a, b, c = verts[face[0]], verts[face[k]], verts[face[k + 1]]
                    n = np.cross(b - a, c - a)
                    ln = float(np.linalg.norm(n))
                    if ln:
                        n = n / ln
                    fh.write(f" facet normal {n[0]:.6e} {n[1]:.6e} {n[2]:.6e}\n  outer loop\n")
                    for p in (a, b, c):
                        fh.write(f"   vertex {p[0]:.9e} {p[1]:.9e} {p[2]:.9e}\n")
                    fh.write("  endloop\n endfacet\n")
            fh.write(f"endsolid {name}\n")


def _warped(quad: np.ndarray, rtol: float = 1e-9) -> bool:
    """True when a quad's fourth corner is off the plane of the other three, relative to its size."""
    a, b, c, d = quad
    n = np.cross(b - a, c - a)
    scale = max(float(np.linalg.norm(c - a)), 1e-300)
    ln = float(np.linalg.norm(n))
    return ln > 0.0 and abs(float(np.dot(d - a, n / ln))) > rtol * scale


def _write_step(path: Path, groups) -> None:
    try:
        import cadquery as cq
    except ImportError as exc:
        raise ImportError(
            "STEP export needs extra [cad] (cadquery). Install implicit-geometry-kernel[cad]."
        ) from exc
    shells = []
    for name, verts, faces in groups:
        cq_faces = []
        for face in faces:
            pts = [cq.Vector(*map(float, verts[i])) for i in face]
            if len(face) == 4 and _warped(verts[list(face)]):
                # a warped quad is not planar: two triangles keep every face flat
                for tri in ((pts[0], pts[1], pts[2]), (pts[0], pts[2], pts[3])):
                    cq_faces.append(cq.Face.makeFromWires(cq.Wire.makePolygon([*tri, tri[0]])))
                continue
            cq_faces.append(cq.Face.makeFromWires(cq.Wire.makePolygon([*pts, pts[0]])))
        shell = cq.Shell.makeShell(cq_faces)
        if hasattr(shell, "label"):
            shell.label = str(name)
        shells.append(shell)
    if not shells:
        raise ValueError("no mid-surface elements to export")
    compound = cq.Compound.makeCompound(shells)
    cq.exporters.export(compound, str(path))


def write_mid_surfaces(mesh: ShellMesh, path, members: Iterable[str] | None = None) -> str:
    """Write a shell mesh's mid-surfaces, one group per region, as OBJ, STL or STEP.

    The surfaces are the mesh itself (decision 0005), so what a CAD tool or
    viewer shows is what a solver meshes: skin and web quads, rib and tip
    closure triangles, with the region names of
    ``ShellMesh.name``. ``.obj`` writes
    one ``g`` group per region with quads kept; ``.stl`` one ``solid`` per
    region, quads split into two triangles; ``.step`` / ``.stp`` one shell of
    planar faces per region (warped quads as two triangles) and needs the
    ``[cad]`` extra. ``members`` filters as in ``mesh.export.mid_surface_groups``.
    The mesh's :meth:`~implicit_geometry_kernel.mesh.ShellMesh.provenance` goes to
    ``<stem>.provenance.json`` beside the file (decision 0047).

    Example::

        from implicit_geometry_kernel.mesh import shell_mesh
        from implicit_geometry_kernel.mesh.export import write_mid_surfaces

        write_mid_surfaces(shell_mesh(geo, h=0.05), "mids.obj", members=("skin", "web"))

    .. versionadded:: 0.9.10
        Replaces ``BladeGeometry.write_mid_surfaces``, which lofted strips
        between sampled stations and goes in 0.9.12.
    """
    path = Path(path)
    groups = mid_surface_groups(mesh, members)
    suffix = path.suffix.lower()
    if suffix == ".obj":
        _write_obj(path, groups)
    elif suffix == ".stl":
        _write_stl(path, groups)
    elif suffix in (".step", ".stp"):
        _write_step(path, groups)
    else:
        raise ValueError(f"write_mid_surfaces: unknown suffix {path.suffix!r}; use .obj, .stl, .step or .stp")
    from implicit_geometry_kernel.provenance import write_sidecar

    write_sidecar(path, mesh.provenance())
    return str(path)


__all__ = ["mid_surface_groups", "write_mid_surfaces"]
