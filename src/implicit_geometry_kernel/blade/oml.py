"""OML and mid-surface triangle/OBJ writers for :class:`BladeGeometry`."""

from __future__ import annotations


from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    pass


def write_stl_solid(fh, name: str, verts: np.ndarray, faces: list) -> None:
    """Write one ASCII STL ``solid`` block of triangles ``faces`` on ``verts`` to the open file ``fh``."""
    fh.write(f"solid {name}\n")
    for i, j, k in faces:
        n = np.cross(verts[j] - verts[i], verts[k] - verts[i])
        ln = np.linalg.norm(n)
        if ln:
            n = n / ln
        fh.write(f" facet normal {n[0]:.6e} {n[1]:.6e} {n[2]:.6e}\n  outer loop\n")
        for p in (verts[i], verts[j], verts[k]):
            fh.write(f"   vertex {p[0]:.6e} {p[1]:.6e} {p[2]:.6e}\n")
        fh.write("  endloop\n endfacet\n")
    fh.write(f"endsolid {name}\n")


def write_tri_mesh(path, verts: np.ndarray, faces: list, solid_name: str = "oml") -> None:
    """Write a triangle mesh as OBJ (by suffix) or as one ASCII STL solid named ``solid_name``."""
    path = Path(path)
    if path.suffix.lower() == ".obj":
        lines = [f"v {x:g} {y:g} {z:g}" for x, y, z in verts]
        lines += [f"f {i + 1} {j + 1} {k + 1}" for i, j, k in faces]
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8") as fh:
        write_stl_solid(fh, solid_name, verts, faces)


def write_oml(geo, path, n_span: int = 41, n_chord: int = 81) -> str:
    """Watertight OML as STL or OBJ from a quad grid of span rings.

    A :class:`~implicit_geometry_kernel.provenance.Provenance` goes to
    ``<stem>.provenance.json`` beside the file (decision 0047).
    """
    path = Path(path)
    zs = np.linspace(geo.stations[0].z, geo.stations[-1].z, int(n_span))
    rings = []
    for z in zs:
        poly = geo.oml_polyline(z)
        if np.allclose(poly[0], poly[-1]):
            poly = poly[:-1]
        idx = np.linspace(0, len(poly) - 1, int(n_chord), endpoint=False)
        rings.append(np.vstack([poly[int(i) % len(poly)] for i in np.round(idx)]))
    verts = np.vstack(rings)
    ns, nc = len(rings), int(n_chord)
    faces = []
    for i in range(ns - 1):
        for j in range(nc):
            a = i * nc + j
            b = i * nc + (j + 1) % nc
            c = (i + 1) * nc + (j + 1) % nc
            d = (i + 1) * nc + j
            faces.append((a, b, c))
            faces.append((a, c, d))
    for base, sign in ((0, 1), ((ns - 1) * nc, -1)):
        hub = verts[base:base + nc].mean(axis=0)
        verts = np.vstack([verts, hub])
        h = len(verts) - 1
        for j in range(nc):
            if sign > 0:
                faces.append((h, base + j, base + (j + 1) % nc))
            else:
                faces.append((h, base + (j + 1) % nc, base + j))
    write_tri_mesh(path, verts, faces, solid_name="oml")
    from implicit_geometry_kernel.provenance import collect_provenance, write_sidecar

    write_sidecar(path, collect_provenance("oml", details={"format": path.suffix.lower().lstrip("."),
                                                           "n_span": int(n_span), "n_chord": int(n_chord),
                                                           "stations": [float(s.z) for s in geo.stations]}))
    return str(path)


