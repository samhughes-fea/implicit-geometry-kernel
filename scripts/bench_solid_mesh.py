"""Compare the kernel's solid meshes with Gmsh meshes of the same regions and write the numbers as JSON.

    python scripts/bench_solid_mesh.py                         # the default blades, prints JSON
    python scripts/bench_solid_mesh.py --layout 3D-F-LC-0R --trailing-edge medial --h 0.02
    python scripts/bench_solid_mesh.py --span                  # adds the layered solid of one bay

Needs ``gmsh`` (extra ``[mesh]``). The section rows compare
:func:`implicit_geometry_kernel.mesh.section_solid_mesh` with
:func:`implicit_geometry_kernel.mesh.gmsh.section_solid_mesh`, both quadratic: wall
time, counts, the least and median scaled Jacobian of the element corners, area, second moments, the torsion constant of the material and the largest area
difference of a region. The span rows compare
:func:`implicit_geometry_kernel.mesh.layered_solid_mesh` with
:func:`implicit_geometry_kernel.mesh.gmsh.span_solid_mesh` by volume.

The torsion constant is the strictest of these. It solves a potential problem over the
mesh, so a gap between two regions, an overlap or a crack along an interface changes it,
where an area only sees the sum. It is taken with one unit modulus everywhere (a
geometric constant), on the walls alone (``walls``) and with the cores filled in
(``all``). Times depend on the machine: compare rows from one run.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path


def blade(layout: str = "2D-F-LC-0R", trailing_edge: str = "pinch"):
    """A tapered, twisted NACA 2418 blade, from public inputs only."""
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    foil = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, foil, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, layout, 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge=trailing_edge)


def _tables(kind: str):
    """Quadrature weights, shape functions and their derivatives of a section element."""
    import numpy as np

    if kind.startswith("T"):
        a, b = 0.445948490915965, 0.091576213509771
        pts = np.array([(a, a), (1 - 2 * a, a), (a, 1 - 2 * a), (b, b), (1 - 2 * b, b), (b, 1 - 2 * b)])
        w = np.repeat([0.223381589678011, 0.109951743655322], 3) / 2
        L = np.column_stack([1 - pts.sum(axis=1), pts])
        dL = np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]])
        if kind == "T3":
            return w, L, np.broadcast_to(dL, (len(w), 3, 2))
        pairs = [(0, 1), (1, 2), (2, 0)]
        N = np.column_stack([L * (2 * L - 1), *(4 * L[:, i] * L[:, j] for i, j in pairs)])
        dN = np.concatenate([(4 * L[:, :, None] - 1) * dL,
                             np.stack([4 * (L[:, [i]] * dL[j] + L[:, [j]] * dL[i]) for i, j in pairs], axis=1)], axis=1)
        return w, N, dN
    g, gw = np.polynomial.legendre.leggauss(3)
    x, y = (v.ravel() for v in np.meshgrid(g, g))
    w = np.outer(gw, gw).ravel()
    s = np.array([(-1, -1), (1, -1), (1, 1), (-1, 1)], float)
    X, Y = 1 + x[:, None] * s[:, 0], 1 + y[:, None] * s[:, 1]
    if kind == "Q4":
        return w, X * Y / 4, np.stack([s[:, 0] * Y, s[:, 1] * X], axis=2) / 4
    ax, by = x[:, None] * s[:, 0], y[:, None] * s[:, 1]
    corner = X * Y * (ax + by - 1) / 4
    dcorner = np.stack([s[:, 0] * Y * (2 * ax + by), s[:, 1] * X * (ax + 2 * by)], axis=2) / 4
    mids = [(1 - x**2) * (1 - y), (1 + x) * (1 - y**2), (1 - x**2) * (1 + y), (1 - x) * (1 - y**2)]
    dmids = [(-2 * x * (1 - y), -(1 - x**2)), (1 - y**2, -2 * y * (1 + x)),
             (-2 * x * (1 + y), 1 - x**2), (-(1 - y**2), -2 * y * (1 - x))]
    N = np.column_stack([corner, *(m / 2 for m in mids)])
    dN = np.concatenate([dcorner, np.stack([np.column_stack(d) / 2 for d in dmids], axis=1)], axis=1)
    return w, N, dN


def torsion_constant(mesh) -> float:
    """Saint-Venant torsion constant J (m⁴) of a section mesh taken as one material, by its warping function."""
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    nodes = np.asarray(mesh.nodes, float) - np.asarray(mesh.properties()[1])
    n = len(nodes)
    rows, cols, vals, load, polar = [], [], [], np.zeros(n), 0.0
    for kind in sorted(set(mesh.kinds)):
        conn = np.array([e for e, k in zip(mesh.elements, mesh.kinds) if k == kind], int)
        w, N, dN = _tables(kind)
        X = nodes[conn]
        J = np.einsum("qai,eaj->eqij", dN, X)
        dA = w * np.linalg.det(J)
        B = np.einsum("eqij,qaj->eqai", np.linalg.inv(J), dN)
        x, y = np.moveaxis(np.einsum("qa,eai->eqi", N, X), 2, 0)
        polar += float(np.sum(dA * (x * x + y * y)))
        K = np.einsum("eq,eqai,eqbi->eab", dA, B, B)
        np.add.at(load, conn, np.einsum("eq,eqa->ea", dA * y, B[..., 0]) - np.einsum("eq,eqa->ea", dA * x, B[..., 1]))
        rows.append(np.broadcast_to(conn[:, :, None], K.shape).ravel())
        cols.append(np.broadcast_to(conn[:, None, :], K.shape).ravel())
        vals.append(K.ravel())
    K = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsc()
    warp = np.zeros(n)
    warp[1:] = spsolve(K[1:, 1:], load[1:])
    return polar - float(warp @ load)


def corner_quality(mesh):
    """``(E,)`` scaled Jacobian of each element's corners: least over the corners of ``sin`` of the angle there
    (an equilateral triangle is brought to 1)."""
    import numpy as np

    out = np.zeros(mesh.n_elements)
    for i, (e, kind) in enumerate(zip(mesh.elements, mesh.kinds)):
        X = mesh.nodes[np.asarray(e[:int(kind[0] == "Q") + 3])]
        a, b = np.roll(X, -1, axis=0) - X, np.roll(X, 1, axis=0) - X
        sin = (a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))
        out[i] = sin.min() * (1.0 if kind[0] == "Q" else 2.0 / np.sqrt(3.0))
    return out


def section_rows(geo, z: float, h: float, wall_size: float, regions: str = "all") -> list[dict]:
    """The kernel's row and Gmsh's for one section, both quadratic, with the differences in the kernel's."""
    import numpy as np

    from implicit_geometry_kernel import mesh as igk_mesh
    from implicit_geometry_kernel.mesh import gmsh as reference

    cut = geo.section_at(z)
    cut.solid_regions()  # built once, outside both times
    t0 = time.perf_counter()
    kernel = igk_mesh.section_solid_mesh(cut, element_size=h, order=2, regions=regions)
    t1 = time.perf_counter()
    gmsh = reference.section_solid_mesh(cut, h, wall_size=wall_size, order=2, regions=regions)
    t2 = time.perf_counter()
    rows = []
    for name, mesh, seconds in (("kernel", kernel, t1 - t0), ("gmsh", gmsh, t2 - t1)):
        area, centroid, ixx, iyy, ixy = mesh.properties()
        q = corner_quality(mesh)
        rows.append({"mesher": name, "regions": regions, "z": z, "h": h, "mesh_s": round(seconds, 3),
                     "nodes": mesh.n_nodes, "elements": mesh.n_elements,
                     "scaled_jacobian_min": round(float(q.min()), 4),
                     "scaled_jacobian_median": round(float(np.median(q)), 3),
                     "area": area, "ixx": ixx, "iyy": iyy, "torsion": torsion_constant(mesh)})
    ours, ref = rows
    ours["difference"] = {k: ours[k] / ref[k] - 1.0 for k in ("area", "ixx", "iyy", "torsion")}
    a, b = kernel.region_areas(), gmsh.region_areas()
    ours["region_area_difference"] = {k: a.get(k, 0.0) / b[k] - 1.0 for k in b}
    return rows


def span_rows(geo, zs, h: float, wall_size: float) -> list[dict]:
    """The layered solid's row and Gmsh's for the bays between ``zs``."""
    from implicit_geometry_kernel.mesh import column_shell_mesh, layered_solid_mesh
    from implicit_geometry_kernel.mesh.gmsh import span_solid_mesh

    zs = [float(z) for z in zs]
    t0 = time.perf_counter()
    kernel = layered_solid_mesh(geo, column_shell_mesh(geo, h=h, zs=[zs[0], zs[-1]]), h=h, order=2)
    t1 = time.perf_counter()
    gmsh = span_solid_mesh(geo, zs, h, wall_size=wall_size)
    t2 = time.perf_counter()
    a, b = kernel.region_volumes(), gmsh.region_volumes()
    return [{"mesher": "kernel", "zs": zs, "h": h, "mesh_s": round(t1 - t0, 2), "nodes": kernel.n_nodes,
             "elements": kernel.n_elements, "volume": sum(a.values()),
             "difference": {"volume": sum(a.values()) / sum(b.values()) - 1.0},
             "region_volume_difference": {k: a.get(k, 0.0) / b[k] - 1.0 for k in b}},
            {"mesher": "gmsh", "zs": zs, "h": h, "mesh_s": round(t2 - t1, 2), "nodes": gmsh.n_nodes,
             "elements": gmsh.n_elements, "volume": sum(b.values())}]


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--layout", nargs="+", default=["2D-F-LC-0R", "3D-F-LC-0R"])
    parser.add_argument("--trailing-edge", nargs="+", default=["pinch", "medial"])
    parser.add_argument("--z", type=float, default=2.0)
    parser.add_argument("--h", type=float, nargs="+", default=[0.02])
    parser.add_argument("--wall-size", type=float, default=0.002, help="Gmsh's edge in the walls, metres")
    parser.add_argument("--span", action="store_true", help="also compare the layered solid of the 0.25 m after z")
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args(argv)
    rows = []
    for layout in args.layout:
        for te in args.trailing_edge:
            geo = blade(layout, te)
            case = {"layout": layout, "trailing_edge": te}
            for h in args.h:
                for regions in ("all", "walls"):
                    rows += [{**case, **r} for r in section_rows(geo, args.z, h, args.wall_size, regions)]
            if args.span:
                rows += [{**case, **r} for r in span_rows(geo, [args.z, args.z + 0.125, args.z + 0.25], 0.05, 0.02)]
    text = json.dumps(rows, indent=2)
    if args.out is None:
        sys.stdout.write(text + "\n")
    else:
        args.out.write_text(text + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
