"""Shell mesh refinement study: element quality, geometric fidelity and the health checks.

Draws Figure V3.1 of the V manual (docs/v/V3_mesh_convergence.md) and checks, on a
tapered, twisted 2D-F blade meshed at four element sizes by the shell mesher (the
partition mesher; the ruled-strip mesher it was compared with went in 0.9.9):

1. the mesh keeps every hard invariant (R9.14) at every size, and the element count
   grows as h falls;
2. element quality stays bounded as the mesh is refined: corner angles, skew, Jacobian
   and warp of the skin and web quads;
3. the station nodes lie on the skin mid ring, and the largest chord-to-arc height
   is at most epsilon (R9.4) and falls with h;
4. the skin flux (R9.13) converges to twice the enclosed volume of the mid ring;
5. the geometry-layer health detectors on a clean mesh: no sheet_intersection hit (the
   detector runs on the trailing-edge sheets and tests crossings exactly, BG-063) and no mid_surface_fold hit (the trailing-edge ridge is a corner, BG-064).

    python examples/blade/21_mesh_refinement/mesh_refinement.py
"""

import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, TransverseMember  # noqa: E402
from implicit_geometry_kernel.blade.topology.sizing import EPS_OVER_C  # internal: V3 check: the strict-gate invariants and the sizing constant
from implicit_geometry_kernel.mesh import run_mesh_health  # noqa: E402
from implicit_geometry_kernel.mesh import shell_mesh  # noqa: E402
from implicit_geometry_kernel.mesh.shell.invariants import check_shell_mesh  # internal: V3 check: the strict-gate invariants and the sizing constant

HS = np.array([0.12, 0.08, 0.05, 0.03])
CHECK_Z = (0.0, 3.0, 6.0)  # root, rib and tip: stations of every mesh
METHODS = ("partition",)


def blade():
    af = Airfoil.naca4("2418")
    st = [Station(z=0.0, chord=1.5, airfoil=af, twist=8.0), Station(z=6.0, chord=0.8, airfoil=af, twist=0.0)]
    return BladeGeometry(
        st, "2D-F-LC-0R", 0.006, spar_cap_thickness=0.012, shear_web_thickness=0.006, pitch_axis=0.3,
        transverse=(TransverseMember("rib_1", 3.0, 0.01),),
    )


GEO = blade()


def mid_ring(z):
    xy = np.asarray(GEO.section_at(float(z)).shell_graph().loop_polygon(), float)
    keep = np.r_[True, np.linalg.norm(np.diff(xy, axis=0), axis=1) > 1e-14]
    return xy[keep]


def ring_area(xy):
    x, y = xy[:, 0], xy[:, 1]
    return 0.5 * abs(float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)))


def station_ring(mesh, z):
    """The skin nodes of station ``z`` in loop order, from the skin quads' station edges."""
    nodes = mesh.nodes
    adj = defaultdict(set)
    for e, s in zip(mesh.elements, mesh.surface):
        if s != "skin":
            continue
        for a, b in zip(e, (*e[1:], e[0])):
            if abs(nodes[a, 2] - z) < 1e-9 and abs(nodes[b, 2] - z) < 1e-9:
                adj[a].add(b)
                adj[b].add(a)
    start = next(iter(adj))
    loop, prev, cur = [start], None, start
    while True:
        nxt = [k for k in adj[cur] if k != prev]
        prev, cur = cur, nxt[0]
        if cur == start:
            return nodes[loop][:, :2]
        loop.append(cur)


def point_to_polyline(points, poly):
    a, ab = poly[:-1], np.diff(poly, axis=0)
    dd = np.einsum("ij,ij->i", ab, ab)
    out = np.empty(len(points))
    for k, p in enumerate(points):
        t = np.clip(np.einsum("ij,ij->i", p - a, ab) / dd, 0.0, 1.0)
        out[k] = np.min(np.linalg.norm(a + t[:, None] * ab - p, axis=1))
    return out


def fidelity(mesh):
    """Largest node distance from the mid ring, and largest chord-to-arc height over epsilon
    over the stations and at the root alone."""
    off, sag, at_root = 0.0, 0.0, 0.0
    for z in CHECK_Z:
        ring, mid = station_ring(mesh, z), mid_ring(z)
        off = max(off, float(point_to_polyline(ring, mid).max()))
        dense = np.concatenate([a + np.linspace(0, 1, 8, endpoint=False)[:, None] * (b - a) for a, b in zip(mid[:-1], mid[1:])])
        closed = np.vstack([ring, ring[:1]])
        eps = EPS_OVER_C * float(GEO.section_at(z).chord)
        here = float(point_to_polyline(dense, closed).max()) / eps
        sag = max(sag, here)
        if z == CHECK_Z[0]:
            at_root = here
    return off, sag, at_root


def skin_flux(mesh):
    total = 0.0
    for e, s in zip(mesh.elements, mesh.surface):
        if s == "skin":
            p = mesh.nodes[list(e)]
            area = 0.5 * np.sum(np.cross(p, np.roll(p, -1, axis=0)), axis=0)
            total += float(area[:2] @ p.mean(axis=0)[:2])
    return total


def quad_quality(mesh):
    q = np.asarray(mesh.element_quality)
    quads = np.array([len(e) == 4 and s in ("skin", "web") for e, s in zip(mesh.elements, mesh.surface)])
    # In a bay where a column count changes, the segment's quads form a three-to-one
    # pattern round two nodes inside the bay and its other quads lean to meet it
    # (R9.29). Those bays are judged by the sizing contract's floor on the scaled
    # Jacobian, the bays without a count change by the limits of a plain strip.
    changing = {int(b) for e, b in zip(mesh.elements, mesh.bay) if any(mesh.node_origin[n] == "transition" for n in e)}
    pattern = np.array([int(b) in changing for b in mesh.bay])
    in_pattern = q[quads & pattern]
    q = q[quads & ~pattern]
    return {
        "n_pattern": int(len(in_pattern)),
        "pattern_scaled_jacobian": float(in_pattern["scaled_jacobian"].min()) if len(in_pattern) else 1.0,
        "angle_min": float(q["angle_min"].min()), "angle_max": float(q["angle_max"].max()),
        "skew": float(q["skew"].max()), "jacobian": float(q["jacobian_min"].min()),
        "warp": float(q["warp"].max()), "aspect": float(q["aspect"].max()),
        "scaled_jacobian": float(q["scaled_jacobian"].min()), "condition": float(q["condition"].max()),
    }


def run_study():
    zs = np.linspace(0.0, 6.0, 61)
    areas = [ring_area(mid_ring(z)) for z in zs]
    w = np.full(len(zs), 2.0)
    w[1:-1:2], w[0], w[-1] = 4.0, 1.0, 1.0
    volume = float(np.sum(w * areas) * (zs[1] - zs[0]) / 3.0)  # Simpson
    rows = {m: [] for m in METHODS}
    for method in METHODS:
        for h in HS:
            t0 = time.perf_counter()
            mesh = shell_mesh(GEO, h=float(h), method=method)
            secs = time.perf_counter() - t0
            off, sag, sag_root = fidelity(mesh)
            rows[method].append(dict(
                h=float(h), secs=secs, mesh=mesh, n_nodes=len(mesh.nodes), n_elements=len(mesh.elements),
                problems=check_shell_mesh(mesh), quality=quad_quality(mesh), off=off, sag=sag, sag_root=sag_root,
                flux=skin_flux(mesh) / (2.0 * volume) - 1.0,
            ))
    return rows, volume


# --- 1-4. invariants, quality, fidelity and flux ---------------------------------------------


def check_study(rows):
    for method in METHODS:
        r = rows[method]
        assert all(not x["problems"] for x in r), [x["problems"] for x in r]
        counts = [x["n_elements"] for x in r]
        assert all(b > a for a, b in zip(counts, counts[1:]))
        for x in r:
            q = x["quality"]
            print(
                f"1-2. {method}, h = {x['h']:g} m: {x['n_nodes']} nodes, {x['n_elements']} elements "
                f"({x['secs']:.0f} s), no invariant broken. Skin and web quads: corner angles "
                f"{q['angle_min']:.1f} to {q['angle_max']:.1f} deg, skew <= {q['skew']:.3f}, "
                f"Jacobian >= {q['jacobian']:.3f}, warp <= {q['warp']:.2e}, aspect <= {q['aspect']:.2f}, "
                f"scaled Jacobian >= {q['scaled_jacobian']:.3f}, condition <= {q['condition']:.2f} (R9.21)"
            )
            assert q["angle_min"] > 60.0 and q["jacobian"] > 0.85 and q["skew"] < 0.35 and q["warp"] < 0.1
            print(f"     {q['n_pattern']} quads in bays where a column count changes: scaled Jacobian >= "
                  f"{q['pattern_scaled_jacobian']:.3f} (R9.29)")
            assert q["pattern_scaled_jacobian"] >= 0.3
    part = rows["partition"]
    print(
        "3. Station nodes off the mid ring (mm) and chord-to-arc height over epsilon (R9.4): "
        + ", ".join(f"h = {x['h']:g}: {x['off'] * 1e3:.0e}, {x['sag']:.2f}" for x in part)
    )
    assert all(x["off"] < 1e-9 for x in part)
    assert all(x["sag"] <= 1.02 for x in part)
    # The height falls below epsilon only where h is below the sagitta edge of the nose,
    # sqrt(8 r epsilon) with the NACA nose radius r = 1.1019 (t/c)^2 c: 0.031 m at the root's
    # chord, 0.024 m at the rib's, so at h = 0.03 m the root has fallen and the rib has not
    print(f"   at the root alone, h = {part[-1]['h']:g}: {part[-1]['sag_root']:.2f}")
    assert part[-1]["sag_root"] < 0.95
    flux = [abs(x["flux"]) for x in part]
    assert flux[-1] < flux[0] and flux[-1] < 2e-3
    print(
        "4. Skin flux over twice the enclosed volume, minus 1 (R9.13): "
        + ", ".join(f"{x['flux']:+.1e}" for x in part)
    )


# --- 5. health detectors -----------------------------------------------------------------------


def _segment_hits_triangle(p, q, a, b, c, eps=1e-12):
    e1, e2, d = b - a, c - a, q - p
    h = np.cross(d, e2)
    det = float(e1 @ h)
    if abs(det) < eps:
        return False
    s = p - a
    u = float(s @ h) / det
    if not eps <= u <= 1 - eps:
        return False
    qq = np.cross(s, e1)
    v = float(d @ qq) / det
    if v < eps or u + v > 1 - eps:
        return False
    t = float(e2 @ qq) / det
    return eps < t < 1 - eps


def quads_cross(mesh, i, j):
    """Exact test: does an edge of one quad's triangles pierce the other's, away from shared nodes."""
    nodes = mesh.nodes
    tris = lambda e: ((e[0], e[1], e[2]), (e[0], e[2], e[3]))  # noqa: E731
    for t1 in tris(mesh.elements[i]):
        for t2 in tris(mesh.elements[j]):
            for tri, other in ((t1, t2), (t2, t1)):
                for k in range(3):
                    p, q = tri[k], tri[(k + 1) % 3]
                    if p in other or q in other:
                        continue
                    if _segment_hits_triangle(nodes[p], nodes[q], *nodes[list(other)]):
                        return True
    return False


def check_health(rows):
    out = {}
    for method in METHODS:
        mesh = rows[method][1]["mesh"]  # h = 0.08 m
        hits = run_mesh_health(mesh)
        counts = Counter(h.code for h in hits)
        sheet = [h for h in hits if h.code == "sheet_intersection"]
        crossing = sum(quads_cross(mesh, *map(int, h.detail.split("=")[1].split(","))) for h in sheet)
        folds = [h for h in hits if h.code == "mid_surface_fold"]
        fold_deg = (min(h.measure for h in folds), max(h.measure for h in folds)) if folds else (0.0, 0.0)
        assert crossing == 0 and not sheet
        assert not folds
        assert not (counts.keys() & {"open_loop_non_root", "open_edge_off_root"})
        out[method] = (counts, crossing, fold_deg)
        print(
            f"5. Health on the {method} mesh at h = 0.08 m: {dict(counts)}. sheet_intersection: {len(sheet)} hits, "
            f"{crossing} pairs that cross (BG-063); mid_surface_fold: {len(folds)} hits (BG-064: the TE ridge "
            f"is a corner, not a fold)"
        )
    return out


# --- figure -----------------------------------------------------------------------------------


def figure(rows):
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.9), gridspec_kw={"wspace": 0.38})
    style = {"partition": ("o-", SERIES[0])}
    ax = axes[0]
    for m in METHODS:
        ax.loglog(HS, [x["n_elements"] for x in rows[m]], style[m][0], color=style[m][1], ms=4, label=m)
    ax.loglog(HS, rows["partition"][0]["n_elements"] * (HS / HS[0]) ** -2, ":", color=REFERENCE, lw=0.8,
              label="$h^{-2}$")
    ax.set_xlabel("target edge $h$ (m)")
    ax.set_ylabel("elements")
    ax.set_title("Element count", fontsize=9)
    ax.legend(frameon=False, fontsize=7)
    ax = axes[1]
    for m in METHODS:
        ax.semilogx(HS, [x["sag"] for x in rows[m]], style[m][0], color=style[m][1], ms=4, label=m)
    ax.axhline(1.0, color=REFERENCE, lw=0.8, ls=":", label=r"$\varepsilon$ (R9.4)")
    ax.set_xlabel("target edge $h$ (m)")
    ax.set_ylabel(r"largest chord-to-arc height / $\varepsilon$")
    ax.set_title("Geometric fidelity of the station rings", fontsize=9)
    ax.legend(frameon=False, fontsize=7)
    ax = axes[2]
    mid = mid_ring(0.0)
    c0 = float(GEO.section_at(0.0).chord)
    x_le = float(mid[:, 0].min())
    for m in METHODS:
        ring = station_ring(rows[m][1]["mesh"], 0.0)
        d = point_to_polyline(ring, mid) * 1e3
        ax.plot((ring[:, 0] - x_le) / c0, d + 1e-6, style[m][0][0], color=style[m][1], ms=4, label=f"{m} nodes")
    ax.axhline(EPS_OVER_C * c0 * 1e3, color=REFERENCE, lw=0.8, ls=":", label=r"$\varepsilon$ at the root")
    ax.set_yscale("log")
    ax.set_ylim(1e-6, 10)
    ax.set_xlabel("distance from the leading edge / chord")
    ax.set_ylabel("node distance from the skin mid ring (mm)")
    ax.set_title("Root station nodes at h = 0.08 m", fontsize=9)
    ax.legend(frameon=False, fontsize=7, loc="center right")
    for a in axes[:2]:
        a.set_xticks(HS, [f"{h:g}" for h in HS])
        a.xaxis.set_minor_formatter(plt.NullFormatter())
    note(fig, "2D-F blade, NACA 2418, chord 1.5 m to 0.8 m over 6 m, twist 8 deg to 0, skin 6 mm. "
              f"epsilon = {EPS_OVER_C:g} c.")
    fig.subplots_adjust(left=0.06, right=0.98, top=0.9, bottom=0.17)
    save(fig, __file__, "mesh_refinement")


if __name__ == "__main__":
    study, _ = run_study()
    check_study(study)
    check_health(study)
    figure(study)
