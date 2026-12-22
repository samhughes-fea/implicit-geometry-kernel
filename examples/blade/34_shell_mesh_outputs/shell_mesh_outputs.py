"""What a shell mesh hands downstream: curved elements, node records, frames, files, tolerances (R9).

A two-station blade, NACA 0024 to 2412 over 4 m. Checks:

1. `quadratic_shell_mesh`: each mid-side node of a skin edge lies on the skin's
   patch; the straight edge's midpoint is off it by the sagitta, which the mesher
   holds under the chordal tolerance, 0.0015 of the local chord, whatever h, by
   refining where the skin curves (R9.20; decision 0021, plan G20);
2. `node_records`: every node's frame (NaN inside ribs and the tip, which have none)
   is orthonormal and right-handed, and its third axis is the patch normal (plan CR8);
3. `reference_frames`: on the suction cap e1 is the span axis projected onto the
   surface, a unit vector in the tangent plane (decision 0026);
4. `write_vtu` / `read_vtu_arrays`: cell data and the provenance comment come back
   unchanged;
5. `node_position_covariance`: for one input with standard deviation sigma, each
   node's standard deviation is sigma |dX/dp| (R9.22).

    python examples/blade/34_shell_mesh_outputs/shell_mesh_outputs.py
"""

import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from _shared.plotting import NAVY, REFERENCE, SERIES, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import PartitionPatch  # noqa: E402
from implicit_geometry_kernel.blade.topology.sizing import EPS_OVER_C  # noqa: E402  # internal: R9.4 check of the chordal tolerance
from implicit_geometry_kernel.mesh import (  # noqa: E402
    element_curvature,
    node_position_covariance,
    node_position_jacobian,
    node_records,
    quadratic_shell_mesh,
    read_vtu_arrays,
    reference_frames,
    shell_mesh,
    write_vtu,
)

SKIN = "skin_suction_surface:leading_edge"
CAP = "spar_cap_suction_surface"
SIZES = (0.16, 0.08)
SIGMA = 0.005  # standard deviation of chord[1], m


def blade() -> BladeGeometry:
    stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
                Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                         pitch_axis=0.3, span_interp="linear")


def skin_edges(mesh, q):
    """Mid-edge rows of ``q`` whose two ends are on the leading-edge suction skin."""
    on = np.zeros(len(mesh.nodes), bool)
    for element, part in zip(mesh.elements, mesh.partition):
        if part == SKIN:
            on[list(element)] = True
    edges = np.asarray(q.mid_edge)
    return np.flatnonzero(on[edges[:, 0]] & on[edges[:, 1]])


def check_quadratic(geo):
    print("1. curved elements: mid-side nodes on the patch, straight edges off it by the sagitta")
    rows, keep = [], None
    for h in SIZES:
        mesh = shell_mesh(geo, h=h)
        q = quadratic_shell_mesh(mesh, geo)
        patch = PartitionPatch(geo, SKIN, np.asarray(mesh.stations, float))  # the patch the mesh was made on
        rows_k = skin_edges(mesh, q)
        mids = np.asarray(q.nodes)[mesh.nodes.shape[0] + rows_k] if len(q.nodes) == len(mesh.nodes) + len(q.mid_edge) \
            else None
        assert mids is not None
        X = np.asarray(mesh.nodes, float)
        edges = np.asarray(q.mid_edge)[rows_k]
        straight = 0.5 * (X[edges[:, 0]] + X[edges[:, 1]])
        d_mid = np.array([abs(patch.distance(p, z0=float(p[2])).phi) for p in mids])
        d_lin = np.array([abs(patch.distance(p, z0=float(p[2])).phi) for p in straight])
        # The tolerance is a fraction of the chord at the edge's own station (R9.4): each
        # station has its own column count, so each is held to its own tolerance.
        eps = EPS_OVER_C * np.array([float(geo.section_at(float(z)).chord) for z in straight[:, 2]])
        d_lin = d_lin / eps
        rows.append((h, d_lin, float(d_mid.max())))
        print(f"   h = {h:4.2f} m: {len(rows_k)} skin edges; straight midpoints off the patch by up to "
              f"{d_lin.max():.3f} of the chordal tolerance, mid-side nodes by {d_mid.max():.1e} m")
        assert d_mid.max() < 1e-6 and d_lin.max() <= 1.0
        if keep is None:
            keep = (mesh, q, patch)
    return rows, keep


def check_records(geo, mesh, patch):
    print("2. node records: orthonormal frames whose third axis is the patch normal")
    rec = node_records(mesh, geo)
    F_all = np.asarray(rec.frame, float)
    has = np.isfinite(F_all).all(axis=(1, 2))
    F = F_all[has]
    ortho = np.abs(np.einsum("nij,nkj->nik", F, F) - np.eye(3)).max()
    hand = np.abs(np.linalg.det(F) - 1.0).max()
    X = np.asarray(mesh.nodes, float)
    idx = [i for i, p in enumerate(rec.partition) if p == SKIN][:: 7]
    worst = 0.0
    for i in idx:
        d = patch.distance(X[i], z0=float(X[i, 2]))
        n = np.asarray(d.gradient, float)
        worst = max(worst, 1.0 - abs(float(n @ F_all[i, 2]) / np.linalg.norm(n)))
    print(f"   {len(F)} of {len(F_all)} nodes have a frame (rib and tip interiors have none, NaN): |F F^T - I| {ortho:.1e}, |det F - 1| {hand:.1e}; on the skin, "
          f"1 - |e3 . n| up to {worst:.1e} over {len(idx)} nodes")
    assert ortho < 1e-12 and hand < 1e-12 and worst < 1e-6
    return rec


def check_frames(geo, mesh):
    print("3. reference frames on the suction cap (decision 0026)")
    fr = reference_frames(mesh, geo, partition=CAP)
    F = np.asarray(fr.frame, float)
    e1, e3 = F[:, 0], F[:, 2]
    z = np.array([0.0, 0.0, 1.0])
    proj = z - (e3 @ z)[:, None] * e3
    proj /= np.linalg.norm(proj, axis=1)[:, None]
    err = max(np.abs(np.linalg.norm(e1, axis=1) - 1).max(), np.abs(np.einsum("ij,ij->i", e1, e3)).max(),
              np.abs(e1 - proj).max())
    print(f"   {len(F)} nodes, {int(np.sum(fr.fallback))} on the fallback; |e1 - P z / |P z||, |e1 . e3|, "
          f"| |e1| - 1 | up to {err:.1e}")
    assert err < 1e-12
    return fr


def check_vtu(geo, mesh, out: Path):
    print("4. VTU round trip")
    curv = element_curvature(mesh, geo)
    cells = {"mean_curvature": 0.5 * (np.asarray(curv["k1"], float) + np.asarray(curv["k2"], float))}
    write_vtu(mesh, out / "mesh.vtu", cell_data=cells)
    back = read_vtu_arrays(out / "mesh.vtu")
    same = all(np.array_equal(back[k], v) for k, v in cells.items())
    same = same and np.array_equal(back["thickness"], np.asarray(mesh.thickness, float))
    meta = back.get("_meta", {})
    print(f"   arrays read back {sorted(k for k in back if not k.startswith('_'))[:6]}...; cell data equal: {same}; "
          f"comment carries a provenance record: {'provenance' in meta}")
    assert same and "provenance" in meta
    return curv


def check_covariance(geo, mesh):
    print("5. node standard deviations from a tolerance on chord[1] (R9.22)")
    cov = node_position_covariance(mesh, geo, ["chord[1]"], np.array([[SIGMA ** 2]]))
    J = np.asarray(node_position_jacobian(mesh, geo, ["chord[1]"]).column("chord[1]"), float)
    sd = cov.radial_std()
    want = SIGMA * np.linalg.norm(J, axis=1)
    err = np.abs(sd - want).max()
    print(f"   sigma = {1e3 * SIGMA:.0f} mm: node standard deviations up to {1e3 * sd.max():.2f} mm; "
          f"|sd - sigma |dX/dp|| {err:.1e} m")
    assert err < 1e-12
    return sd


def figure(rows, mesh, q, rec, sd) -> None:
    fig = plt.figure(figsize=(14.0, 8.4))
    grid = fig.add_gridspec(2, 2, hspace=0.3, wspace=0.12)
    ax0 = fig.add_subplot(grid[0, 0])
    ax1 = fig.add_subplot(grid[0, 1])
    ax2 = fig.add_subplot(grid[1, 0])
    ax3 = fig.add_subplot(grid[1, 1])

    bins = np.linspace(0.0, 1.05, 22)
    for colour, (h, d_lin, d_mid) in zip((NAVY, SERIES[1]), rows):
        ax0.hist(d_lin, bins=bins, histtype="step", lw=1.4, color=colour,
                 label=f"straight edges, h = {h} m (mid-side nodes: {d_mid:.0e} m)")
    ax0.axvline(1.0, color=REFERENCE, ls="--", lw=0.8, label="chordal tolerance (R9.20)")
    ax0.set(xlabel="edge midpoint's distance from the skin patch over the chordal tolerance", ylabel="skin edges",
            title="(a) straight edges stay within the tolerance; curved ones sit on the surface")
    ax0.legend(fontsize=8)

    X = np.asarray(mesh.nodes, float)

    def faces(values, ax, label, cmap, clip=False):
        # plan view of the suction skin: spanwise z against chordwise x
        fs, vs = [], []
        for element, part in zip(mesh.elements, mesh.partition):
            if "suction" not in part:
                continue
            fs.append(X[list(element)][:, [2, 0]])
            vs.append(np.mean(values[list(element)]))
        vs = np.asarray(vs)
        coll = PolyCollection(fs, cmap=cmap, linewidths=0.0)
        coll.set_array(vs)
        if clip:
            coll.set_norm(LogNorm(*np.nanpercentile(vs, [1.0, 99.0])))
        ax.add_collection(coll)
        ax.autoscale_view()
        fig.colorbar(coll, ax=ax, shrink=0.85, pad=0.02, label=label, extend="both" if clip else "neither")
        ax.set(xlabel="z [m]", ylabel="x [m]")

    offset = np.zeros(len(X))
    edges = np.asarray(q.mid_edge)
    np.maximum.at(offset, edges[:, 0], np.asarray(q.mid_offset))
    np.maximum.at(offset, edges[:, 1], np.asarray(q.mid_offset))
    faces(1e3 * offset, ax1, "mid-side node offset from the chord [mm]", "viridis")
    ax1.set_title(f"(b) mid-side offset of the curved mesh, h = {SIZES[0]} m (suction side)")
    faces(np.abs(np.asarray(rec.mean, float)), ax2, "|mean curvature| [1/m], log scale", "viridis", clip=True)
    ax2.set_title("(c) node records: |mean curvature| (suction side), nose to trailing edge")
    faces(1e3 * sd, ax3, "standard deviation [mm]", "magma")
    ax3.set_title(f"(d) node scatter (suction side) from sigma(chord[1]) = {1e3 * SIGMA:.0f} mm")
    fig.subplots_adjust(bottom=0.08, left=0.06, right=0.97)
    note(fig, "Every field here is what a downstream solver reads: curved geometry, per-node frames and curvature, "
              "VTU arrays and first-order node uncertainty.")
    save(fig, __file__, "shell_mesh_outputs")


def main():
    geo = blade()
    rows, (mesh, q, patch) = check_quadratic(geo)
    rec = check_records(geo, mesh, patch)
    check_frames(geo, mesh)
    out = Path(tempfile.mkdtemp(prefix="igk_example_"))
    try:
        check_vtu(geo, mesh, out)
    finally:
        shutil.rmtree(out, ignore_errors=True)
    sd = check_covariance(geo, mesh)
    figure(rows, mesh, q, rec, sd)


if __name__ == "__main__":
    main()
