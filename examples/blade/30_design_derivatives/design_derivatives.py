"""Design derivatives and uncertainty of the blade field and its mesh (decision 0045, R13, R9.22, R9.25).

The blade of blade/28, with linear span laws. Checks:

1. the field's derivative of a jet integral, `field.derivative(p).jet(s)`, equals a
   central difference built independently from `with_parameter` and fields cut at the
   same stations (R13.3, R13.4);
2. with `richardson=True` every value carries an error estimate, which falls by four
   per halving of the step in the asymptotic range (R13.7): it does for the normal
   velocity of a wall and for Ixx, and does not for the jet area, whose derivative
   sits in the vertex-noise range that R13.6 describes;
3. `jet_covariance` is J Sigma J^T of those derivatives (decision 0045);
4. `node_position_jacobian` of the shell mesh is the first-order part of `morph_mesh`
   onto the changed blade: the residual is second order in the step (R9.22);
5. `shell_karhunen_loeve` keeps the modes that carry 95 % of a correlated field's
   variance on the skin (R9.25).

The blade uses linear span laws (`span_interp="linear"`), so the field is linear in the
station values and the Richardson estimates are in their asymptotic range. With the
default "auto" `with_parameter` keeps each law's kind over a step (BG-117, fixed).

    python examples/blade/30_design_derivatives/design_derivatives.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import RED, REFERENCE, SERIES, add_faces_3d, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import BladeField, parameter_value, probe, with_parameter  # noqa: E402
from implicit_geometry_kernel.mesh import (  # noqa: E402
    morph_mesh,
    node_position_jacobian,
    shell_karhunen_loeve,
    shell_mesh,
)

S = 1.37  # span position of the jet
PARAM = "chord[1]"  # the middle station's chord
MESH_PARAM = "twist[1]"  # the middle station's twist, for the mesh
STEPS = (0.4, 0.2, 0.1)  # chord steps, m
TWIST_STEPS = (4.0, 2.0, 1.0)  # twist steps, deg


def blade() -> BladeGeometry:
    stations = [
        Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
        Station(2.0, 1.0, Airfoil.naca4("4418"), twist=4.0, pitch_axis=0.3),
        Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                         pitch_axis=0.3, span_interp="linear")


def independent_difference(geo, field, name: str, h: float) -> dict[str, float]:
    """Central difference of the jet's area and Ixx from blades rebuilt at p +- h, cut at the field's stations."""
    p = parameter_value(geo, name)
    out = []
    for value in (p + h, p - h):
        other = BladeField(with_parameter(geo, name, value), zs=field.report.stations, refine=False)
        out.append(probe(other, S).integrals())
    return {"area": (out[0].area - out[1].area) / (2 * h), "ixx": (out[0].ixx - out[1].ixx) / (2 * h)}


def check_derivative(geo, field) -> None:
    print("1. field derivative against an independent central difference (R13.3, R13.4)")
    d = field.derivative(PARAM, step=STEPS[1]).jet(S)
    ref = independent_difference(geo, field, PARAM, STEPS[1])
    for key in ("area", "ixx"):
        print(f"   d{key}/d{PARAM}: field {d[key]:.6e}, independent {ref[key]:.6e}")
        assert abs(d[key] - ref[key]) <= 1e-9 * max(1.0, abs(ref[key]))


def check_richardson(field) -> dict[str, list[float]]:
    print("2. Richardson error estimates: in the asymptotic range they fall by four per halving (R13.7)")
    t = np.linspace(0.1, 0.9, 7)
    vn, ixx, area = [], [], []
    for h in TWIST_STEPS:
        d = field.derivative("twist[1]", step=h, richardson=True)
        vn.append(float(d.normal_velocity("spar_cap_suction_surface", t, 1.7)[1].max()))
    for h in STEPS:
        err = field.derivative(PARAM, step=h, richardson=True).jet(S)["error"]
        ixx.append(float(err["ixx"]))
        area.append(float(err["area"]))
    series = {"V_n of the suction cap, twist[1]": [list(TWIST_STEPS), vn],
              f"Ixx of the jet, {PARAM}": [list(STEPS), ixx],
              f"area of the jet, {PARAM}": [list(STEPS), area]}
    for label, (_, est) in series.items():
        ratios = [a / b for a, b in zip(est, est[1:])]
        print(f"   {label}: estimates " + ", ".join(f"{e:.1e}" for e in est)
              + "; ratios per halving " + ", ".join(f"{r:.2f}" for r in ratios))
    for label in list(series)[:2]:
        h, est = series[label]
        assert all(3.5 < a / b < 4.5 for a, b in zip(est, est[1:])), label
    h, est = series[f"area of the jet, {PARAM}"]
    print("   the area's estimates do not fall by four: its derivative is in the noise range of the "
          "polyline vertices (R13, Section 3.6), so read it with its estimate or take the Hadamard derivative of R7")
    assert not all(3.5 < a / b < 4.5 for a, b in zip(est, est[1:]))
    return series


def check_covariance(field) -> None:
    print("3. jet covariance is J Sigma J^T (decision 0045)")
    names, var = [PARAM, "skin_thickness"], np.array([0.01 ** 2, 0.0002 ** 2])
    jets = [field.derivative(n).jet(S) for n in names]
    J = np.array([[_quantity(j, k) for j in jets] for k in field.JET_QUANTITIES])
    C = field.jet_covariance(S, names, var)
    ref = J @ np.diag(var) @ J.T
    rel = np.abs(C - ref).max() / np.abs(ref).max()
    print(f"   sigma(area) {np.sqrt(C[0, 0]):.2e} m^2, sigma(Ixx) {np.sqrt(C[3, 3]):.2e} m^4; "
          f"largest relative difference to J Sigma J^T {rel:.1e}")
    assert rel < 1e-9


def _quantity(jet: dict, key: str) -> float:
    """One of `BladeField.JET_QUANTITIES` read from a jet derivative."""
    if key.startswith("centroid_"):
        return float(jet["centroid"][0 if key.endswith("x") else 1])
    return float(jet[key])


def check_mesh(geo):
    print("4. node Jacobian against the morphed mesh (R9.22)")
    mesh = shell_mesh(geo, h=0.08)
    X = np.asarray(mesh.nodes, float)
    dX = node_position_jacobian(mesh, geo, [MESH_PARAM]).column(MESH_PARAM)
    p = parameter_value(geo, MESH_PARAM)
    res = []
    for h in (2.0, 1.0):
        moved = morph_mesh(mesh, geo, with_parameter(geo, MESH_PARAM, p + h))
        res.append(np.abs(moved - X - h * dX).max())
        print(f"   h = {h:3.1f} deg  largest |morph - (X + h dX/dp)| {1e3 * res[-1]:.3f} mm")
    order = np.log2(res[0] / res[1])
    print(f"   observed order {order:.2f}")
    assert 1.8 < order < 2.2
    print("5. Karhunen-Loeve modes of a 1 mm field, correlation length 0.5 m, on the skin (R9.25)")
    kl = shell_karhunen_loeve(mesh, sigma=0.001, length=0.5)
    print(f"   {kl.modes.shape[1]} modes keep {100 * kl.variance_fraction:.1f} % of the variance")
    assert kl.variance_fraction >= 0.95
    return mesh, dX, kl


def figure(rows: dict, mesh, dX, kl) -> None:
    fig = plt.figure(figsize=(14.0, 8.4))
    grid = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.05], hspace=0.3, wspace=0.05, left=0.05, right=0.97)
    ax0 = fig.add_subplot(grid[0, 0])
    ax1 = fig.add_subplot(grid[0, 1:], projection="3d")
    ax2 = fig.add_subplot(grid[1, 0])
    ax3 = fig.add_subplot(grid[1, 1:], projection="3d")

    for colour, marker, (label, (h, est)) in zip(SERIES, "osD", rows.items()):
        h = np.asarray(h) / np.asarray(h)[0]
        ax0.loglog(h, est, color=colour, marker=marker, label=label)
    hh = np.array([0.25, 1.0])
    first = next(iter(rows.values()))[1][0]
    ax0.loglog(hh, first * hh ** 2, color=REFERENCE, ls="--", lw=0.8, label="slope 2 (R13.7)")
    ax0.set(xlabel="step / largest step", ylabel="error estimate $\\hat e_h$",
            title="(a) Richardson estimates over the step")
    ax0.legend(fontsize=7)

    nodes = np.asarray(mesh.nodes, float)
    speed = np.linalg.norm(dX, axis=1)
    faces, value = [], []
    for element, name in zip(mesh.elements, mesh.name):
        if "suction" in str(name):
            continue
        faces.append(nodes[list(element)][:, [2, 0, 1]])
        value.append(speed[list(element)].mean())
    coll = add_faces_3d(ax1, faces, cmap="viridis", linewidths=0.0)
    coll.set_array(np.asarray(value))
    fig.colorbar(coll, ax=ax1, shrink=0.6, pad=0.1, label=f"|dX/d{MESH_PARAM}| [m/deg]")
    _view(ax1)
    ax1.set_title(f"(b) node velocity of the shell mesh in {MESH_PARAM} (suction skin hidden)")

    ax2.bar(np.arange(1, kl.eigenvalues.size + 1), kl.eigenvalues / kl.total_variance, color=SERIES[0])
    ax2.plot(np.arange(1, kl.eigenvalues.size + 1), np.cumsum(kl.eigenvalues) / kl.total_variance,
             color=RED, marker=".", label="cumulative")
    ax2.axhline(0.95, color=REFERENCE, ls="--", lw=0.7)
    ax2.set(xlabel="mode", ylabel="share of the variance", title="(c) Karhunen-Loeve modes, 1 mm, l = 0.5 m")
    ax2.legend(fontsize=8)

    mode = np.asarray(kl.modes[:, 0], float)
    pts = np.asarray(kl.points, float)
    sc = ax3.scatter(pts[:, 2], pts[:, 0], pts[:, 1], c=mode, cmap="coolwarm", s=2, lw=0)
    fig.colorbar(sc, ax=ax3, shrink=0.6, pad=0.1, label="mode 1")
    _view(ax3)
    ax3.set_title("(d) the first mode on the skin")
    fig.subplots_adjust(bottom=0.08)
    note(fig, "Derivatives are central differences of the blade rebuilt at p +- h and cut at the field's own stations, "
              "so the topology is frozen; Richardson adds p +- 2h and an error estimate.")
    save(fig, __file__, "design_derivatives")


def _view(ax) -> None:
    ax.set_box_aspect((3.0, 1.0, 0.45), zoom=1.8)
    ax.view_init(elev=22, azim=-58)
    ax.set(xlabel="z [m]", ylabel="x [m]", zlabel="y [m]")
    ax.locator_params(axis="y", nbins=3)
    ax.locator_params(axis="z", nbins=2)


def main():
    geo = blade()
    field = BladeField(geo)
    check_derivative(geo, field)
    rows = check_richardson(field)
    check_covariance(field)
    mesh, dX, kl = check_mesh(geo)
    figure(rows, mesh, dX, kl)


if __name__ == "__main__":
    main()
