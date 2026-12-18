"""Rotations, screws, span rates and typed tensors (R12, decisions 0025 and 0035, plan CR14).

A one-metre NACA 0018 blade twisting by -3 deg/m, built three ways: on an axis bent by
(0.03 z^2, 0.04 z^2), on a straight axis, and straight with a 10 %/m taper. Checks:

1. `so3_log` inverts `so3_exp` for random rotations away from a half turn (R12.1-R12.3);
   near pi it loses accuracy as 1/(pi - theta)^2 (CF-006, reported, not asserted);
2. on the bent axis, `interpolate_frames` between frames dz either side of z = 2 m
   gives the frame at 2 m, and `screw_between` gives its Darboux vector, both with an
   error falling as dz^2 (R12.4, R12.7);
3. the Darboux vector, typed by `typed_field`, is a pseudo-vector in D that maps to
   sum kappa_i d_i in xyz; on the straight axis it is the twist rate, 3 deg/m about d3;
4. `SectionJet.rates`: the screw read in the section frame is the jet's kappa; on the
   twisting prism the skins move rigidly (their shape rate's normal part is under 1 %
   of the fastest point's speed) and the webs roll against the section; the taper
   adds a real shape rate (R12.6, R12.8);
5. the jet's second moments as a `TypedTensors` in B map to the station frame S as the
   named transform does, keep their principal values, and a Voigt column reads back.

    python examples/frames/03_rotations_and_typed_tensors/rotations_and_typed_tensors.py
"""

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import NAVY, RED, REFERENCE, SERIES, TEAL, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import BladeField, probe, reference_axis  # noqa: E402
from implicit_geometry_kernel.frames import (  # noqa: E402
    CoordinateFrameTransforms,
    FrameAtlas,
    TypedTensors,
    interpolate_frames,
    screw_between,
    so3_exp,
    so3_log,
    typed_field,
)

RATE = -3.0  # twist rate, deg/m
S_PROBE = 2.3
STEPS = (0.2, 0.1, 0.05)


def blade(offset=lambda z: (0.0, 0.0), chord=lambda z: 1.0) -> BladeGeometry:
    zs = np.linspace(0.0, 4.0, 21)
    stations = [Station(float(z), chord(z), Airfoil.naca4("0018"), twist=20.0 + RATE * float(z), pitch_axis=0.3,
                        offset=tuple(offset(z))) for z in zs]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3, span_interp="pchip", trailing_edge="pinch")


def bent(z):
    return (0.03 * z * z, 0.04 * z * z)


def check_so3() -> list[tuple[float, float]]:
    print("1. so3_log inverts so3_exp (R12.1-R12.3)")
    rng = np.random.default_rng(7)

    def round_trip(angle: float, n: int = 200) -> float:
        worst = 0.0
        for _ in range(n):
            axis = rng.normal(size=3)
            R = so3_exp(axis / np.linalg.norm(axis) * angle)
            worst = max(worst, float(np.abs(so3_exp(so3_log(R)) - R).max()))
        return worst

    away = max(round_trip(a, 20) for a in np.r_[1e-9, 1e-5, np.linspace(0.1, math.pi - 0.1, 30)])
    print(f"   angles 1e-9 to pi - 0.1: largest |exp(log R) - R| {away:.1e}")
    assert away < 1e-12
    rows = [(d, round_trip(math.pi - d)) for d in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7)]
    print("   near a half turn (CF-006, reported): " + ", ".join(f"pi - {d:.0e}: {e:.0e}" for d, e in rows))
    return rows


def check_interpolation(axis) -> list[tuple[float, float, float]]:
    print("2. geodesic frames and the screw against the axis frames (R12.4, R12.7)")
    rows = []
    for dz in STEPS:
        a = axis.frames([2.0 - dz, 2.0, 2.0 + dz])
        mid = interpolate_frames(a.frame[0], a.frame[2], 0.5)
        screw = screw_between(a.frame[0], a.point[0], a.frame[2], a.point[2], float(a.s[2] - a.s[0]))
        omega = a.kappa[1] @ a.frame[1]
        rows.append((dz, float(np.abs(mid - a.frame[1]).max()), float(np.abs(screw.omega - omega).max())))
        print(f"   dz = {dz:4.2f} m: |frame - geodesic midpoint| {rows[-1][1]:.1e}, "
              f"|screw omega - Darboux| {rows[-1][2]:.1e} 1/m")
    for col in (1, 2):
        orders = [math.log2(rows[i][col] / rows[i + 1][col]) for i in range(len(rows) - 1)]
        print(f"   observed orders {', '.join(f'{o:.2f}' for o in orders)}")
        assert all(1.8 < o < 2.2 for o in orders)
    return rows


def check_darboux(axis, straight_axis) -> None:
    print("3. the typed Darboux vector (decisions 0025, 0035)")
    fr = axis.frames([1.0, 2.0, 3.0])
    kappa = typed_field(fr, "kappa")
    xyz = np.einsum("ni,nij->nj", fr.kappa, fr.frame)
    err = np.abs(kappa.to("xyz").values - xyz).max()
    print(f"   kappa is a {kappa.kind} in {kappa.frame}, unit {kappa.unit}; |to('xyz') - sum k_i d_i| {err:.1e}")
    assert kappa.frame == "D" and kappa.kind == "pseudo" and err < 1e-12
    k = straight_axis.frames([1.0, 2.0, 3.0]).kappa
    want = abs(math.radians(RATE))
    print(f"   straight axis: kappa = ({k[1, 0]:.1e}, {k[1, 1]:.1e}, {k[1, 2]:.6f}) 1/m; twist rate {want:.6f} rad/m")
    assert np.abs(k[:, :2]).max() < 1e-12 and np.abs(np.abs(k[:, 2]) - want).max() < 1e-9


def check_rates(prism_field, taper_field):
    print("4. rigid and shape rates of the jet (R12.6, R12.8)")
    out = {}
    for label, field in (("prism", prism_field), ("taper", taper_field)):
        jet = probe(field, S_PROBE)
        rates = jet.rates()
        err = np.abs(rates.screw.in_frame(jet.placement.frame) - jet.placement.kappa).max()
        fastest = max(np.abs(r.normal).max() for r in rates.runs.values())
        skins, webs = [], []
        for name, run in jet.runs.items():
            nrm = np.column_stack([-run.tangent[:, 1], run.tangent[:, 0]])
            shape_n = float(np.abs(np.sum(rates.runs[name].shape * nrm, axis=1)).max())
            (skins if run.surface == "skin" else webs).append(shape_n / fastest)
        print(f"   {label}: |screw in frame - kappa| {err:.1e}; shape rate's normal part / fastest speed: "
              f"skins up to {max(skins):.1e}, webs up to {max(webs):.2f}")
        assert err < 1e-12
        out[label] = (jet, rates)
    jet, rates = out["prism"]
    fastest = max(np.abs(r.normal).max() for r in rates.runs.values())
    for name, run in jet.runs.items():
        nrm = np.column_stack([-run.tangent[:, 1], run.tangent[:, 0]])
        shape_n = np.abs(np.sum(rates.runs[name].shape * nrm, axis=1)).max()
        if run.surface == "skin":
            assert shape_n <= 0.01 * fastest, name
        else:
            assert shape_n > 0.1 * np.abs(rates.runs[name].normal).max(), name
    return out


def check_tensors(prism_field):
    print("5. second moments as a typed tensor, B to S (R1.19-R1.21)")
    jet = probe(prism_field, S_PROBE)
    q = jet.integrals()
    twist = 20.0 + RATE * float(jet.z)
    tb = TypedTensors(np.array([[q.iyy, q.ixy], [q.ixy, q.ixx]]), "B", FrameAtlas(twist=math.radians(twist)), unit="m^4")
    ts = tb.to("S")
    sxx, syy, sxy = CoordinateFrameTransforms().transform_second_moments_B_to_S(q.ixx, q.iyy, q.ixy, twist_deg=twist)
    named = np.abs(np.array([ts.values[1, 1], ts.values[0, 0], ts.values[0, 1]]) - [sxx, syy, sxy]).max()
    eig = np.abs(np.linalg.eigvalsh(tb.values) - np.linalg.eigvalsh(ts.values)).max()
    back = np.abs(ts.voigt(shear=2.0).tensor().values - ts.values).max()
    scale = abs(q.ixx)
    print(f"   twist {twist:.2f} deg: Ixx {q.ixx:.4e}, Iyy {q.iyy:.4e}, Ixy {q.ixy:.2e} m^4 in B; "
          f"S: Ixy {ts.values[0, 1]:.2e} m^4 (near-principal: the section is symmetric)")
    print(f"   relative differences: named transform {named / scale:.1e}, principal values {eig / scale:.1e}, "
          f"Voigt round trip {back / scale:.1e}")
    assert named < 1e-12 * scale and eig < 1e-12 * scale and back < 1e-15 * scale
    return jet, tb, ts, twist


def figure(axis, rows, rates_out, tensors, so3_rows) -> None:
    fig = plt.figure(figsize=(14.0, 8.6))
    grid = fig.add_gridspec(2, 2, hspace=0.3, wspace=0.24)
    ax0 = fig.add_subplot(grid[0, 0], projection="3d")
    ax1 = fig.add_subplot(grid[0, 1])
    ax2 = fig.add_subplot(grid[1, 0])
    ax3 = fig.add_subplot(grid[1, 1])

    zs = np.linspace(0.0, 4.0, 81)
    fr = axis.frames(zs)
    ax0.plot(fr.point[:, 2], fr.point[:, 0], fr.point[:, 1], color=REFERENCE, lw=1.0)
    for i in range(0, len(zs), 10):
        p = fr.point[i]
        for row, colour in zip(fr.frame[i], (NAVY, RED, TEAL)):
            d = 0.3 * row
            ax0.plot([p[2], p[2] + d[2]], [p[0], p[0] + d[0]], [p[1], p[1] + d[1]], color=colour, lw=1.4)
    for label, colour in (("$\\mathbf{d}_1$ (chord)", NAVY), ("$\\mathbf{d}_2$", RED), ("$\\mathbf{d}_3$ (axis)", TEAL)):
        ax0.plot([], [], color=colour, label=label)
    ax0.set_box_aspect((2.5, 1.0, 1.0), zoom=1.0)
    ax0.view_init(elev=20, azim=-60)
    ax0.set(xlabel="z [m]", ylabel="x [m]", zlabel="y [m]", title="(a) frames D along the bent, twisting axis")
    ax0.legend(fontsize=8, loc="upper left")

    dz, e_frame, e_screw = (np.array(c) for c in zip(*rows))
    ax1.loglog(dz, e_frame, "o-", color=NAVY, label="|frame - geodesic midpoint| (R12.4)")
    ax1.loglog(dz, e_screw, "s-", color=RED, label="|screw $\\omega$ - Darboux| [1/m] (R12.7)")
    ax1.loglog(dz, 0.5 * e_frame[0] * (dz / dz[0]) ** 2, color=REFERENCE, ls="--", lw=0.8, label="slope 2")
    ax1.set(xlabel="half interval dz [m]", ylabel="error", title="(b) both converge as dz$^2$")
    ax1.legend(fontsize=8, loc="lower right")
    inset = ax1.inset_axes([0.08, 0.58, 0.32, 0.32])
    d, e = (np.array(c) for c in zip(*so3_rows))
    inset.loglog(d, e, "o-", color=SERIES[4], ms=3)
    inset.axvline(1e-6, color=REFERENCE, ls=":", lw=0.7)
    inset.set_title("|exp(log R) - R| at $\\pi$ - d (CF-006)", fontsize=7)
    inset.tick_params(labelsize=6)

    for ax, label in ((ax2, "prism"),):
        jet, rates = rates_out[label]
        for name, run in jet.runs.items():
            P = np.asarray(run.points)
            colour = NAVY if run.surface == "skin" else TEAL
            ax.plot(P[:, 0], P[:, 1], color=colour, lw=0.8)
            nrm = np.column_stack([-run.tangent[:, 1], run.tangent[:, 0]])
            total = np.asarray(rates.runs[name].normal)[:, None] * nrm
            shape = np.sum(rates.runs[name].shape * nrm, axis=1)[:, None] * nrm
            k = slice(None, None, max(1, len(P) // 6))
            ax.quiver(P[k, 0], P[k, 1], total[k, 0], total[k, 1], color=SERIES[3], angles="xy", scale_units="xy",
                      scale=0.25, width=0.003)
            ax.quiver(P[k, 0], P[k, 1], shape[k, 0], shape[k, 1], color=RED, angles="xy", scale_units="xy",
                      scale=0.25, width=0.004)
    ax2.plot([], [], color=SERIES[3], label="normal rate (rigid twist)")
    ax2.plot([], [], color=RED, label="shape rate, normal part")
    ax2.set_aspect("equal")
    ax2.set_xlim(-0.4, 0.85)
    ax2.set(xlabel="x [m]", ylabel="y [m]", title=f"(c) the twisting prism at s = {S_PROBE} m: only the webs roll")
    ax2.legend(fontsize=8, loc="lower left")

    jet, tb, ts, twist = tensors
    labels = ["11", "22", "12", "principal 1", "principal 2"]
    vb = [tb.values[0, 0], tb.values[1, 1], tb.values[0, 1], *np.linalg.eigvalsh(tb.values)]
    vs = [ts.values[0, 0], ts.values[1, 1], ts.values[0, 1], *np.linalg.eigvalsh(ts.values)]
    x = np.arange(len(labels))
    ax3.bar(x - 0.2, 1e4 * np.array(vb), 0.4, color=NAVY, label="in B")
    ax3.bar(x + 0.2, 1e4 * np.array(vs), 0.4, color=RED, label=f"in S (twist {twist:.1f} deg)")
    ax3.axhline(0.0, color=REFERENCE, lw=0.6)
    ax3.set_xticks(x, labels)
    ax3.set(ylabel="second moment [10$^{-4}$ m$^4$]",
            title="(d) one tensor, two frames: components change, principal values do not")
    ax3.legend(fontsize=8)
    fig.subplots_adjust(bottom=0.08)
    note(fig, "Typed values carry their frame and kind; a map between frames needs only the atlas (twist and bases).")
    save(fig, __file__, "rotations_and_typed_tensors")


def main():
    so3_rows = check_so3()
    axis = reference_axis(blade(bent))
    rows = check_interpolation(axis)
    check_darboux(axis, reference_axis(blade()))
    prism, taper = BladeField(blade()), BladeField(blade(chord=lambda z: 1.0 - 0.1 * z))
    rates = check_rates(prism, taper)
    tensors = check_tensors(prism)
    figure(axis, rows, rates, tensors, so3_rows)


if __name__ == "__main__":
    main()
