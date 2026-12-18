"""Quadtree section properties converge to the shoelace values on a real section.

Draws Figure V2.1 of the V manual (docs/v/V2_integration_convergence.md) and checks:

1. on the nine walls of a 2D-F section the quadtree area and second moment converge to
   the hybrid (shoelace on wall polygons) values as the smallest leaf h falls, with an
   observed order near 2, (R7.13), (R7.14);
2. at the default leaf size the two backends agree to 2.5e-3 in area and 1e-2 in second moment;
3. with corner-only probes, a refine band narrower than a wall misses that wall's cells:
   the probe setting the default spec uses is the one that converges.

    python examples/integration/03_section_convergence/section_convergence.py
"""

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, resolve_system_type  # noqa: E402
from implicit_geometry_kernel.section import SectionGeometry, SectionOptions, SectionSpec
from implicit_geometry_kernel.section.spec import quadtree_spec_for_airfoil  # internal: V2: the quadtree spec a section uses by default

CHORD = 2.0
SKIN, CAP, WEB = 0.008, 0.03, 0.015
HS = np.array([0.008, 0.004, 0.002, 0.001, 0.0005])
GROUPS = {"skin": "skin_", "cap": "spar_cap_", "web": "shear_web_", "core": "sandwich_core_"}

AF = Airfoil.naca4("2418").to_sdf(chord=CHORD, spacing="uniform")
SPEC = SectionSpec.from_kwargs(
    resolve_system_type("2D-F-LC-0R"), AF, skin_thickness=SKIN, spar_cap_thickness=CAP,
    shear_web_thickness=WEB, twist_rad=0.0,
)


def properties(backend, qspec=None):
    opts = SectionOptions(outputs=("properties",), props_backend=backend, quadtree_spec=qspec)
    return SectionGeometry(SPEC, opts).execute().get_results().properties_map


def leaf_spec(h, probes="full", band=None):
    kw = {} if band is None else {"refine_band": band}
    spec = quadtree_spec_for_airfoil(AF, chord=CHORD, min_cell_size=h, max_depth=20, max_cells=5_000_000, **kw)
    spec.refine_probes = probes
    return spec


def errors(ref, got, key):
    return {lbl: abs(got[lbl][key] / ref[lbl][key] - 1.0) for lbl in ref}


def group_worst(err):
    return {g: max(v for lbl, v in err.items() if lbl.startswith(p)) for g, p in GROUPS.items()}


# --- 1-2. convergence on a 2D-F section ------------------------------------------------------


def check_convergence(ref):
    area, ixx, secs = [], [], []
    for h in HS:
        t0 = time.perf_counter()
        q = properties("quadtree", leaf_spec(h))
        secs.append(time.perf_counter() - t0)
        area.append(group_worst(errors(ref, q, "area")))
        ixx.append(group_worst(errors(ref, q, "Ixx")))
    slopes = {}
    for g in GROUPS:
        ea = np.array([a[g] for a in area])
        ei = np.array([a[g] for a in ixx])
        # the observed order over the three finest leaves, where every wall is resolved
        slopes[g] = (np.polyfit(np.log(HS[-3:]), np.log(ea[-3:]), 1)[0],
                     np.polyfit(np.log(HS[-3:]), np.log(ei[-3:]), 1)[0])
    finest = max(max(a.values()) for a in (area[-1], ixx[-1]))
    assert all(1.5 < s < 3.0 for pair in slopes.values() for s in pair), slopes
    assert finest < 2e-4
    print(
        "1. Quadtree against hybrid on the nine walls of 2D-F, NACA 2418, 2 m chord, skin 8 mm: "
        "worst relative error (area, Ixx) per leaf size: "
        + "; ".join(f"h = {h * 1e3:g} mm {max(a.values()):.1e}, {max(i.values()):.1e} ({s:.1f} s)"
                    for h, a, i, s in zip(HS, area, ixx, secs))
    )
    print("   observed order over the three finest leaves (area, Ixx): "
          + ", ".join(f"{g} {a:.2f}, {i:.2f}" for g, (a, i) in slopes.items()))
    return area, ixx, secs, slopes


def check_default(ref):
    q = properties("quadtree")
    e_area = max(errors(ref, q, "area").values())
    e_mom = max(max(errors(ref, q, k).values()) for k in ("Ixx", "Iyy"))
    assert e_area < 2.5e-3 and e_mom < 1e-2
    print(f"2. Default quadtree spec (leaf 0.0015 c = 3 mm) against hybrid: worst area {e_area:.1e}, "
          f"worst of Ixx and Iyy {e_mom:.1e}")
    return e_area, e_mom


# --- 3. probe setting ------------------------------------------------------------------------


def check_probes(ref):
    rows = []
    for h in (0.004, 0.002, 0.001):
        narrow = errors(ref, properties("quadtree", leaf_spec(h, "minimal", band=4 * h)), "area")
        full = errors(ref, properties("quadtree", leaf_spec(h, "full", band=4 * h)), "area")
        rows.append((h, group_worst(narrow)["skin"], group_worst(full)["skin"]))
    # corner-only probes with a band no wider than the 8 mm skin stall; full probes converge
    assert rows[-1][1] > 1e-3 and rows[-1][2] < 1e-4
    print(
        "3. Skin area error with a refine band of 4h: "
        + "; ".join(f"h = {h * 1e3:g} mm corner probes {a:.1e}, full probes {b:.1e}" for h, a, b in rows)
        + ". Corner probes stall once the band is no wider than the wall; the default band, 0.012 c, is 3 skins"
    )
    return rows


# --- figure ----------------------------------------------------------------------------------


def figure(area, ixx, secs, probes):
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.9), gridspec_kw={"wspace": 0.38})
    for ax, data, title in ((axes[0], area, "area"), (axes[1], ixx, "$I_{xx}$")):
        for k, g in enumerate(GROUPS):
            ax.loglog(HS * 1e3, [d[g] for d in data], "o-", ms=4, color=SERIES[k], label=g)
        ref = max(data[-3][g] for g in GROUPS)
        ax.loglog(HS[-3:] * 1e3, ref * (HS[-3:] / HS[-3]) ** 2, "--", color=REFERENCE, lw=0.8, label="slope 2")
        ax.set_xlabel("smallest leaf $h$ (mm)")
        ax.set_ylabel("worst relative error over the walls")
        ax.set_title(f"Quadtree {title} against shoelace, 2D-F", fontsize=9)
        ax.set_xticks(HS * 1e3, [f"{h * 1e3:g}" for h in HS])
        ax.xaxis.set_minor_formatter(plt.NullFormatter())
        ax.legend(frameon=False, fontsize=7)
    ax = axes[2]
    hp = np.array([r[0] for r in probes]) * 1e3
    ax.loglog(hp, [r[1] for r in probes], "s-", color=SERIES[1], ms=4, label="corner probes, band 4h")
    ax.loglog(hp, [r[2] for r in probes], "o-", color=SERIES[0], ms=4, label="full probes, band 4h")
    ax.set_xlabel("smallest leaf $h$ (mm)")
    ax.set_ylabel("skin area relative error")
    ax.set_title("A band narrower than the wall misses it", fontsize=9)
    ax.set_xticks(hp, [f"{h:g}" for h in hp])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.legend(frameon=False, fontsize=7)
    note(fig, f"NACA 2418, 2 m chord, skin {SKIN * 1e3:g} mm, caps {CAP * 1e3:g} mm, webs {WEB * 1e3:g} mm. "
              f"Run time at h = {HS[-1] * 1e3:g} mm: {secs[-1]:.1f} s.")
    fig.subplots_adjust(left=0.06, right=0.98, top=0.9, bottom=0.17)
    save(fig, __file__, "section_convergence")


if __name__ == "__main__":
    reference = properties("hybrid")
    a, i, s, _ = check_convergence(reference)
    check_default(reference)
    p = check_probes(reference)
    figure(a, i, s, p)
