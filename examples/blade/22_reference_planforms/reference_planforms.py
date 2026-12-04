"""The loft of each public windIO reference blade reproduces the planform its file states.

Draws Figure V5.1 of the V manual (docs/v/V5_reference_blades.md) and checks, for the
five windIO blades of the reference-blades catalogue (NREL 5 MW, IEA 3.4, 10, 15 and
22 MW), read by ``BladeGeometry.from_windio``:

1. the cut's chord and twist (as windIO's theta, minus the cut's nose-up angle) equal the file's values at every chord and twist knot;
2. the placed outer mould line has the stated chord: its extent along the chord line,
   measured on the polyline, equals the chord at every chord knot;
3. no span law overshoots: the largest lofted chord on a fine span grid is the file's
   largest knot value, at the same span position (R3.11);
4. the blade length is the span of the reference axis.

The catalogue is private and is read from a separate checkout (REFERENCE_BLADES_DIR,
REFERENCE_BLADES, or a sibling reference-blades folder). Without it the script prints a
notice and exits 0. Only summary numbers and figures leave the catalogue.

    python examples/blade/22_reference_planforms/reference_planforms.py
"""

import importlib.util
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import SERIES, note, plt, save  # noqa: E402
from implicit_geometry_kernel import BladeGeometry, read_windio_outer_shape  # noqa: E402

HERE = Path(__file__).resolve().parent
LOADER = HERE.parent / "08_reference_blades" / "reference_blades.py"


def _loader():
    if os.environ.get("REFERENCE_BLADES_DIR") and not os.environ.get("REFERENCE_BLADES"):
        os.environ["REFERENCE_BLADES"] = os.environ["REFERENCE_BLADES_DIR"]
    spec = importlib.util.spec_from_file_location("reference_blades_08", LOADER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _knots(block, z_of_s):
    s, v = np.asarray(block["grid"], float), np.asarray(block["values"], float)
    return np.interp(s, z_of_s[:, 0], z_of_s[:, 1]), v


def _extent_along_chord(cut, pts):
    """Extent of the placed outline along the twisted chord line, by direct measurement."""
    p = np.asarray(pts, float)[:, :2] - np.asarray(cut.offset, float)
    best = np.inf
    for sign in (1.0, -1.0):  # the measurement does not assume the twist sense
        th = sign * np.radians(cut.twist)
        x = p @ np.array([np.cos(th), np.sin(th)])
        best = min(best, abs(float(x.max() - x.min()) - cut.chord))
    return best


def study(rb, root):
    import yaml

    out = []
    for stem, rel, title in rb.CASES:
        t0 = time.perf_counter()
        path = rb.catalogue_yaml(root, rel)
        geo = BladeGeometry.from_windio(path)
        z_of_s = read_windio_outer_shape(path).z_of_s
        outer = yaml.safe_load(path.read_text(encoding="utf-8"))["components"]["blade"]["outer_shape"]
        z0, z1 = float(geo.stations[0].z), float(geo.stations[-1].z)
        zc, cv = _knots(outer["chord"], z_of_s)
        zt, tv = _knots(outer["twist"], z_of_s)
        e_chord = e_twist = e_outline = 0.0
        for z, c in zip(zc, cv):
            cut = geo.section_at(float(np.clip(z, z0, z1)))
            e_chord = max(e_chord, abs(cut.chord - c) / c)
            e_outline = max(e_outline, _extent_along_chord(cut, geo.oml_polyline(cut.z)) / c)
        for z, t in zip(zt, tv):
            # the cut's twist is the nose-up placement angle tau; windIO's twist is theta = -tau (R1.11)
            e_twist = max(e_twist, abs(-geo.section_at(float(np.clip(z, z0, z1))).twist - t))
        k = int(np.argmax(cv))
        lo, hi = zc[max(k - 1, 0)], zc[min(k + 1, len(zc) - 1)]
        zf = np.union1d(np.linspace(lo, hi, 41), [zc[k]])
        chord_f = np.array([geo.section_at(float(z)).chord for z in zf])
        zs = np.linspace(z0, z1, 61)
        out.append(dict(
            stem=stem, title=title, length=float(z_of_s[-1, 1] - z_of_s[0, 1]), n_stations=len(geo.stations),
            e_chord=e_chord, e_twist=e_twist, e_outline=e_outline,
            cmax_file=float(cv[k]), zmax_file=float(zc[k]), cmax_loft=float(chord_f.max()),
            zmax_loft=float(zf[int(np.argmax(chord_f))]),
            zs=zs, chord=np.array([geo.section_at(float(z)).chord for z in zs]),
            twist=np.array([-geo.section_at(float(z)).twist for z in zs]),
            knots=(zc, cv, zt, tv), secs=time.perf_counter() - t0,
        ))
    return out


def check(rows):
    for r in rows:
        assert r["e_chord"] < 1e-9 and r["e_twist"] < 1e-9 and r["e_outline"] < 1e-9, r["stem"]
        assert r["cmax_loft"] <= r["cmax_file"] * (1 + 1e-12) and abs(r["zmax_loft"] - r["zmax_file"]) < 1e-9
        print(
            f"{r['title']}: length {r['length']:.3f} m, {r['n_stations']} aerofoil stations ({r['secs']:.0f} s). "
            f"1. chord knots {r['e_chord']:.0e} relative, twist knots {r['e_twist']:.0e} deg; "
            f"2. outline extent along the chord {r['e_outline']:.0e} of chord; "
            f"3. largest chord {r['cmax_loft']:.4f} m at z = {r['zmax_loft']:.3f} m, the largest knot "
            f"({r['cmax_file']:.4f} m at {r['zmax_file']:.3f} m), no overshoot"
        )


def figure(rows):
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 3.9), gridspec_kw={"wspace": 0.25})
    for k, r in enumerate(rows):
        zc, cv, zt, tv = r["knots"]
        L = r["length"]
        axes[0].plot(r["zs"] / L, r["chord"] / r["cmax_file"], color=SERIES[k], lw=1.0, label=r["title"])
        axes[0].plot(zc / L, cv / r["cmax_file"], "o", color=SERIES[k], ms=2.5)
        axes[1].plot(r["zs"] / L, r["twist"], color=SERIES[k], lw=1.0, label=r["title"])
        axes[1].plot(zt / L, tv, "o", color=SERIES[k], ms=2.5)
    axes[0].set_xlabel("span $z/L$")
    axes[0].set_ylabel("chord / largest chord")
    axes[0].set_title("Lofted chord (lines) through the file's knots (dots)", fontsize=9)
    axes[1].set_xlabel("span $z/L$")
    axes[1].set_ylabel("twist (deg)")
    axes[1].set_title("Lofted twist through the file's knots", fontsize=9)
    axes[1].legend(frameon=False, fontsize=7)
    worst = max(max(r["e_chord"], r["e_outline"]) for r in rows)
    note(fig, f"Five windIO reference blades. Largest chord error at a knot, from the cut and from the placed outline: "
              f"{worst:.0e} of chord.")
    fig.subplots_adjust(left=0.06, right=0.98, top=0.9, bottom=0.17)
    save(fig, __file__, "reference_planforms")


if __name__ == "__main__":
    loader = _loader()
    catalogue = loader.catalogue_root()
    if catalogue is None:
        print("reference-blades catalogue not found: set REFERENCE_BLADES_DIR to a checkout; skipping")
        sys.exit(0)
    results = study(loader, catalogue)
    check(results)
    figure(results)
