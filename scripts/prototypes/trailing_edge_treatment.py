"""Prototype for decision 0029: the trailing-edge treatment of the shell mid-surface.

Not production code: nothing in ``src/`` imports it and it adds no API. Two parts.

1. **Idealisations against the exact solid.** On generic NACA sections (sharp, thin
   blunt, flatback) each surface carries a stack laid from the outer mould line (OML)
   inward: a skin gauge forward and a thicker trailing-edge (TE) stack aft of a
   chord fraction, as a TE reinforcement. With one isotropic material (E = 1) it
   compares EA, EI edge and EI flap of

   * ``solid``: the OML minus its inner offset, overlaps counted once (the reference);
   * ``precomp``: each surface's band at full depth, overlaps counted twice (what
     PreComp does near a sharp TE);
   * ``today``: the kernel shell today: elements on the ``buffer(-t/2)`` mid ring of
     the skin gauge, ending where that ring pinches, each carrying its stack from the
     OML inward (consumers' mould-line assignment): overlaps forward of the pinch
     count twice and the material aft of it is lost;
   * ``medial``: the proposal: each side's stack is clipped where the stacks meet
     (local thickness h = T_suction + T_pressure); aft of that, one wall on the medial
     (camber) line with thickness h(x) to the TE; a flatback face keeps its closure.

2. **Regimes along real blades** (needs a reference-blades checkout): for each
   station of the open windIO blades, the TE opening over chord and over the skin
   gauge, and the kernel's current blunt flag, to show where each blade sits in the
   sweep cylinder -> flatback -> thin blunt -> sharp.

Run::

    python scripts/prototypes/trailing_edge_treatment.py [--json out.json]

Summary numbers of public reference blades are fine to publish (hard rule 15); no
blade input is written.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np

from implicit_geometry_kernel.geos import MultiPolygon, Polygon, dumps, lib, loads

MITRE = 2


# --- small GEOS helpers (the kernel's own wrapper, no Shapely) -----------------------

def _buffer(g, d):
    return loads(lib.buffer(dumps(g), d, join_style=MITRE))


def _inter(a, b):
    return loads(lib.intersection(dumps(a), dumps(b)))


def _diff(a, b):
    return loads(lib.difference(dumps(a), dumps(b)))


def _union(gs):
    return loads(lib.unary_union([dumps(g) for g in gs]))


def _box(x0, y0, x1, y1):
    return Polygon(np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], float))


def _polys(g):
    if g is None or g.is_empty:
        return []
    if isinstance(g, Polygon):
        return [g]
    return [p for p in getattr(g, "geoms", []) if isinstance(p, Polygon)]


# --- moments ---------------------------------------------------------------------------

def _ring_moments(xy):
    """Signed [A, Sx, Sy, int x^2, int y^2] of a closed ring (no repeated end point)."""
    x, y = xy[:, 0], xy[:, 1]
    x1, y1 = np.roll(x, -1), np.roll(y, -1)
    cr = x * y1 - x1 * y
    return np.array([cr.sum() / 2, ((x + x1) * cr).sum() / 6, ((y + y1) * cr).sum() / 6,
                     ((x * x + x * x1 + x1 * x1) * cr).sum() / 12,
                     ((y * y + y * y1 + y1 * y1) * cr).sum() / 12])


def _geom_moments(g):
    out = np.zeros(5)
    for p in _polys(g):
        e = _ring_moments(np.asarray(p.exterior.coords)[:-1])
        out += np.sign(e[0]) * e
        for r in p.interiors:
            i = _ring_moments(np.asarray(r.coords)[:-1])
            out -= np.sign(i[0]) * i
    return out


def _wall_moments(pts, thick):
    """A thin wall along a polyline with a thickness per segment."""
    p = np.asarray(pts, float)
    a, b = p[:-1], p[1:]
    d = b - a
    L = np.linalg.norm(d, axis=1)
    m = 0.5 * (a + b)
    t = np.broadcast_to(np.asarray(thick, float), L.shape)
    A = t * L
    c2 = (d[:, 0] / np.maximum(L, 1e-30)) ** 2
    s2 = 1.0 - c2
    return np.array([A.sum(), (A * m[:, 0]).sum(), (A * m[:, 1]).sum(),
                     (A * m[:, 0] ** 2 + A * L ** 2 * c2 / 12 + t ** 3 * L * s2 / 12).sum(),
                     (A * m[:, 1] ** 2 + A * L ** 2 * s2 / 12 + t ** 3 * L * c2 / 12).sum()])


def _central(M):
    A, Sx, Sy, Ixx2, Iyy2 = M
    return {"EA": A, "EI_edge": Ixx2 - Sx ** 2 / A, "EI_flap": Iyy2 - Sy ** 2 / A}


# --- sections --------------------------------------------------------------------------

def naca(c, t_c=0.18, m=0.02, p=0.4, n=600, te_open=0.0):
    """Cambered NACA 4-digit, closed TE, cosine x; ``te_open`` adds a linear flatback."""
    x = 0.5 * (1 - np.cos(np.linspace(0, np.pi, n)))
    yt = 5 * t_c * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3
                    - 0.1036 * x ** 4) + 0.5 * te_open * x
    yc = np.where(x < p, m / p ** 2 * (2 * p * x - x ** 2),
                  m / (1 - p) ** 2 * ((1 - 2 * p) + 2 * p * x - x ** 2))
    return c * x, c * (yc + yt), c * (yc - yt), c * yc


def _side_band(xs, ys, T, sign, x_max=None):
    """Band of depth T(x) laid from one surface along its inward normal."""
    P = np.column_stack([xs, ys])
    tg = np.gradient(P, axis=0)
    tg /= np.linalg.norm(tg, axis=1)[:, None]
    N = sign * np.column_stack([-tg[:, 1], tg[:, 0]])
    band = _buffer(Polygon(np.vstack([P, (P + T[:, None] * N)[::-1]])), 0.0)
    if x_max is not None:
        band = _inter(band, _box(-1e3, -1e3, x_max, 1e3))
    return band


def compare(c, t_skin, t_te, x_zone, **foil):
    x, yu, yl, yc = naca(c, **foil)
    T = np.where(x >= x_zone * c, t_te, t_skin)
    oml = _buffer(Polygon(np.vstack([np.column_stack([x, yu])[::-1],
                                     np.column_stack([x, yl])[1:]])), 0.0)
    fwd, aft = _box(-1e3, -1e3, x_zone * c, 1e3), _box(x_zone * c, -1e3, 1e3, 1e3)
    inner = _union([_inter(_buffer(oml, -t_skin), fwd), _inter(_buffer(oml, -t_te), aft)])
    res = {"solid": _central(_geom_moments(_diff(oml, inner)))}

    e = yu[-1] - yl[-1]
    face = (_wall_moments(np.array([[x[-1] - t_te / 2, yl[-1] + t_te],
                                    [x[-1] - t_te / 2, yu[-1] - t_te]]), t_te)
            if e > 2 * t_te else np.zeros(5))
    up, lo = _side_band(x, yu, T, -1), _side_band(x, yl, T, +1)
    res["precomp"] = _central(_geom_moments(up) + _geom_moments(lo) + face)

    mid = _buffer(oml, -t_skin / 2)
    if isinstance(mid, MultiPolygon):
        mid = max(mid.geoms, key=lambda g: g.area)
    x_apex = float(np.asarray(mid.exterior.coords)[:, 0].max())
    res["today"] = _central(_geom_moments(_side_band(x, yu, T, -1, x_apex))
                            + _geom_moments(_side_band(x, yl, T, +1, x_apex)) + face)

    h = yu - yl
    behind_max = np.arange(len(x)) > np.argmax(h)
    touch = behind_max & (h < 2 * T)
    if touch[-1]:
        i_m = len(x) - int(np.argmin(touch[::-1]))
        x_m = x[i_m]
        M = (_geom_moments(_side_band(x, yu, T, -1, x_m)) + _geom_moments(_side_band(x, yl, T, +1, x_m))
             + _wall_moments(np.column_stack([x[i_m:], yc[i_m:]]), 0.5 * (h[i_m:-1] + h[i_m + 1:])))
        medial_len = (x[-1] - x_m) / c
    else:
        M = _geom_moments(up) + _geom_moments(lo) + face
        medial_len = 0.0
    res["medial"] = _central(M)

    out = {"chord_m": c, "t_skin_mm": 1e3 * t_skin, "t_te_mm": 1e3 * t_te,
           "te_open_pct_c": 100 * e / c, "pinch_pct_c": 100 * (x[-1] - x_apex) / c,
           "medial_pct_c": 100 * medial_len}
    for k in ("precomp", "today", "medial"):
        for q in ("EA", "EI_edge", "EI_flap"):
            out[f"{k}_{q}_pct"] = 100 * (res[k][q] / res["solid"][q] - 1)
    return out


CASES = [
    ("A sharp 18 %, skin 4 mm only", 4.0, 0.004, 0.004, 0.85, {"t_c": 0.18}),
    ("B sharp 18 %, skin 4, TE stack 20 mm", 4.0, 0.004, 0.020, 0.85, {"t_c": 0.18}),
    ("C sharp 18 %, skin 4, TE stack 40 mm", 4.0, 0.004, 0.040, 0.85, {"t_c": 0.18}),
    ("D sharp 24 %, skin 10, TE stack 40 mm", 5.0, 0.010, 0.040, 0.85, {"t_c": 0.24}),
    ("E sharp 30 %, skin 20, TE stack 60 mm", 5.5, 0.020, 0.060, 0.80, {"t_c": 0.30}),
    ("F thin blunt 0.3 %c, TE stack 20 mm", 4.0, 0.004, 0.020, 0.85, {"t_c": 0.21, "te_open": 0.003}),
    ("G blunt 1 %c, TE stack 20 mm", 4.0, 0.004, 0.020, 0.85, {"t_c": 0.21, "te_open": 0.010}),
    ("H flatback 5 %c, skin 20 mm", 5.5, 0.020, 0.020, 0.85, {"t_c": 0.35, "te_open": 0.05}),
    ("I flatback 10 %c, skin 40 mm", 5.5, 0.040, 0.040, 0.85, {"t_c": 0.40, "te_open": 0.10}),
]


# --- regimes along reference blades ------------------------------------------------------

def _blades_dir():
    env = os.environ.get("REFERENCE_BLADES_DIR")
    for cand in ([Path(env)] if env else []) + [Path("reference_blades"), Path("../reference-blades")]:
        if (cand / "catalogue.yaml").exists():
            return cand
    return None


def regimes(root, keys=("iea15", "iea22"), n=21):
    from implicit_geometry_kernel import BladeGeometry
    from implicit_geometry_kernel.blade.topology.map_walk import te_blunt_flags_for_cuts

    files = {"iea15": "wind/iea15/IEA-15-240-RWT.yaml"}
    out = {}
    for key in keys:
        path = root / files[key] if key in files else next(iter(sorted((root / "wind" / key).glob("*.yaml"))), None)
        if path is None or not path.exists():
            continue
        geo = BladeGeometry.from_windio(str(path))
        L = float(geo.stations[-1].z)
        zs = np.linspace(0.0, L, n)[1:-1]
        cuts = [geo.section_at(float(z)) for z in zs]
        rows = []
        for z, cut, flag in zip(zs, cuts, te_blunt_flags_for_cuts(cuts)):
            p = np.asarray(geo.oml_polyline(float(z)))[:, :2]
            c = float(cut.chord)
            th = np.radians(cut.twist)
            best = None
            for R in (np.array([[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]]),
                      np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])):
                loc = (p - p.mean(0)) @ R.T
                if best is None or abs(np.ptp(loc[:, 0]) - c) < abs(np.ptp(best[:, 0]) - c):
                    best = loc
            xs = best[:, 0]
            e = float(np.ptp(best[xs > xs.max() - 0.002 * c][:, 1]))
            t = min(w.thickness for w in cut.walls if w.kind == "skin")
            rows.append({"z_over_L": round(float(z / L), 3), "te_open_pct_c": round(100 * e / c, 3),
                         "te_open_over_t_skin": round(e / t, 2), "t_skin_mm": round(1e3 * t, 1),
                         "kernel_blunt": bool(flag)})
        out[key] = rows
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--json", help="write the results here")
    args = ap.parse_args(argv)
    warnings.filterwarnings("ignore")
    rows = []
    print("case                                    open%c pinch%c medial%c |"
          "  EI edge: precomp  today medial |  EA: precomp  today medial")
    for name, c, ts, tt, xz, foil in CASES:
        r = compare(c, ts, tt, xz, **foil)
        r["case"] = name
        rows.append(r)
        print(f"{name:38s} {r['te_open_pct_c']:6.2f} {r['pinch_pct_c']:6.2f} {r['medial_pct_c']:7.2f} |"
              f"  {r['precomp_EI_edge_pct']:+15.2f} {r['today_EI_edge_pct']:+6.2f} {r['medial_EI_edge_pct']:+6.2f} |"
              f"  {r['precomp_EA_pct']:+10.2f} {r['today_EA_pct']:+6.2f} {r['medial_EA_pct']:+6.2f}")
    result = {"idealisations_pct_vs_solid": rows}
    root = _blades_dir()
    if root is None:
        print("No reference-blades checkout: regime survey skipped.")
    else:
        result["regimes"] = regimes(root)
        for key, rs in result["regimes"].items():
            for r in rs:
                print(f"{key} z/L={r['z_over_L']:.2f} open={r['te_open_pct_c']:5.2f}%c "
                      f"open/t={r['te_open_over_t_skin']:6.1f} t={r['t_skin_mm']:5.1f}mm "
                      f"kernel blunt={r['kernel_blunt']}")
    if args.json:
        Path(args.json).write_text(json.dumps(result, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
