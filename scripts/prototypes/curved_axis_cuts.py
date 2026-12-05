"""Prototype for decision 0024: sections cut normal to a curved reference axis.

Not production code: nothing in ``src/`` imports it and it adds no API. It measures,
on a blade's outer mould line (OML), what changes if a section is cut in the plane
normal to the reference axis instead of the plane of constant ``z``:

1. the axis if its offsets fell back to linear interpolation: its kink
   angles at the knots and the bending curvature ``reference_axis_frames`` reports;
2. a C1 axis (PCHIP through the same knots) with rotation-minimising frames (RMF,
   double reflection) and the curvature that makes adjacent normal planes cross;
3. OML section properties (area, second moments, a uniform-skin thin-wall proxy,
   chord, thickness, chord angle) of the normal cut against the z cut;
4. station frames interpolated on SO(3) (per-bay log/exp geodesic) against the RMF
   with interpolated twist, and against today's projected-chord frame.

Run with a reference-blades checkout (``REFERENCE_BLADES_DIR`` or ``reference_blades/``)::

    python scripts/prototypes/curved_axis_cuts.py [--json out.json]

Without one it runs only the straight-blade and synthetic checks. Summary numbers of
public reference blades are fine to publish (hard rule 15); no blade input is written.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.spatial.transform import Rotation, Slerp

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "examples"))
sys.path.insert(0, str(REPO / "examples" / "blade" / "08_reference_blades"))

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade.reference_axis import reference_axis_frames  # noqa: E402

# ----------------------------------------------------------------------------- axis


class Axis:
    """A reference axis r(z) = (ox(z), oy(z), z) through knots, linear or PCHIP."""

    def __init__(self, z, ox, oy, kind="pchip"):
        self.z = np.asarray(z, float)
        self.o = np.column_stack([ox, oy]).astype(float)
        self.kind = kind
        if kind == "pchip":
            self._f = [PchipInterpolator(self.z, self.o[:, i]) for i in range(2)]

    def point(self, zq):
        zq = np.atleast_1d(np.asarray(zq, float))
        if self.kind == "linear":
            o = np.column_stack([np.interp(zq, self.z, self.o[:, i]) for i in range(2)])
        else:
            o = np.column_stack([f(zq) for f in self._f])
        return np.column_stack([o, zq])

    def d1(self, zq):
        """dr/dz (linear: the slope of the bay holding z, right-continuous)."""
        zq = np.atleast_1d(np.asarray(zq, float))
        if self.kind == "linear":
            k = np.clip(np.searchsorted(self.z, zq, side="right") - 1, 0, self.z.size - 2)
            slope = np.diff(self.o, axis=0) / np.diff(self.z)[:, None]
            o = slope[k]
        else:
            o = np.column_stack([f.derivative()(zq) for f in self._f])
        return np.column_stack([o, np.ones_like(zq)])

    def d2(self, zq):
        zq = np.atleast_1d(np.asarray(zq, float))
        o = np.column_stack([f.derivative(2)(zq) for f in self._f])
        return np.column_stack([o, np.zeros_like(zq)])

    def tangent(self, zq):
        t = self.d1(zq)
        return t / np.linalg.norm(t, axis=1)[:, None]

    def curvature(self, zq):
        a, b = self.d1(zq), self.d2(zq)
        return np.linalg.norm(np.cross(a, b), axis=1) / np.linalg.norm(a, axis=1) ** 3

    def kink_angles_deg(self):
        seg = np.column_stack([np.diff(self.o, axis=0), np.diff(self.z)])
        seg /= np.linalg.norm(seg, axis=1)[:, None]
        cos = np.clip(np.sum(seg[1:] * seg[:-1], axis=1), -1, 1)
        return np.degrees(np.arccos(cos))


def rmf(axis: Axis, zq, e1_root=(1.0, 0.0, 0.0)):
    """Rotation-minimising frames by double reflection (Wang et al. 2008), rows e1 e2 e3."""
    zq = np.asarray(zq, float)
    x = axis.point(zq)
    t = axis.tangent(zq)
    r = np.asarray(e1_root, float)
    r = r - (r @ t[0]) * t[0]
    r /= np.linalg.norm(r)
    frames = np.empty((zq.size, 3, 3))
    frames[0] = [r, np.cross(t[0], r), t[0]]
    for i in range(zq.size - 1):
        v1 = x[i + 1] - x[i]
        c1 = v1 @ v1
        rl = r - (2.0 / c1) * (v1 @ r) * v1
        tl = t[i] - (2.0 / c1) * (v1 @ t[i]) * v1
        v2 = t[i + 1] - tl
        c2 = v2 @ v2
        r = rl - (2.0 / c2) * (v2 @ rl) * v2 if c2 > 1e-30 else rl
        r -= (r @ t[i + 1]) * t[i + 1]
        r /= np.linalg.norm(r)
        frames[i + 1] = [r, np.cross(t[i + 1], r), t[i + 1]]
    return frames


def projected_frames(axis: Axis, zq):
    """Today's construction (blade.reference_axis): global x projected normal to the tangent."""
    t = axis.tangent(zq)
    e1 = np.array([1.0, 0.0, 0.0]) - (t @ np.array([1.0, 0.0, 0.0]))[:, None] * t
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    return np.stack([e1, np.cross(t, e1), t], axis=1)


# ----------------------------------------------------------------------------- cuts


def polygon_props(uv):
    """Area, centroid and centroidal second moments of a closed polygon, plus OML proxies."""
    u, v = uv[:, 0], uv[:, 1]
    u1, v1 = np.roll(u, -1), np.roll(v, -1)
    cr = u * v1 - u1 * v
    a = 0.5 * cr.sum()
    cu = ((u + u1) * cr).sum() / (6 * a)
    cv = ((v + v1) * cr).sum() / (6 * a)
    iuu = ((v * v + v * v1 + v1 * v1) * cr).sum() / 12 - a * cv * cv  # about the u axis (flap)
    ivv = ((u * u + u * u1 + u1 * u1) * cr).sum() / 12 - a * cu * cu  # about the v axis (edge)
    iuv = ((u * v1 + 2 * u * v + 2 * u1 * v1 + u1 * v) * cr).sum() / 24 - a * cu * cv
    sign = np.sign(a)
    # uniform-skin thin-wall proxy: ∮ (v - cv)^2 ds and ∮ (u - cu)^2 ds
    ds = np.hypot(u1 - u, v1 - v)
    um, vm = 0.5 * (u + u1) - cu, 0.5 * (v + v1) - cv
    return {
        "area": abs(a),
        "I_flap": sign * iuu,
        "I_edge": sign * ivv,
        "I_uv": sign * iuv,
        "skin_flap": float((vm**2 * ds).sum()),
        "skin_edge": float((um**2 * ds).sum()),
        "perimeter": float(ds.sum()),
    }


def chord_and_thickness(uv, le_index):
    te = 0.5 * (uv[0] + uv[-1])
    le = uv[le_index]
    d = te - le
    chord = float(np.linalg.norm(d))
    n = np.array([-d[1], d[0]]) / chord
    h = (uv - le) @ n
    return chord, float(h.max() - h.min()), float(np.degrees(np.arctan2(d[1], d[0])))


def cut_rings(geo, z0, window, n=81):
    """OML rings on a z window around z0 (index-aligned: one ruling per chordwise sample)."""
    root, tip = geo.stations[0].z, geo.stations[-1].z
    zs = np.linspace(max(root, z0 - window), min(tip, z0 + window), n)
    rings = geo.oml_polylines(zs)[:, :-1, :]  # drop the closing repeat
    return zs, rings


def normal_cut(geo, axis: Axis, frame, z0, window):
    """Points of the OML in the plane through r(z0) normal to frame[2], in (e1, e2)."""
    zs, rings = cut_rings(geo, z0, window)
    r0 = axis.point(z0)[0]
    d = (rings - r0) @ frame[2]  # (nz, npts) signed distance to the plane
    pts = np.empty((rings.shape[1], 3))
    for j in range(rings.shape[1]):
        dj = d[:, j]
        on = np.nonzero(np.abs(dj) < 1e-14)[0]
        if on.size:
            pts[j] = rings[int(on[0]), j]
            continue
        k = np.nonzero(np.sign(dj[:-1]) != np.sign(dj[1:]))[0]
        if k.size != 1:
            raise RuntimeError(f"ruling {j} crosses the plane {k.size} times at z0={z0}; widen the window")
        k = int(k[0])
        w = dj[k] / (dj[k] - dj[k + 1])
        pts[j] = (1 - w) * rings[k, j] + w * rings[k + 1, j]
    rel = pts - r0
    return np.column_stack([rel @ frame[0], rel @ frame[1]]), pts[:, 2]


def z_cut(geo, axis: Axis, z0):
    ring = geo.oml_polyline(z0)[:-1]
    r0 = axis.point(z0)[0]
    return ring[:, :2] - r0[:2]


def compare_cuts(geo, axis, frames_at, zs, le_index):
    rows = []
    for z0 in zs:
        f = frames_at(z0)
        tilt = float(np.degrees(np.arccos(np.clip(f[2][2], -1, 1))))
        window = max(0.05, 3.0 * np.tan(np.radians(tilt)) * float(geo.interpolate(z0)[0]) + 0.05)
        uv_n, z_used = normal_cut(geo, axis, f, z0, window)
        uv_z = z_cut(geo, axis, z0)
        pn, pz = polygon_props(uv_n), polygon_props(uv_z)
        cn, tn, an = chord_and_thickness(uv_n, le_index)
        cz, tz, az = chord_and_thickness(uv_z, le_index)
        row = {"z": float(z0), "tilt_deg": tilt, "z_span_of_cut_m": float(z_used.max() - z_used.min())}
        for k in ("area", "I_flap", "I_edge", "skin_flap", "skin_edge"):
            row[f"d_{k}_pct"] = 100.0 * (pn[k] - pz[k]) / pz[k]
        row["d_chord_pct"] = 100.0 * (cn - cz) / cz
        row["d_thickness_pct"] = 100.0 * (tn - tz) / tz
        row["d_chord_angle_deg"] = an - az
        row["first_order_cos"] = 100.0 * (np.cos(np.radians(tilt)) - 1.0)
        rows.append(row)
    return rows


# ----------------------------------------------------------------------------- frames on SO(3)


def so3_checks(axis: Axis, twist_z, twist_deg, z_dense):
    """Station frames R_i = RMF(z_i) Rz(twist_i); compare per-bay log/exp with RMF + twist."""
    knots = np.asarray(twist_z, float)
    tw = np.asarray(twist_deg, float)
    frames_dense = rmf(axis, z_dense)
    # "truth": RMF on the C1 axis turned by the linearly interpolated twist about e3
    tw_dense = np.interp(z_dense, knots, tw)

    def turned(frames, ang_deg):
        out = np.empty_like(frames)
        c, s = np.cos(np.radians(ang_deg)), np.sin(np.radians(ang_deg))
        out[:, 0] = c[:, None] * frames[:, 0] + s[:, None] * frames[:, 1]
        out[:, 1] = -s[:, None] * frames[:, 0] + c[:, None] * frames[:, 1]
        out[:, 2] = frames[:, 2]
        return out

    truth = turned(frames_dense, tw_dense)
    idx = np.searchsorted(z_dense, knots).clip(0, z_dense.size - 1)
    key = Rotation.from_matrix(np.transpose(truth[idx], (0, 2, 1)))  # columns e1 e2 e3
    geo_interp = Slerp(z_dense[idx], key)(z_dense)
    err_geo = (geo_interp * Rotation.from_matrix(np.transpose(truth, (0, 2, 1))).inv()).magnitude()
    proj = turned(projected_frames(axis, z_dense), tw_dense)
    err_proj = (Rotation.from_matrix(np.transpose(proj, (0, 2, 1)))
                * Rotation.from_matrix(np.transpose(truth, (0, 2, 1))).inv()).magnitude()
    # Darboux twist component of the RMF (should be zero) and of the projected frame
    ds = np.linalg.norm(np.diff(axis.point(z_dense), axis=0), axis=1)
    pf = projected_frames(axis, z_dense)
    twist_rate_proj = np.einsum("ij,ij->i", pf[1:, 0] - pf[:-1, 0], pf[:-1, 1]) / ds
    rf = frames_dense
    twist_rate_rmf = np.einsum("ij,ij->i", rf[1:, 0] - rf[:-1, 0], rf[:-1, 1]) / ds
    total_proj = float(np.degrees(np.sum(twist_rate_proj * ds)))
    # today's construction proper: the twisted chord (cos t, -sin t, 0) projected
    # normal to the tangent, against RMF turned by t (e1 = cos t u1 - sin t u2)
    t = np.radians(tw_dense)
    chord = np.column_stack([np.cos(t), -np.sin(t), np.zeros_like(t)])
    e3 = frames_dense[:, 2]
    pc = chord - np.sum(chord * e3, axis=1)[:, None] * e3
    pc /= np.linalg.norm(pc, axis=1)[:, None]
    today = np.arctan2(-np.sum(pc * frames_dense[:, 1], axis=1), np.sum(pc * frames_dense[:, 0], axis=1))
    return {
        "max_err_today_twisted_chord_vs_rmf_twist_deg": float(np.degrees(np.abs(today - t).max())),
        "max_err_geodesic_vs_rmf_twist_deg": float(np.degrees(err_geo.max())),
        "max_err_projected_vs_rmf_deg": float(np.degrees(err_proj.max())),
        "projected_frame_spurious_twist_total_deg": total_proj,
        "rmf_twist_rate_max_rad_per_m": float(np.abs(twist_rate_rmf).max()),
    }


# ----------------------------------------------------------------------------- blades


def golden_blade(offsets=None):
    """The snapshot blade of scripts/snapshots.py, optionally with axis offsets per station."""
    offsets = offsets or [(0.0, 0.0)] * 3
    stations = [
        Station(0.0, 1.0, Airfoil.naca4("0024"), twist=12.0, pitch_axis=0.3, offset=offsets[0]),
        Station(3.0, 0.8, Airfoil.naca4("2418"), twist=5.0, pitch_axis=0.3, offset=offsets[1]),
        Station(6.0, 0.5, Airfoil.naca4("2412"), twist=-2.0, pitch_axis=0.3, offset=offsets[2]),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", skin_thickness=0.004, spar_cap_thickness=0.012,
                         shear_web_thickness=0.005, pitch_axis=0.3)


def windio_oml(path: Path, add_sweep_tip=0.0, span_interp=None):
    """The OML of a windIO blade, built as example 08 builds it, with optional synthetic sweep."""
    import reference_blades as ex08  # examples/blade/08_reference_blades

    import yaml

    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    blade = data["components"]["blade"]
    outer = blade["outer_shape"]
    gz, vz = ex08._curve(blade["reference_axis"]["z"])
    z_of_s = np.column_stack([gz, vz])
    airfoils = {a["name"]: ex08._airfoil(a) for a in data["airfoils"]}
    z_off, xy = ex08._offset_table(z_of_s, blade["reference_axis"])
    length = float(vz[-1] - vz[0])

    def sweep(z):
        u = np.clip((np.asarray(z, float) - 0.25 * length) / (0.75 * length), 0.0, None)
        return add_sweep_tip * u**2

    # densify the axis knots so that a synthetic sweep is resolved, as a designer would author it
    z_axis = np.unique(np.concatenate([z_off, np.linspace(vz[0], vz[-1], 60)]))
    # the file's own knots through PCHIP (linear extra knots would put kinks back in)
    off = np.column_stack([PchipInterpolator(z_off, xy[:, 0])(z_axis) + sweep(z_axis),
                           PchipInterpolator(z_off, xy[:, 1])(z_axis)])
    stations, seen = [], set()
    for row in outer["airfoils"]:
        s = float(row["spanwise_position"])
        z = float(np.interp(s, gz, vz))
        if round(z, 6) in seen:
            continue
        seen.add(round(z, 6))
        chord = ex08._interp(outer["chord"], s)
        stations.append(Station(z, chord, airfoils[str(row["name"])], twist=ex08._interp(outer["twist"], s),
                                pitch_axis=float(np.clip(ex08._interp(outer["section_offset_y"], s) / chord, 0.05, 0.95)),
                                offset=(float(np.interp(z, z_axis, off[:, 0])), float(np.interp(z, z_axis, off[:, 1])))))
    shape = dict(
        chord=ex08._z_table(z_of_s, outer["chord"]),
        twist=ex08._z_table(z_of_s, outer["twist"]),
        pitch_axis=ex08._pitch_table(z_of_s, outer),
        offset=(z_axis, off),
    )
    kw = {} if span_interp is None else {"span_interp": span_interp}
    geo = BladeGeometry(stations, "0A-LC-0R", 0.0025, **shape, **kw)
    tw_z, tw_v = ex08._z_table(z_of_s, outer["twist"])
    return geo, (z_axis, off), (tw_z, tw_v), length


def catalogue() -> Path | None:
    for cand in (os.environ.get("REFERENCE_BLADES_DIR", ""), REPO / "reference_blades", REPO.parent / "reference-blades"):
        if cand and (Path(cand) / "wind" / "iea15" / "IEA-15-240-RWT.yaml").is_file():
            return Path(cand)
    return None


def study_windio(name, geo, axis_knots, twist, length, z_fracs):
    z_axis, off = axis_knots
    lin = Axis(z_axis, off[:, 0], off[:, 1], "linear")
    smooth = Axis(z_axis, off[:, 0], off[:, 1], "pchip")
    zq = np.linspace(z_axis[0], z_axis[-1], 4001)
    curv = smooth.curvature(zq)
    out = {"blade": name, "length_m": length}
    out["tip_offset_m"] = [float(v) for v in off[-1]]
    out["max_slope_deg"] = float(np.degrees(np.arccos(smooth.tangent(zq)[:, 2].min())))
    kinks = lin.kink_angles_deg()
    out["if_linear_axis_max_kink_deg"] = float(kinks.max())
    out["if_linear_axis_kinks_over_0p1deg"] = int((kinks > 0.1).sum())
    # adjacent normal planes on either side of a kink cross on the axis itself: a
    # point at distance d from the axis is cut twice within d * kink of z
    chords = np.array([geo.interpolate(float(z))[0] for z in z_axis[1:-1]])
    out["if_linear_axis_max_overlap_m"] = float(np.max(chords * np.radians(kinks)))
    out["pchip_min_radius_m"] = float(1.0 / curv.max()) if curv.max() > 0 else float("inf")
    chord_z = np.array([geo.interpolate(float(z))[0] for z in zq[::40]])
    out["min_radius_over_chord"] = float(np.min(1.0 / np.maximum(curv[::40], 1e-30) / chord_z))
    # what reference_axis_frames reports today (finite differences on the loft's own axis law)
    zs_frames = np.linspace(z_axis[0] + 0.5, z_axis[-1] - 0.5, 200)
    k_now = reference_axis_frames(geo, zs_frames, frame="projected").kappa
    out["today_max_bending_curvature_per_m"] = float(np.abs(k_now[:, :2]).max())
    out["pchip_max_curvature_per_m"] = float(curv.max())
    # cuts
    zc = [z_axis[0] + f * (z_axis[-1] - z_axis[0]) for f in z_fracs]
    frames_c1 = rmf(smooth, zq)

    def frame_at(z0):
        i = int(np.clip(np.searchsorted(zq, z0), 0, zq.size - 1))
        return _refine(frames_c1[i], smooth, z0)

    t0 = time.perf_counter()
    le = int((geo.oml_polyline(z_axis[0]).shape[0] - 1) // 2)
    out["cuts"] = compare_cuts(geo, smooth, frame_at, zc, le)
    out["seconds_per_normal_cut"] = (time.perf_counter() - t0) / len(zc)
    out["so3"] = so3_checks(smooth, twist[0], twist[1], zq)
    return out


def _refine(frame, axis, z0):
    t = axis.tangent(z0)[0]
    e1 = frame[0] - (frame[0] @ t) * t
    e1 /= np.linalg.norm(e1)
    return np.array([e1, np.cross(t, e1), t])


def study_golden():
    """Straight snapshot blade: the normal cut must equal the z cut (golden numbers unmoved)."""
    geo = golden_blade()
    axis = Axis([0.0, 3.0, 6.0], [0, 0, 0], [0, 0, 0], "pchip")
    zq = np.linspace(0, 6, 601)
    fr = rmf(axis, zq)
    worst = 0.0
    for z0 in (0.5, 2.0, 4.5):
        uv_n, _ = normal_cut(geo, axis, fr[int(round(z0 * 100))], z0, 0.05)
        worst = max(worst, float(np.abs(uv_n - z_cut(geo, axis, z0)).max()))
    return {"straight_blade_max_point_difference_m": worst}


# ----------------------------------------------------------------------------- walls end to end


def _outline_to_surfaces(uv, le_index, n=161):
    """A cut outline in plane coordinates (from the axis point) -> chord, twist, pitch, surfaces.

    The inverse of ``place_oml``: un-turn by the chord angle, put the leading edge at
    x = 0 and scale by the chord, then resample both surfaces on the loft's cosine grid.
    """
    te = 0.5 * (uv[0] + uv[-1])
    le = uv[le_index]
    d = te - le
    chord = float(np.linalg.norm(d))
    # place_oml turns local (x, y) by t: X = c x + s y, Y = -s x + c y, so the chord
    # (1, 0) lands at (c, -s): t = -atan2(dY, dX)
    t = -np.arctan2(d[1], d[0])
    c, s = np.cos(t), np.sin(t)
    lx = c * uv[:, 0] - s * uv[:, 1]
    ly = s * uv[:, 0] + c * uv[:, 1]
    lx_le, ly_le = lx[le_index], ly[le_index]
    xn, yn = (lx - lx_le) / chord, (ly - ly_le) / chord
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n)))
    xu, yu = xn[: le_index + 1][::-1], yn[: le_index + 1][::-1]
    xl, yl = xn[le_index:], yn[le_index:]
    upper = np.interp(x, np.maximum.accumulate(xu), yu)
    lower = np.interp(x, np.maximum.accumulate(xl), yl)
    return chord, float(np.degrees(t)), float(-lx_le / chord), (x, upper, lower)


def wall_props(cut):
    """Uniform-modulus thin-wall proxies of a cut's walls (geometry only): A, centroid, I."""
    a = sx = sy = 0.0
    segs = []
    for w in cut.walls:
        p = np.asarray(w.points, float)[:, :2]
        mid = 0.5 * (p[1:] + p[:-1])
        ds = np.linalg.norm(np.diff(p, axis=0), axis=1) * float(w.thickness)
        segs.append((mid, ds))
        a += ds.sum()
        sx += (mid[:, 0] * ds).sum()
        sy += (mid[:, 1] * ds).sum()
    cx, cy = sx / a, sy / a
    i_flap = sum((((m[:, 1] - cy) ** 2) * d).sum() for m, d in segs)
    i_edge = sum((((m[:, 0] - cx) ** 2) * d).sum() for m, d in segs)
    return {"A": a, "I_flap": i_flap, "I_edge": i_edge, "cx": cx, "cy": cy}


def study_walls(path: Path, z_fracs, add_sweep_tip=0.0):
    """Cut the full windIO blade (webs, caps) in both planes through the unchanged 2-D builder."""
    import reference_blades as ex08

    _, geo, _ = ex08.load_windio(path)
    z_root, z_tip = geo.stations[0].z, geo.stations[-1].z
    length = z_tip - z_root
    if add_sweep_tip:
        base_one, base_many = geo.interpolate, geo.interpolate_many

        def sweep(z):
            u = np.clip((np.asarray(z, float) - 0.25 * length) / (0.75 * length), 0.0, None)
            return add_sweep_tip * u**2

        def one(z):
            ch, tw, pa, off, surf = base_one(z)
            return ch, tw, pa, (off[0] + float(sweep(z)), off[1]), surf

        def many(zs):
            out = list(base_many(zs))
            out[3] = out[3] + np.column_stack([sweep(zs), np.zeros(len(np.atleast_1d(zs)))])
            return tuple(out)

        geo.interpolate, geo.interpolate_many = one, many
    zk = np.linspace(z_root, z_tip, 400)
    off = np.asarray(geo.interpolate_many(zk)[3])
    smooth = Axis(zk, off[:, 0], off[:, 1], "pchip")
    zq = np.linspace(z_root, z_tip, 4001)
    frames = rmf(smooth, zq)
    base = geo.interpolate
    le = int((geo.oml_polyline(z_root).shape[0] - 1) // 2)
    rows = []
    for f in z_fracs:
        z0 = float(z_root + f * length)
        fr = _refine(frames[int(np.clip(np.searchsorted(zq, z0), 0, zq.size - 1))], smooth, z0)
        tilt = float(np.degrees(np.arccos(fr[2][2])))
        window = max(0.05, 3.0 * np.tan(np.radians(tilt)) * float(base(z0)[0]) + 0.05)
        r0 = smooth.point(z0)[0]
        outlines = {"z": z_cut(geo, smooth, z0), "normal": normal_cut(geo, smooth, fr, z0, window)[0]}
        geo._section_cache.clear()
        native = wall_props(geo.section_at(z0))
        props = {}
        for name, uv in outlines.items():
            chord, twist_place, pitch, surf = _outline_to_surfaces(uv, le)
            twist = -twist_place if getattr(geo, "twist_sense", "nose_up") == "nose_down" else twist_place
            geo._section_cache.clear()
            geo.interpolate = (lambda z, _c=chord, _t=twist, _p=pitch, _s=surf, _o=(r0[0], r0[1]): (_c, _t, _p, _o, _s))
            try:
                props[name] = wall_props(geo.section_at(z0))
            finally:
                geo.interpolate = base
                geo._section_cache.clear()
        row = {"z": z0, "tilt_deg": tilt}
        for k in ("A", "I_flap", "I_edge"):
            row[f"d_{k}_pct"] = 100.0 * (props["normal"][k] - props["z"][k]) / props["z"][k]
            row[f"roundtrip_{k}_pct"] = 100.0 * (props["z"][k] - native[k]) / native[k]
        rows.append(row)
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--json", type=Path)
    args = ap.parse_args(argv)
    result = {"golden": study_golden()}
    root = catalogue()
    fracs = (0.1, 0.25, 0.4, 0.55, 0.7, 0.85, 0.95)
    if root is not None:
        iea15 = root / "wind" / "iea15" / "IEA-15-240-RWT.yaml"
        iea22 = root / "wind" / "iea22" / "IEA-22-280-RWT.yaml"
        result["iea15"] = study_windio("IEA 15 MW", *windio_oml(iea15), fracs)
        result["iea22"] = study_windio("IEA 22 MW", *windio_oml(iea22), fracs)
        result["iea15_swept4m"] = study_windio("IEA 15 MW + 4 m aft tip sweep (synthetic)",
                                               *windio_oml(iea15, add_sweep_tip=4.0), fracs)
        result["walls"] = {
            "iea15": study_walls(iea15, fracs),
            "iea22": study_walls(iea22, fracs),
            "iea15_swept4m": study_walls(iea15, fracs, add_sweep_tip=4.0),
        }
    else:
        print("no reference-blades checkout: blade studies skipped")
    text = json.dumps(result, indent=1)
    if args.json:
        args.json.write_text(text)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
