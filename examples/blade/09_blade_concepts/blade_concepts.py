"""Catalogue blade concepts on a made-up planform (not a published blade).

A ``2D-F`` matrix (``LC``/``LE`` × ``0R``/``4R``/``10R``) plus ``PA-10R``,
three-web ``LC``/``LE``/``PA``, ``4D``/``5D-F-PA-10R``, and six extra cores
(zero-web, one-web, A/C caps, chord-normal) on one synthetic loft.
Walls, ribs and the tip closure are the kernel's shell mesh (``mesh.shell_mesh``).

    python examples/blade/09_blade_concepts/blade_concepts.py
"""

from __future__ import annotations

import argparse
import sys
import time
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import to_rgba  # noqa: E402

from implicit_geometry_kernel.plotting.blade import (  # noqa: E402
    FULL_BLADE,
    REGION_CUTAWAYS,
    REGIONS,
    VIEW_LE,
    VIEW_TE,
    figure_csg_mesh,
    figure_planforms,
    figure_section_grid,
    is_suction_role,
    _sample_cuts,
    landmarks,
    save_fig as save_viz,
)
from _shared.debug_mesh import dump_debug_mesh  # noqa: E402
from _shared.shell_chart_figures import write_shell_charts  # noqa: E402
from _shared.plotting import (  # noqa: E402
    add_faces_3d,
    MESH_LW_FLAT,
    MESH_LW_3D,
    mesh_edge_rgba,
    mesh_linewidths,
    note,
    panel_colour,
    plt,
)
from implicit_geometry_kernel import Airfoil, BladeConcept, BladeGeometry, Station
from implicit_geometry_kernel.mesh import shell_mesh
_KEEP_ROOT = frozenset({
    "mids.obj", "mids.vtk", "cutaway.obj", "cutaway.vtk",
    "samples.npz", "oml.msh", "mesh_closeup.png",
})


def tidy_legacy_pngs(blade_dir: Path) -> None:
    """Remove flat PNGs left at the stem root after the subdirectory move."""
    if not blade_dir.is_dir():
        return
    for path in blade_dir.iterdir():
        if path.is_file() and path.suffix.lower() == ".png" and path.name not in _KEEP_ROOT:
            path.unlink()


KEYS = (
    "2D-F-LC-0R", "2D-F-LC-4R", "2D-F-LC-10R",
    "2D-F-LE-0R", "2D-F-LE-4R", "2D-F-LE-10R",
    "2D-F-PA-10R",
    "3D-F-LC-10R", "3D-F-LE-10R", "3D-F-PA-10R",
    "4D-F-PA-10R", "5D-F-PA-10R",
    "0A-LC-0R", "0B-LC-0R",
    "1B-F-LC-10R", "2A-F-LC-10R", "2C-F-LC-10R", "2D-CN-LC-10R",
)
N_SPAN = 41
N_CHORD = 24
CLOSEUP_STRIPS = 8
SPAN = 12.0
REF_SPAN = 20.0
SCALE = SPAN / REF_SPAN
SKIN, CAP, WEB_T = 0.004 * SCALE, 0.008 * SCALE, 0.004 * SCALE
FIGURES = Path(__file__).resolve().parent / "figures"
SCRIPT = Path(__file__).resolve()


def stations() -> list[Station]:
    """The original 20 m knots, uniformly scaled to ``SPAN`` (chord and z)."""
    root, foil = Airfoil.ellipse(1.0), Airfoil.naca4("0024")
    s = SCALE
    return [
        Station(0.0 * s, 1.80 * s, root, twist=12.0, pitch_axis=0.50),
        Station(1.0 * s, 1.88 * s, Airfoil.blend(root, foil, 0.15, spacing="uniform"), twist=11.5, pitch_axis=0.47),
        Station(2.5 * s, 2.05 * s, Airfoil.blend(root, foil, 0.50, spacing="uniform"), twist=10.0, pitch_axis=0.40),
        Station(4.0 * s, 2.28 * s, Airfoil.blend(root, foil, 0.85, spacing="uniform"), twist=8.8, pitch_axis=0.33),
        Station(5.0 * s, 2.40 * s, foil, twist=8.0, pitch_axis=0.30),
        Station(6.5 * s, 2.20 * s, Airfoil.naca4("0022"), twist=6.5, pitch_axis=0.30),
        Station(8.5 * s, 1.85 * s, Airfoil.naca4("0020"), twist=4.8, pitch_axis=0.30),
        Station(11.0 * s, 1.50 * s, Airfoil.naca4("0018"), twist=2.8, pitch_axis=0.30),
        Station(14.0 * s, 1.10 * s, Airfoil.naca4("0015"), twist=1.0, pitch_axis=0.30),
        Station(17.0 * s, 0.90 * s, Airfoil.naca4("0013"), twist=-0.6, pitch_axis=0.30),
        Station(20.0 * s, 0.75 * s, Airfoil.naca4("0012"), twist=-2.0, pitch_axis=0.30),
    ]


def build(key: str) -> BladeGeometry:
    st = stations()
    return BladeGeometry.from_concept(
        BladeConcept(key),
        st,
        SKIN,
        spar_cap_thickness=CAP,
        shear_web_thickness=WEB_T,
        pitch_axis=([s.z for s in st], [s.pitch_axis for s in st]),
    )


def _marks(geo: BladeGeometry) -> list[tuple[str, float, str]]:
    return landmarks(geo)


def _station_zs(geo: BladeGeometry) -> list[float]:
    z0, z1 = float(geo.stations[0].z), float(geo.stations[-1].z)
    zs = list(np.linspace(z0, z1, N_SPAN))
    for z in geo.forced_stations():
        if z0 - 1e-9 <= float(z) <= z1 + 1e-9:
            zs.append(float(z))
    return sorted({round(float(z), 9) for z in zs})


def _wall_stations(geo: BladeGeometry) -> list[tuple[float, None, dict]]:
    """The span stations the close-up and cutaway windows are cut between.

    Only each entry's ``z`` is read: the faces themselves come from the shell mesh
    (``_wall_faces``).
    """
    return [(float(z), None, {}) for z in _station_zs(geo)]


MESH_H = 0.08  # shell-mesh element size in metres for the 3-D figures

@lru_cache(maxsize=1)
def _gallery_mesh(geo: BladeGeometry):
    return shell_mesh(geo, h=MESH_H)


@lru_cache(maxsize=1)
def _mesh_faces(geo: BladeGeometry) -> tuple[list[np.ndarray], list[str], list[float]]:
    """Every element of the blade's shell mesh: corner points, region name, mid span."""
    mesh = _gallery_mesh(geo)
    nodes = np.asarray(mesh.nodes, float)
    faces = [nodes[list(e)] for e in mesh.elements]
    roles = [n if ":between:" in n else n.split(":")[0] for n in mesh.name]
    return faces, roles, [float(f[:, 2].mean()) for f in faces]


def _wall_faces(stations: list, geo: BladeGeometry | None = None, *,
                skip_suction: bool = False) -> tuple[list[np.ndarray], list[str]]:
    """Shell-mesh elements between the first and last station of ``stations``.

    The faces are the kernel's own shell mesh (``mesh.shell_mesh``): skin, caps and
    webs as quads, ribs and the tip closure as polygon cells, named by region.
    """
    if geo is None or not stations:
        return [], []
    z0, z1 = float(stations[0][0]), float(stations[-1][0])
    tol = 1e-6 * max(abs(z1 - z0), 1.0)
    faces, roles = [], []
    for face, name, zm in zip(*_mesh_faces(geo)):
        if not (z0 - tol <= zm <= z1 + tol):
            continue
        if skip_suction and is_suction_role(name):
            continue
        faces.append(face)
        roles.append(name)
    return faces, roles


def _span_xyz(points: np.ndarray) -> np.ndarray:
    p = np.asarray(points, float)
    return np.column_stack([p[..., 2], p[..., 0], p[..., 1]])


def _finite_span_faces(
    faces: list[np.ndarray], kinds: list[str]
) -> tuple[list[np.ndarray], list[str]]:
    shown, keep = [], []
    for face, kind in zip(faces, kinds):
        xyz = _span_xyz(face)
        if xyz.size == 0 or xyz.ndim != 2 or xyz.shape[0] < 3 or xyz.shape[1] != 3:
            continue
        if not np.all(np.isfinite(xyz)) or float(np.max(np.abs(xyz))) > 1.0e6:
            continue
        shown.append(xyz)
        keep.append(kind)
    return shown, keep


def _panel_region(name: str) -> str:
    """Colour a side and web pair consistently when the section host renumbers."""
    host, sep, webs = name.partition(":between:")
    return host.split(":")[0] + sep + webs


def _face_rgba(kinds: list[str], alpha: float = 0.88) -> np.ndarray:
    return np.array([to_rgba(panel_colour(_panel_region(k)), alpha) for k in kinds])


def _tight(fig, **kwargs) -> None:
    try:
        fig.tight_layout(**kwargs)
    except ValueError:
        pass


def _legend_kinds(fig, kinds: list[str], *, ncol: int | None = None, fontsize: int = 7) -> None:
    seen = []
    for k in map(_panel_region, kinds):
        if k not in seen:
            seen.append(k)
    if not seen:
        return
    if ncol is None:
        ncol = min(6, max(1, len(seen)))
    labels = []
    for name in seen:
        host, _, webs = name.partition(":between:")
        if host.startswith(("skin_", "spar_cap_")) and ("suction" in host or "pressure" in host):
            side = "SS" if is_suction_role(host) else "PS"
            role = "cap" if host.startswith("spar_cap") else "skin"
            pair = webs.replace("shear_web_", "").replace(":", "-")
            labels.append(f"{side} {role} {pair}".rstrip())
        else:
            labels.append(name)
    fig.legend([plt.Rectangle((0, 0), 1, 1, color=panel_colour(k)) for k in seen],
               labels, loc="lower center", bbox_to_anchor=(0.5, 0.035), ncol=ncol, fontsize=fontsize)


def _finish_3d(ax, pts: np.ndarray, *, elev: float, azim: float, zoom: float = 1.0) -> None:
    pts = np.asarray(pts, float)
    if pts.size == 0 or not np.all(np.isfinite(pts)):
        lo, hi = np.array([-1.0, -1.0, -1.0]), np.array([1.0, 1.0, 1.0])
    else:
        lo = pts.min(axis=0)
        hi = pts.max(axis=0)
    box = hi - lo
    pad = np.where(box == 0.0, 1.0, 0.0)
    lo = lo - 0.5 * pad
    hi = hi + 0.5 * pad
    box = hi - lo
    ax.set_xlim(float(lo[0]), float(hi[0]))
    ax.set_ylim(float(lo[1]), float(hi[1]))
    ax.set_zlim(float(lo[2]), float(hi[2]))
    ax.set_box_aspect(box, zoom=float(zoom))
    ax.set_xlabel("z [m]", labelpad=4)
    ax.set_ylabel("x [m]", labelpad=4)
    ax.set_zlabel("y [m]", labelpad=4)
    ax.tick_params(labelsize=7, pad=1)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.fill = False
    ax.view_init(elev=elev, azim=azim)


def _draw_walls(ax, faces: list[np.ndarray], kinds: list[str], *,
                elev: float = VIEW_LE[0], azim: float = VIEW_LE[1],
                zoom: float = 1.0) -> None:
    shown, kinds = _finite_span_faces(faces, kinds)
    if not shown:
        _finish_3d(ax, np.zeros((0, 3), float), elev=elev, azim=azim, zoom=zoom)
        return
    rgba = _face_rgba(kinds)
    add_faces_3d(
        ax, shown, facecolors=rgba, shade=True,
        edgecolors=mesh_edge_rgba(len(shown)),
        linewidths=mesh_linewidths(kinds, base=MESH_LW_3D),
    )
    _finish_3d(ax, np.concatenate(shown), elev=elev, azim=azim, zoom=zoom)


def _strip_window(stations: list, zc: float) -> list:
    if len(stations) < 2:
        return stations
    zs = np.array([s[0] for s in stations])
    i = int(np.argmin(np.abs(zs - zc)))
    i0 = max(0, i - CLOSEUP_STRIPS // 2)
    i1 = min(len(stations) - 1, i0 + CLOSEUP_STRIPS)
    i0 = max(0, i1 - CLOSEUP_STRIPS)
    if i0 >= i1:
        i0, i1 = max(0, i - 1), min(len(stations) - 1, i + 1)
    return stations[i0: i1 + 1]


def save_fig(fig, key: str, name: str, *, category: str) -> Path:
    return save_viz(fig, FIGURES, key, category, name, repo=SCRIPT.parents[2])


def figure_conformal_maps(key: str, geo: BladeGeometry, walls: list, marks: list) -> None:
    windows = []
    for name, zc, _ in marks:
        crop = _strip_window(walls, zc)
        windows.append((name, crop[0][0], crop[-1][0]))
    write_shell_charts(FIGURES, key, geo, _gallery_mesh(geo), windows)


def figure_sections(key: str, geo: BladeGeometry) -> None:
    figure_section_grid(
        key, key, geo, figures=FIGURES, repo=SCRIPT.parents[2],
        caption="16 equally spaced stations, root to tip, one root-anchored blade-frame window. "
                "Singles are root window | station window. Manufacturing gauges (skin / cap / web).",
    )


def figure_closeups(key: str, geo: BladeGeometry, walls: list, marks: list) -> None:
    fig = plt.figure(figsize=(16.5, 3.8))
    panel_kinds: list[str] = []
    for i, (_k, zc, label) in enumerate(marks, start=1):
        ax = fig.add_subplot(1, len(marks), i, projection="3d")
        crop = _strip_window(walls, zc)
        faces, kinds = _wall_faces(crop, geo=geo)
        z0, z1 = crop[0][0], crop[-1][0]
        _draw_walls(ax, faces, kinds, elev=VIEW_LE[0], azim=VIEW_LE[1])
        panel_kinds.extend(kinds)
        ax.set_title(f"{label}\nz={z0:.1f}–{z1:.1f} m", fontsize=8)
    fig.suptitle(f"{key} — shell-mesh close-ups (true scale)", fontsize=10)
    _legend_kinds(fig, panel_kinds)
    note(fig, "Kernel shell mesh: skin, caps and webs as quads, ribs and tip_closure as polygon cells.")
    _tight(fig, rect=(0, 0.10, 1, 0.92))
    save_fig(fig, key, "closeups", category=FULL_BLADE)
    te_strip = plt.figure(figsize=(16.5, 3.8))
    te_kinds: list[str] = []
    for i, (_k, zc, label) in enumerate(marks, start=1):
        ax = te_strip.add_subplot(1, len(marks), i, projection="3d")
        crop = _strip_window(walls, zc)
        faces, kinds = _wall_faces(crop, geo=geo)
        z0, z1 = crop[0][0], crop[-1][0]
        _draw_walls(ax, faces, kinds, elev=VIEW_TE[0], azim=VIEW_TE[1])
        te_kinds.extend(kinds)
        ax.set_title(f"{label}\nz={z0:.1f}–{z1:.1f} m", fontsize=8)
    te_strip.suptitle(f"{key} — shell-mesh close-ups TE (true scale)", fontsize=10)
    _legend_kinds(te_strip, te_kinds)
    note(te_strip, "Trailing-edge view of the same five landmark windows.")
    _tight(te_strip, rect=(0, 0.10, 1, 0.92))
    save_fig(te_strip, key, "closeups_te", category=FULL_BLADE)
    for name, zc, label in marks:
        crop = _strip_window(walls, zc)
        faces, kinds = _wall_faces(crop, geo=geo)
        z0, z1 = crop[0][0], crop[-1][0]
        one = plt.figure(figsize=(8.5, 6.1))
        ax = one.add_subplot(111, projection="3d")
        _draw_walls(ax, faces, kinds, elev=VIEW_LE[0], azim=VIEW_LE[1])
        ax.set_title(f"{key} — {label}, true scale, z = {z0:.2f}–{z1:.2f} m")
        _legend_kinds(one, kinds)
        note(one, f"{len(faces)} shell-mesh elements (regions + ribs).")
        _tight(one, rect=(0, 0.10, 1, 0.96))
        save_fig(one, key, name, category=REGIONS)
        te = plt.figure(figsize=(8.5, 6.1))
        ax_te = te.add_subplot(111, projection="3d")
        _draw_walls(ax_te, faces, kinds, elev=VIEW_TE[0], azim=VIEW_TE[1])
        ax_te.set_title(f"{key} — {label} TE, true scale, z = {z0:.2f}–{z1:.2f} m")
        _legend_kinds(te, kinds)
        note(te, f"{len(faces)} shell-mesh elements, trailing-edge view.")
        _tight(te, rect=(0, 0.10, 1, 0.96))
        save_fig(te, key, f"{name}_te", category=REGIONS)


def figure_cutaways(key: str, geo: BladeGeometry, walls: list, marks: list) -> None:
    for name, zc, label in marks:
        crop = _strip_window(walls, zc)
        faces, kinds = _wall_faces(crop, geo=geo, skip_suction=True)
        if not faces:
            continue
        z0, z1 = crop[0][0], crop[-1][0]
        fig = plt.figure(figsize=(8.5, 6.1))
        ax = fig.add_subplot(111, projection="3d")
        _draw_walls(ax, faces, kinds, elev=VIEW_LE[0], azim=VIEW_LE[1])
        ax.set_title(f"{key} — {label}, suction skin removed, z = {z0:.2f}–{z1:.2f} m")
        _legend_kinds(fig, kinds)
        note(fig, "Suction skin omitted; camera on the suction side looking onto inner pressure skin.")
        _tight(fig, rect=(0, 0.10, 1, 0.96))
        save_fig(fig, key, name, category=REGION_CUTAWAYS)
        te = plt.figure(figsize=(8.5, 6.1))
        ax_te = te.add_subplot(111, projection="3d")
        _draw_walls(ax_te, faces, kinds, elev=VIEW_TE[0], azim=VIEW_TE[1])
        ax_te.set_title(f"{key} — {label} TE, suction skin removed, z = {z0:.2f}–{z1:.2f} m")
        _legend_kinds(te, kinds)
        note(te, "Same omitted-suction mesh; trailing-edge corner, still looking from the suction side.")
        _tight(te, rect=(0, 0.10, 1, 0.96))
        save_fig(te, key, f"{name}_te", category=REGION_CUTAWAYS)


def _elevation_polys(faces: list[np.ndarray], kinds: list[str], *, depth_sign: float = 1.0):
    kept = []
    for face, kind in zip(faces, kinds):
        arr = np.asarray(face, float)
        if arr.ndim != 2 or arr.shape[1] < 3 or not np.all(np.isfinite(arr)):
            continue
        if float(np.max(np.abs(arr))) > 1.0e6:
            continue
        kept.append((arr, kind))
    faces = [item[0] for item in kept]
    kinds = [item[1] for item in kept]
    polys = [np.column_stack([np.asarray(f, float)[:, 2], np.asarray(f, float)[:, 1]]) for f in faces]
    depth = depth_sign * np.array([float(np.mean(np.asarray(f, float)[:, 0])) for f in faces])
    all_uv = np.vstack(polys) if polys else np.zeros((0, 2))
    span = float(np.ptp(all_uv[:, 0])) if len(all_uv) else 1.0
    cross = float(np.ptp(all_uv[:, 1])) if len(all_uv) else 1.0
    factor = 1.0 if cross < 1e-9 else max(1.0, 0.16 * span / cross)
    mid = float(np.median(all_uv[:, 1])) if len(all_uv) else 0.0
    uv = [p.copy() for p in polys]
    for p in uv:
        p[:, 1] = mid + (p[:, 1] - mid) * factor
    return uv, np.argsort(depth), factor, span, kinds


def _save_elevation(key: str, name: str, faces: list[np.ndarray], kinds: list[str], *,
                    title: str, caption: str, depth_sign: float = 1.0,
                    legend: bool = True) -> None:
    if not faces:
        return
    uv, order, factor, span, kinds = _elevation_polys(faces, kinds, depth_sign=depth_sign)
    if not uv:
        return
    stretched = np.vstack(uv)
    if stretched.size == 0 or not np.all(np.isfinite(stretched)):
        return
    fig_h = 13.0 * float(np.ptp(stretched[:, 1])) / max(span, 1e-6) + (1.35 if legend else 0.55)
    if not np.isfinite(fig_h):
        return
    fig, ax = plt.subplots(figsize=(13.0, max(3.2, fig_h)))
    ax.add_collection(PolyCollection(
        [uv[i] for i in order], facecolors=_face_rgba(kinds, 0.92)[order],
        edgecolors=mesh_edge_rgba(len(order)),
        linewidths=np.asarray(mesh_linewidths(kinds, base=MESH_LW_FLAT))[order],
        rasterized=True,
    ))
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.set_axis_off()
    ax.set_title(title, loc="left", fontsize=10)
    if legend:
        _legend_kinds(fig, kinds)
        _tight(fig, rect=(0, 0.08, 1, 1))
    else:
        _tight(fig, rect=(0, 0.04, 1, 1))
    note(fig, caption)
    save_fig(fig, key, name, category=FULL_BLADE)


def _camera_basis(elev: float, azim: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Screen-right, screen-up, toward-camera axes (matplotlib elev/azim, z vertical)."""
    e, a = np.deg2rad(elev), np.deg2rad(azim)
    toward = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)], float)
    toward /= np.linalg.norm(toward)
    right = np.cross(np.array([0.0, 0.0, 1.0]), toward)
    right /= np.linalg.norm(right)
    up = np.cross(toward, right)
    return right, up, toward


def _save_corner_cutaway(key: str, name: str, faces: list[np.ndarray], kinds: list[str], *,
                         title: str, caption: str, elev: float, azim: float) -> None:
    """Orthographic corner view, cropped to the blade (no 3-D letterboxing)."""
    if not faces:
        return
    right, up, toward = _camera_basis(elev, azim)
    shown, kinds = _finite_span_faces(faces, kinds)
    if not shown:
        return
    raw, depth = [], np.empty(len(shown), float)
    for i, pts in enumerate(shown):
        raw.append(np.column_stack([pts @ right, pts @ up]))
        depth[i] = float(np.mean(pts @ toward))
    z_span = np.array([float(np.mean(p[:, 0])) for p in shown])
    cents = np.array([np.mean(p, axis=0) for p in raw])
    if not np.all(np.isfinite(cents)):
        return
    root = cents[z_span <= z_span.min() + 1e-9].mean(axis=0)
    tip = cents[z_span >= z_span.max() - 1e-9].mean(axis=0)
    axis = tip - root
    ang = float(np.arctan2(axis[1], axis[0]))
    c, s = np.cos(-ang), np.sin(-ang)
    rot = np.array([[c, -s], [s, c]], float)
    uv = [p @ rot.T for p in raw]
    order = np.argsort(depth)
    stacked = np.vstack(uv)
    if stacked.size == 0 or not np.all(np.isfinite(stacked)):
        return
    span_u = float(np.ptp(stacked[:, 0]))
    span_v = float(np.ptp(stacked[:, 1]))
    pad_u, pad_v = 0.015 * span_u, 0.06 * span_v
    fig_w = 14.5
    data_h = fig_w * (span_v + 2.0 * pad_v) / max(span_u + 2.0 * pad_u, 1e-6)
    fig, ax = plt.subplots(figsize=(fig_w, data_h + 0.72))
    ax.add_collection(PolyCollection(
        [uv[i] for i in order], facecolors=_face_rgba(kinds, 0.92)[order],
        edgecolors=mesh_edge_rgba(len(order)),
        linewidths=np.asarray(mesh_linewidths(kinds, base=MESH_LW_FLAT))[order],
        rasterized=True,
    ))
    ax.set_aspect("equal")
    ax.set_xlim(float(stacked[:, 0].min()) - pad_u, float(stacked[:, 0].max()) + pad_u)
    ax.set_ylim(float(stacked[:, 1].min()) - pad_v, float(stacked[:, 1].max()) + pad_v)
    ax.set_axis_off()
    ax.set_title(title, loc="left", fontsize=10)
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.09, top=0.88)
    note(fig, caption)
    save_fig(fig, key, name, category=FULL_BLADE)


def figure_full_cutaway(key: str, faces: list[np.ndarray], kinds: list[str]) -> None:
    """Full-span blade, suction skin omitted, looking down from a corner."""
    note_txt = (
        "suction skin omitted; camera on the suction side looking onto inner pressure skin; "
        "pressure, webs, ribs"
    )
    _save_corner_cutaway(
        key, "cutaway", faces, kinds,
        title=f"{key} — full blade, suction skin removed",
        caption=note_txt, elev=38.0, azim=-52.0,
    )
    _save_corner_cutaway(
        key, "cutaway_te", faces, kinds,
        title=f"{key} — full blade TE, suction skin removed",
        caption=note_txt + "; trailing-edge corner",
        elev=38.0, azim=128.0,
    )


def figure_elevation(key: str, title: str, faces: list[np.ndarray], kinds: list[str]) -> None:
    _, _, factor, _, _ = _elevation_polys(faces, kinds)
    note_txt = "true scale" if factor < 1.05 else f"flapwise drawn at {factor:.0f}×"
    _save_elevation(
        key, "elevation", faces, kinds,
        title=f"{title} — elevation ({note_txt})",
        caption="Kernel shell mesh by region. Catalogue concept on a made-up chord/twist; not a published blade.",
        legend=True,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smoke", action="store_true",
                        help="one catalogue key (CI). Default is the full KEYS gallery.")
    parser.add_argument("--keys", nargs="+", metavar="TOKEN",
                        help="subset of KEYS, e.g. 2D-F-PA-10R 3D-F-LC-10R")
    parser.add_argument("--cutaway-only", action="store_true",
                        help="write full_blade/cutaway.png (and TE twin) only")
    parser.add_argument("--planform-only", action="store_true",
                        help="write planform/axes.png and planform/structure.png only")
    parser.add_argument("--csg-mesh-only", action="store_true",
                        help="write the CSG station panels and trailing-edge close-ups only")
    parser.add_argument("--conformal-maps-only", action="store_true",
                        help="write the flat partition maps, physical quality and reflection diagnostics only")
    args = parser.parse_args(argv)
    keys = list(KEYS)
    if args.smoke:
        keys = ["2D-F-PA-10R"]
    elif args.keys:
        unknown = [k for k in args.keys if k not in KEYS]
        if unknown:
            parser.error(f"unknown key(s) {unknown}; choose from {list(KEYS)}")
        keys = list(args.keys)
    for key in keys:
        geo = build(key)
        marks = _marks(geo)
        print(f"\n{key}  regions={len(geo.region_graph.regions)}  "
              f"webs={len(geo.region_graph.webs)}")
        if args.conformal_maps_only:
            figure_conformal_maps(key, geo, _wall_stations(geo), marks)
            continue
        if args.planform_only:
            figure_planforms(key, key, geo, marks, figures=FIGURES, repo=SCRIPT.parents[2], n=41)
            continue
        if args.csg_mesh_only:
            zs, cuts, _errors = _sample_cuts(geo)
            figure_csg_mesh(key, geo, zs, cuts, figures=FIGURES, repo=SCRIPT.parents[2])
            continue
        if args.cutaway_only:
            walls = _wall_stations(geo)
            if not walls:
                print(f"{key}: no feasible loft stations")
                continue
            print(f"{key}: {len(walls)} loft stations, meshing cutaway", flush=True)
            t0 = time.perf_counter()
            cut_faces, cut_kinds = _wall_faces(walls, geo=geo, skip_suction=True)
            print(f"{key} cutaway: {len(cut_faces)} faces in {time.perf_counter() - t0:.1f}s", flush=True)
            figure_full_cutaway(key, cut_faces, cut_kinds)
            continue
        tidy_legacy_pngs(FIGURES / key)
        figure_sections(key, geo)
        figure_planforms(key, key, geo, marks, figures=FIGURES, repo=SCRIPT.parents[2], n=41)
        walls = _wall_stations(geo)
        if not walls:
            print(f"{key}: no feasible loft stations")
            continue
        figure_conformal_maps(key, geo, walls, marks)
        figure_closeups(key, geo, walls, marks)
        figure_cutaways(key, geo, walls, marks)
        faces, kinds = _wall_faces(walls, geo=geo)
        dump_debug_mesh(FIGURES / key, walls, faces, kinds, label=key, repo=SCRIPT.parents[2], geo=geo,
                        write_samples=False)
        figure_elevation(key, key, faces, kinds)
        cut_faces, cut_kinds = _wall_faces(walls, geo=geo, skip_suction=True)
        dump_debug_mesh(
            FIGURES / key, walls, cut_faces, cut_kinds,
            label=f"{key} cutaway", repo=SCRIPT.parents[2], geo=geo,
            stem="cutaway", write_samples=False,
        )
        figure_full_cutaway(key, cut_faces, cut_kinds)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
