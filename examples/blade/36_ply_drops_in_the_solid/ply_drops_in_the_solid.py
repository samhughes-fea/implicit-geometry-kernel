"""Plies that stop along the span in the layered solid (decision 0050 rule 7, R14 section 3.6).

The geometry's thickness laws thin the skin, the spar caps and the webs over a ramp;
``layered_solid_mesh(..., layers=)`` says which sub-layer of each stops, and where:

- a skin's middle ply (1 mm of 4 mm) and a cap's innermost ply (2 mm of 8 mm): the
  outer mould line stays, the plies inside the one that stops ramp outward onto it;
- the plies on a web's two faces (1 mm each of 6 mm): the web stays on its mid-line
  and both its faces step in.

Each ply's elements end on a face at the drop station. Over the ramp the wedge between
that face and the plies that close on it is left open (the resin pocket), and past the
ramp the plies either side share their nodes.

Checks:

1. every element is valid, and every face is shared by at most two elements;
2. each stopped ply is only in the bays up to its drop station;
3. the ramp bay is short of a full bay by half the stopped plies' volume (the pockets);
4. the bay past the ramp is full again;
5. the webs are as thick as the geometry says, about the same mid-line, before and after.

    python examples/blade/36_ply_drops_in_the_solid/ply_drops_in_the_solid.py
"""

import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import SERIES, note, plt, save  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.mesh import SpanLayer, layered_solid_mesh  # noqa: E402

Z_DROP, RAMP = 1.5, 0.5
ZS = [0.5, 1.0, 1.5, 2.0, 2.5]
SKIN, SKIN_PLY = 0.004, 0.001
CAP, CAP_PLY = 0.008, 0.002
WEB, WEB_PLY = 0.006, 0.001
HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
WEDGE_FACES = ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5))


def ramp(z: float) -> float:
    """0 up to the drop station, 1 past the ramp."""
    return min(max((z - Z_DROP) / RAMP, 0.0), 1.0)


def blade():
    foil = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.0, foil, pitch_axis=0.3), Station(4.0, 1.0, foil, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R",
                         lambda z: SKIN - SKIN_PLY * ramp(z),
                         lambda z: CAP - CAP_PLY * ramp(z),
                         lambda z: WEB - 2.0 * WEB_PLY * ramp(z),
                         pitch_axis=0.3, trailing_edge="pinch")


def span_layers(geo):
    """Three sub-layers of every skin layer, cap and web; the ones that stop have a window."""
    graph = geo.section_at(ZS[0]).shell_graph()
    window = (0.0, Z_DROP)
    layers, stops = {}, {}
    for key in sorted({key for run in graph.loop for key in run.layers if key.startswith("skin_")}):
        layers[key] = [SpanLayer(0.0015), SpanLayer(SKIN_PLY, window), SpanLayer(0.0015)]   # innermost first
        stops[key] = (1,)
    for key in sorted({run.layers[0] for run in graph.loop if run.kind == "cap"}):
        layers[key] = [SpanLayer(CAP_PLY, window), SpanLayer(0.003), SpanLayer(0.003)]
        stops[key] = (0,)
    for run in graph.webs:
        layers[run.name] = [SpanLayer(WEB_PLY, window), SpanLayer(0.004), SpanLayer(WEB_PLY, window)]  # face to face
        stops[run.name] = (0, 2)
    return layers, stops


def faces(mesh):
    for e, (el, kind) in enumerate(zip(mesh.elements, mesh.kinds)):
        for f in (HEX_FACES if kind.startswith("Hex") else WEDGE_FACES):
            yield e, tuple(int(el[i]) for i in f)


def strip(mesh, kind, sub):
    """The elements along the span over one column of section elements through a wall of
    ``kind``, as polygons in (z, distance through the wall in mm) coloured by sub-layer.

    A skin or cap is measured from the outer mould line, a web from its mid-line.
    """
    section = mesh.section
    prefix = {"skin": "skin_", "cap": "spar_cap", "web": "shear_web"}[kind]
    where = "trailing_edge" if kind == "skin" else prefix         # a skin panel away from the webs
    quads = [e for e in range(section.n_elements) if section.layer[e].startswith(prefix)
             and where in section.region[e] and section.kinds[e].startswith("Q")]
    first = quads[len(quads) // 2]
    corners = section.nodes[section.elements[first][:4]]
    centre = corners.mean(axis=0)
    normal = np.asarray(section.normal[first], float)
    tangent = np.asarray(section.tangent[first], float)
    half = 0.5 * float(np.ptp(corners @ tangent))
    column = []
    for e in range(section.n_elements):
        if section.region_kind[e] == "core" or not section.kinds[e].startswith("Q"):
            continue
        c = section.nodes[section.elements[e][:4]].mean(axis=0) - centre
        if abs(float(c @ tangent)) < 0.5 * half and abs(float(c @ normal)) < 0.013:
            column.append(e)
    offsets = np.concatenate([section.nodes[section.elements[e][:4]] @ normal for e in column])
    lo, hi = float(offsets.min()), float(offsets.max())
    outermost = [e for e in column if section.layer[e].startswith("skin_") and section.sublayer[e] == 2]
    flip = kind != "web" and float(np.mean([(section.nodes[section.elements[e][:4]] @ normal).mean()
                                            for e in outermost])) > 0.5 * (lo + hi)
    polys, colours = [], []
    for e3d in np.flatnonzero(np.isin(mesh.section_element, column)):
        nodes = mesh.nodes[np.unique(mesh.elements[e3d][:(8 if mesh.kinds[e3d].startswith("Hex") else 6)])]
        n = nodes[:, :2] @ normal
        n = n - 0.5 * (lo + hi) if kind == "web" else (hi - n if flip else n - lo)
        q = np.unique(np.round(np.column_stack([nodes[:, 2], 1e3 * n]), 9), axis=0)
        c = q.mean(axis=0)
        polys.append(q[np.argsort(np.arctan2(q[:, 1] - c[1], q[:, 0] - c[0]))])
        own = mesh.layer[e3d].startswith(prefix)
        colours.append(SERIES[int(sub[e3d]) % 3] if own else SERIES[3])
    return polys, colours


def main() -> None:
    geo = blade()
    layers, stops = span_layers(geo)
    t0 = time.perf_counter()
    mesh = layered_solid_mesh(geo, h=0.08, zs=ZS, order=1, layers=layers)
    print(f"built in {time.perf_counter() - t0:.0f} s: {mesh.n_nodes} nodes, {mesh.n_elements} elements "
          f"{dict(Counter(mesh.kinds))}, {int(mesh.collapsed.sum())} core wedges with one edge shut")

    # 1 valid and conforming
    volume = mesh.volumes()
    assert float(mesh.min_jacobian().min()) > 0.0 and float(volume.min()) > 0.0
    count = Counter(tuple(sorted(set(f))) for _, f in faces(mesh) if len(set(f)) >= 3)
    assert set(count.values()) <= {1, 2}
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes

    # 2 the stopped plies end at the drop station
    bay = np.asarray(mesh.bay)
    sub = np.asarray(mesh.section.sublayer)[mesh.section_element]
    stopped = np.array([lay in stops and s in stops[lay] for lay, s in zip(mesh.layer, sub)])
    k_drop = ZS.index(Z_DROP)
    assert set(bay[stopped]) == set(range(k_drop))
    print(f"the stopped plies are in bays {sorted(set(int(b) for b in bay[stopped]))} (stations {ZS[:k_drop + 1]})")

    # 3 and 4 volumes
    full = float(volume[bay == 0].sum())
    plies = float(volume[stopped & (bay == k_drop - 1)].sum())
    pocket = full - float(volume[bay == k_drop].sum())
    after = float(volume[bay == k_drop + 1].sum())
    print(f"bay volumes (m3): full {full:.6e}, ramp {full - pocket:.6e}, past the ramp {after:.6e}")
    print(f"pockets {pocket:.4e} m3 = {pocket / plies:.3f} of the stopped plies' {plies:.4e} m3 (half for a linear ramp)")
    assert abs(pocket / plies - 0.5) < 0.01
    assert abs(after / full - 1.0) < 1e-3

    # 5 the webs about their mid-lines
    for name in sorted(run.name for run in geo.section_at(ZS[0]).shell_graph().webs):
        of_web = np.array([r == name for r in mesh.region])
        normal = mesh.e3[np.flatnonzero(of_web)[0]]
        spans = []
        for b, station in ((0, 0), (len(ZS) - 2, len(ZS) - 1)):
            ids = np.unique(np.concatenate([mesh.elements[e] for e in np.flatnonzero(of_web & (bay == b))]))
            off = mesh.nodes[ids[np.asarray(mesh.node_station)[ids] == station]] @ normal
            spans.append((float(off.min()), float(off.max())))
        (a0, b0), (a1, b1) = spans
        assert abs((b0 - a0) - WEB) < 1e-9 and abs((b1 - a1) - (WEB - 2.0 * WEB_PLY)) < 1e-9
        assert abs(0.5 * (a0 + b0) - 0.5 * (a1 + b1)) < 1e-9
        print(f"{name}: {1e3 * (b0 - a0):.3f} mm at z = {ZS[0]}, {1e3 * (b1 - a1):.3f} mm at z = {ZS[-1]}, "
              f"mid-line moved {abs(0.5 * (a0 + b0) - 0.5 * (a1 + b1)):.1e} m")

    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.2), sharex=True)
    titles = {"skin": "Skin: the middle ply stops\nthe outer mould line (at 0) stays",
              "cap": "Cap inside the skin: its innermost ply and the skin's\nmiddle ply stop; the outer mould line (at 0) stays",
              "web": "Web: the plies on both faces stop\nthe mid-line (at 0) stays"}
    for ax, kind in zip(axes, ("skin", "cap", "web")):
        polys, colours = strip(mesh, kind, sub)
        ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="#1f2937", linewidths=0.6))
        ax.axvline(Z_DROP, color="black", lw=0.8, ls="--")
        ax.axvline(Z_DROP + RAMP, color="black", lw=0.8, ls=":")
        ax.set_xlim(ZS[0], ZS[-1])
        low, top = min(float(p[:, 1].min()) for p in polys), max(float(p[:, 1].max()) for p in polys)
        ax.set_ylim(low - 0.06 * (top - low), top + 0.06 * (top - low))
        ax.set_xlabel("z (m)")
        ax.set_title(titles[kind], fontsize=9)
    axes[0].set_ylabel("through the wall (mm)")
    axes[2].set_ylabel("from the mid-line (mm)")
    fig.legend(handles=[Patch(color=SERIES[j], label=f"sub-layer {j}" + (" (innermost; a web's first face)" if j == 0 else ""))
                        for j in range(3)]
               + [Patch(color=SERIES[3], label="the skin outside the cap")],
               ncol=4, loc="lower center", bbox_to_anchor=(0.5, 0.06), frameon=False, fontsize=8)
    fig.subplots_adjust(bottom=0.27, top=0.86, wspace=0.28)
    note(fig, f"Dashed: the drop station, where the ply's elements end on a face. Dotted: the end of the ramp. "
              f"The white wedges are the pockets: {pocket / plies:.2f} of the stopped plies' volume in a bay.")
    save(fig, __file__, "ply_drops_in_the_solid")
    print("all checks passed")


if __name__ == "__main__":
    main()
