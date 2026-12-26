"""The end of a web in the layered solid (decision 0050 rule 7, R14 section 3.6).

A five-web blade tapers until the cavity at the aft web closes and the web ends, near
z = 1.946 m. The spar caps change there at one station: before it they reach the aft web
and the section's feasibility clamp has thinned them to a sliver; past it the part
between the last two webs is gone and the rest is at its 8 mm again. No ramp joins a
step like that, so ``layered_solid_mesh`` meshes both sections on one set of lines at
the first station past the event. The two sides share every node there; nothing is tied.

Checks:

1. every element is valid, every face is shared by at most two elements, and no two
   nodes share a place;
2. five webs are in the bay before the event's station, four from it on;
3. the mesh's record says the event: for each cap, where it is, the station it was moved
   to and the sliver that closes there;
4. away from the event's bay each cap has the volume its sections give;
5. in the event's bay the thin cap closes on the station (half its section times the bay).

    python examples/blade/37_web_end_in_the_solid/web_end_in_the_solid.py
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
from implicit_geometry_kernel.blade import solid_regions  # noqa: E402
from implicit_geometry_kernel.mesh import layered_solid_mesh  # noqa: E402

ZS = [1.8, 1.9, 1.96, 2.1]
CAP = 0.008
CAPS = ("spar_cap_suction_surface", "spar_cap_pressure_surface")
COLOUR = {"skin": SERIES[0], "cap": SERIES[1], "web": SERIES[2], "core": "#e9e7e1", "trailing_edge_bond": SERIES[3]}
HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
WEDGE_FACES = ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5))


def blade():
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "5D-F-LE-0R", 0.004, spar_cap_thickness=CAP, shear_web_thickness=0.004,
                         pitch_axis=0.3, trailing_edge="pinch")


def cap_areas(geo, z: float) -> dict[str, float]:
    """Each cap's area in the section at ``z``."""
    out: Counter = Counter()
    for region in solid_regions(geo.section_at(z)):
        for key, share in region.partials:
            out[key] += share.area
    return {key: out[key] for key in CAPS}


def kind_of(mesh, e: int) -> str:
    """The colour's kind: the layer's where the element is a wall's, the region's elsewhere."""
    if mesh.region_kind[e] in ("skin", "cap"):
        return "cap" if mesh.layer[e].startswith("spar_cap") else "skin"
    return mesh.region_kind[e]


def station_face(mesh, bay: int, station: int):
    """The faces the elements of ``bay`` have on ``station``, as polygons in the section plane."""
    at = np.asarray(mesh.node_station)
    polys, colours = [], []
    for e in np.flatnonzero(np.asarray(mesh.bay) == bay):
        corners = mesh.elements[e][:(8 if mesh.kinds[e].startswith("Hex") else 6)]
        ids = list(dict.fromkeys(int(i) for i in corners if at[i] == station))
        if len(ids) < 3:
            continue
        q = mesh.nodes[ids][:, :2]
        c = q.mean(axis=0)
        polys.append(q[np.argsort(np.arctan2(q[:, 1] - c[1], q[:, 0] - c[0]))])
        colours.append(COLOUR.get(kind_of(mesh, e), SERIES[4]))
    return polys, colours


def main() -> None:
    geo = blade()
    t0 = time.perf_counter()
    mesh = layered_solid_mesh(geo, h=0.06, zs=ZS, order=1)
    print(f"built in {time.perf_counter() - t0:.0f} s: {mesh.n_nodes} nodes, {mesh.n_elements} elements {dict(Counter(mesh.kinds))}")

    # 1 valid and conforming
    volume = mesh.volumes()
    assert float(mesh.min_jacobian().min()) > 0.0 and float(volume.min()) > 0.0
    count: Counter = Counter()
    for el, kind in zip(mesh.elements, mesh.kinds):
        for f in (HEX_FACES if kind.startswith("Hex") else WEDGE_FACES):
            face = {int(el[i]) for i in f}
            if len(face) >= 3:
                count[tuple(sorted(face))] += 1
    assert set(count.values()) <= {1, 2}
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes

    # 2 the webs in each bay
    bay = np.asarray(mesh.bay)
    webs = [sorted({r for r, kind, k in zip(mesh.region, mesh.region_kind, bay) if kind == "web" and k == b})
            for b in range(len(ZS) - 1)]
    assert [len(w) for w in webs] == [5, 4, 4] and set(webs[1]) < set(webs[0])
    ended = next(w for w in webs[0] if w not in webs[1])
    print(f"webs in the bays: {[len(w) for w in webs]}; {ended} ends")

    # 3 the event on the record
    events = [e["data"] for e in mesh.provenance()["events"] if e["kind"] == "clamp" and "sliver_m" in e["data"]]
    assert sorted(e["layer"] for e in events) == sorted(CAPS)
    for e in events:
        assert e["z_station"] == ZS[2] and ZS[1] < e["z_event"] < ZS[2] and 0.0 < e["sliver_m"] < 0.1 * CAP
        print(f"{e['layer']}: event at z = {e['z_event']:.4f} m, joined on the station z = {e['z_station']} "
              f"({1e3 * e['moved_m']:.1f} mm on), sliver {1e3 * e['sliver_m']:.2f} mm")

    # 4 and 5 the caps' volumes
    exact = [cap_areas(geo, z) for z in ZS]
    dz = np.diff(ZS)
    worst = 0.0
    for key in CAPS:
        cap = [float(volume[(np.asarray(mesh.layer) == key) & (bay == b)].sum()) for b in range(len(ZS) - 1)]
        for b in (0, 2):
            worst = max(worst, abs(cap[b] / (0.5 * (exact[b][key] + exact[b + 1][key]) * dz[b]) - 1.0))
        closing = cap[1] / (exact[1][key] * dz[1])
        assert abs(closing - 0.5) < 0.005
        print(f"{key}: section area {1e6 * exact[1][key]:.0f} mm2 at z = {ZS[1]}, {1e6 * exact[2][key]:.0f} mm2 at z = {ZS[2]}; "
              f"in the event's bay it has {closing:.3f} of its section times the bay")
    assert worst < 2e-3
    print(f"caps away from the event's bay: within {worst:.1e} of their sections' volumes")

    fig, axes = plt.subplots(2, 2, figsize=(12.5, 6.4), gridspec_kw={"width_ratios": [2.2, 1.0]})
    centre = None
    for row, (b, station, title) in enumerate(((0, 1, f"z = {ZS[1]} m, before: five webs, the caps reach the aft web, thinned by the clamp"),
                                               (2, 2, f"z = {ZS[2]} m, the event's station: four webs, the caps at 8 mm up to the fourth"))):
        polys, colours = station_face(mesh, b, station)
        if centre is None:
            ids = np.unique(np.concatenate([mesh.elements[e] for e in np.flatnonzero(np.asarray(mesh.region) == ended)]))
            centre = mesh.nodes[ids][:, :2].mean(axis=0)
        for ax, zoom in zip(axes[row], (False, True)):
            ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="#1f2937", linewidths=0.5 if zoom else 0.25))
            ax.set_aspect("equal")
            if zoom:
                ax.set_xlim(centre[0] - 0.09, centre[0] + 0.05)
                ax.set_ylim(centre[1] - 0.05, centre[1] + 0.05)
                ax.set_title("about the aft web's place", fontsize=9)
            else:
                ax.autoscale_view()
                ax.set_title(title, fontsize=9)
            ax.set_xticks([])
            ax.set_yticks([])
    fig.legend(handles=[Patch(color=COLOUR[k], label=k.replace("_", " ")) for k in ("skin", "cap", "web", "core")],
               ncol=4, loc="lower center", bbox_to_anchor=(0.5, 0.05), frameon=False, fontsize=8)
    fig.subplots_adjust(bottom=0.14, top=0.93, hspace=0.22, wspace=0.05)
    note(fig, "The same lines are in both sections: where a web or a cap's part is gone, its elements are the core's. "
              "Every node of the event's station is shared by the bays either side.")
    save(fig, __file__, "web_end_in_the_solid")
    print("all checks passed")


if __name__ == "__main__":
    main()
