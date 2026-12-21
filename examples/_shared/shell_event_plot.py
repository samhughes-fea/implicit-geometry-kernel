"""Comparison of baseline and event-local shell layouts in the physical seam chart."""

from collections import Counter

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


def plot_trial(
    path, mesh, section, old, uv, control, harmonic, new, graph, groups, slabs, *, contact=None, attachments=None
):
    def colour(name):
        if "suction" in name:
            return "#8dbac9"
        if "pressure" in name:
            return "#99b799"
        return "#edd5a1"

    def convert(points):
        return [(z, section(z).lo + q * section(z).width) for z, q in points]

    fig, axes = plt.subplots(
        3 if contact else 2, 3, figsize=(14, 10 if contact else 7), layout="constrained", sharey="row"
    )
    existing = [mesh.elements[i] for i in old]
    colours = [colour(mesh.partition[i]) for i in old]
    trial_colours = [colour(owner[0]) for owner, cells in zip(graph.owners, groups) for _ in cells]
    uses = Counter(abs(i) for face in graph.faces for i in face)
    transverse = [convert(line) for i, line in enumerate(graph.lines, 1) if uses[i] == 2 and line[0][0] == line[-1][0]]
    z0 = slabs[0][0][0]
    z1 = slabs[-1][0][-1]
    ends = [zs[-1] for zs, secs in slabs[:-1] if len(secs[-1].bands) > 1]
    zoom = min(ends, default=z1)
    for j, (layout, cells, cols, title) in enumerate(
        (
            (uv, existing, colours, "Original mesh"),
            (control, new, trial_colours, "Local layout"),
            (harmonic, new, trial_colours, "Same counts, harmonic placement"),
        )
    ):
        polygons = [convert([layout[n] for n in c]) for c in cells]
        for i, ax in enumerate(axes[:2, j]):
            ax.add_collection(PolyCollection(polygons, facecolors=cols, edgecolors="#303637", linewidths=0.7))
            for zs, secs in slabs:
                for k in range(len(secs[0].bands) - 1):
                    arcs = [s.lo + s.bands[k][1] * s.width for s in secs]
                    ax.plot(zs, arcs, color="#a12059", lw=1.3, ls="--")
            for trace in transverse:
                ax.plot(*zip(*trace), color="#a12059", lw=1.3, ls="--")
            if contact is not None:
                zc, arc = convert([contact.uv])[0]
                ax.plot(zc, arc, "o", color="#be3b1c", ms=4)
            ax.axhline(0, lw=0.6, color="#5b5b5b")
            ax.set_xlim((z0, z1) if i == 0 else (z0, min(z1, z0 + max(2 * (zoom - z0), 0.005 * (z1 - z0)))))
            ax.autoscale_view(scalex=False)
            ax.ticklabel_format(axis="x", useOffset=False)
            ax.tick_params(axis="x", labelrotation=15)
        axes[0, j].set_title(title)
        axes[1, j].set_xlabel("Span z [m]")
    if contact is not None:
        # Unfold the two adjoining sheets along the common edge. Signed transverse
        # distance here is measured from the local web foot, not from the TE seam.
        for j, ax in enumerate(axes[2]):
            for i, repaired in attachments.items():
                sign = -1 if mesh.surface[i] == "web" else 1
                cells = repaired if j else [mesh.elements[i]]
                polys = []
                for cell in cells:
                    xyz = [contact.xyz if n == contact.node else mesh.nodes[n] for n in cell]
                    polys.append(
                        [
                            (p[2], sign * np.linalg.norm(p[:2] - section(float(p[2])).point(contact.uv[1])[:2]))
                            for p in xyz
                        ]
                    )
                ax.add_collection(
                    PolyCollection(
                        polys, facecolors="#abb4d0" if sign < 0 else "#99b799", edgecolors="#303637", linewidths=0.9
                    )
                )
            ax.plot(contact.uv[0], 0, "o", color="#be3b1c", ms=4)
            ax.autoscale_view()
            ax.ticklabel_format(axis="x", useOffset=False)
            ax.set_xlabel("Span z [m]")
        axes[2, 0].set_ylabel("Distance from foot [m]\nweb (-), forward skin (+)")
    axes[0, 0].set_ylabel("Signed arc from TE [m]")
    axes[1, 0].set_ylabel("Inboard detail [m]")
    fig.legend(
        handles=[
            Patch(color=c, label=n)
            for n, c in (("SS cap/skin", "#8dbac9"), ("PS cap/skin", "#99b799"), ("Closure", "#edd5a1"))
        ]
        + [Line2D([], [], color="#a12059", ls="--", label="Measured owner boundary")],
        loc="outside upper center",
        ncol=4,
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
