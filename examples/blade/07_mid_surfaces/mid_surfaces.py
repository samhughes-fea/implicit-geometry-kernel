"""Write the shell mesh's mid-surfaces next to the OML.

    python examples/blade/07_mid_surfaces/mid_surfaces.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
import numpy as np  # noqa: E402
from _shared.plotting import add_faces_3d, note, panel_colour, plt, save  # noqa: E402
from implicit_geometry_kernel.mesh import shell_mesh, write_mid_surfaces  # noqa: E402


def main():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    blade = BladeGeometry(
        stations,
        "2D-F-LC-0R",
        0.003,
        spar_cap_thickness=0.008,
        shear_web_thickness=0.002,
        web_positions=(0.18, 0.48), pitch_axis=0.3)
    out = Path(__file__).resolve().parent / "figures"
    out.mkdir(exist_ok=True)
    oml = blade.write_oml(out / "oml.stl", n_span=8, n_chord=24)
    mesh = shell_mesh(blade, h=0.25)
    mids = write_mid_surfaces(mesh, out / "mid_surfaces.obj")
    print("wrote", Path(oml).name, "and", Path(mids).name)
    figure(mesh)


def figure(mesh) -> None:
    """The mid-surfaces, one colour per region, with the suction skin left off."""
    nodes = np.asarray(mesh.nodes, float)
    faces, colours = [], []
    for element, name in zip(mesh.elements, mesh.name):
        region = str(name).split(":")[0]
        if "suction" in region:
            continue
        faces.append(nodes[list(element)][:, [2, 0, 1]])  # span along the plot's x
        colours.append(panel_colour(region))
    fig = plt.figure(figsize=(10.0, 4.0))
    ax = fig.add_axes((0.0, 0.05, 1.0, 0.95), projection="3d")
    add_faces_3d(ax, faces, facecolors=colours, edgecolors="#1f2937", linewidths=0.2)
    ax.set_box_aspect((3.0, 1.0, 0.45), zoom=1.5)
    ax.view_init(elev=22, azim=-58)
    ax.locator_params(axis="y", nbins=3)
    ax.locator_params(axis="z", nbins=2)
    ax.set(xlabel="z [m]", ylabel="x [m]", zlabel="y [m]")
    note(fig, f"{len(mesh.elements)} elements; suction skin hidden to show the caps and webs.")
    save(fig, __file__, "mid_surfaces")


if __name__ == "__main__":
    main()
