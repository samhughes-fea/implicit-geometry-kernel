"""Shell node parameters at the mesh's last station after a topology event (BG-110, decision 0038)."""

import numpy as np

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import node_parameters, column_shell_mesh


def test_skin_nodes_keep_their_loop_host_when_the_mesh_ends_after_a_web_does():
    """The last station's skin elements are named from the bay below, where a web still was.

    Those names are gone from the last station's graph, or name another run there. The
    nodes must still get the loop as host and the arc position a longer mesh gives them.
    """
    af = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, af, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, af, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "3A-CN-LE-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.3, trailing_edge="pinch")
    zs = [2.8, 3.0, 3.2]
    assert len(geo.section_at(3.0).shell_graph().webs) == 3 and len(geo.section_at(3.2).shell_graph().webs) == 2
    # the same columns at every station, so the two meshes' last rows hold the same nodes
    short = column_shell_mesh(geo, h=0.1, zs=zs)
    longer = column_shell_mesh(geo, h=0.1, zs=[*zs, 3.4])
    host_s, arc_s = node_parameters(short, geo)
    host_l, arc_l = node_parameters(longer, geo)
    last_s = np.flatnonzero(np.isclose(short.nodes[:, 2], 3.2))
    last_l = np.flatnonzero(np.isclose(longer.nodes[:, 2], 3.2))
    assert len(last_s) == len(last_l)
    length = max(v[1] for k, v in geo.section_at(3.2).shell_graph().arc_intervals().items() if "skin" in k)
    for i in last_s:
        j = last_l[int(np.argmin(np.linalg.norm(longer.nodes[last_l] - short.nodes[i], axis=1)))]
        assert host_s[i] == host_l[j] != ""
        d = abs(arc_s[i] - arc_l[j])
        assert min(d, length - d) < 1e-9  # the loop's start and end are one point
