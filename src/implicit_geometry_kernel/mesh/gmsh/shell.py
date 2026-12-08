"""Web-foot check on the authored templates (no Gmsh call).

The Gmsh mesh of the old template strips (``mesh_shell``, ``write_shell_msh``)
went in 0.9.9 with the ruled-strip mesher; :func:`~implicit_geometry_kernel.mesh.gmsh.mesh_partitions`
is the Gmsh benchmark.
"""

from __future__ import annotations

import numpy as np

from implicit_geometry_kernel.blade.topology import (
    sample_region_polylines,
    section_cut_near,
    templates_along,
)
from implicit_geometry_kernel.extract.curves import locate_shell_vertex


def _stations(geo, zs, n_chord: int):
    tpls = templates_along(geo, zs, n_chord=n_chord)
    walls = []
    for tmpl in tpls:
        cut = section_cut_near(geo, tmpl.z)
        if cut is None:
            continue
        samples = sample_region_polylines(cut, cut.shell_graph(), tmpl, geo.region_graph)
        if samples:
            walls.append((float(tmpl.z), tmpl, samples, cut))
    return walls


def junction_web_errors(geo, zs, *, n_chord: int = 8) -> float:
    """Max distance from a web-foot vertex to the sampled web end, / chord."""
    walls = _stations(geo, zs, n_chord)
    worst = 0.0
    for z, tmpl, samples, cut in walls:
        chord = max(float(cut.chord), 1e-9)
        for web in tmpl.webs:
            if web.name not in samples:
                continue
            ends = np.asarray(samples[web.name], float)
            for vid, end in ((web.suction, ends[0]), (web.pressure, ends[-1])):
                loc = locate_shell_vertex(geo, vid, [z], n_chord=n_chord)
                if len(loc):
                    worst = max(worst, float(np.linalg.norm(loc[0] - end[:3])) / chord)
    return worst
