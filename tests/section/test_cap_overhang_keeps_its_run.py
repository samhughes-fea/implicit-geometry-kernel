"""A cap that runs on past a web's foot keeps that part as cap in the shell graph (BG-207).

The skins are split at a cap's ends. A piece of cap beyond a web's foot that was
shorter than 1 % of the side's length was dropped as a sliver and given to the skin,
though it is cap in the section's own regions: the shell mesh and the thin-walled
section, both built on the graph, lost it. Only a piece shorter than the skin is thick
(within the corner of the junction) is now dropped.
"""

import numpy as np

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

CHORD = 10.0
#: the cap runs past each web by this chord fraction: 4 cm on a 10 m chord, more than the
#: 2 cm skin and less than 1 % of a side (about 10 cm), which the old rule dropped
OVERHANG = 0.004
#: the graph's cap run and the section's cap wall agree to this fraction of the cap
#: width: the run lies on the skin's mid-line and the wall on the cap's, so they differ by
#: the curvature of the half-thickness offset, well below the 4 cm (1.5 %) dropped before
WIDTH_RTOL = 5e-3


def _blade():
    foil = Airfoil.naca4("0024")
    stations = [Station(0.0, CHORD, foil, pitch_axis=0.4), Station(20.0, CHORD, foil, pitch_axis=0.4)]
    return BladeGeometry(
        stations, "2D-F-LC-0R", 0.02,
        spar_cap_thickness=0.05,
        shear_web_thickness=0.03,
        web_positions=(0.25, 0.5),
        cap_windows=((0.25 - OVERHANG, 0.5 + OVERHANG),),
        pitch_axis=0.4,
    )


def _length(points):
    p = np.asarray(points, float)[:, :2]
    return float(np.linalg.norm(np.diff(p, axis=0), axis=1).sum())


def test_the_cap_run_holds_the_part_beyond_each_web():
    cut = _blade().section_at(10.0)
    runs = {r.name: r for r in cut.shell_graph().loop}
    for side in ("suction", "pressure"):
        run = runs[f"spar_cap_{side}_surface"]
        wall = next(w for w in cut.walls_of("cap") if side in w.label)
        x = np.asarray(run.points, float)[:, 0]
        lo, hi = sorted((float(x.min()), float(x.max())))
        # the run reaches past both webs' feet by about the overhang
        assert lo / CHORD + 0.4 < 0.25 - 0.5 * OVERHANG
        assert hi / CHORD + 0.4 > 0.5 + 0.5 * OVERHANG
        # and is the cap wall's own mid-line length
        assert abs(_length(run.points) - float(wall.length)) <= WIDTH_RTOL * float(wall.length)


def test_the_graph_raises_if_a_cap_run_is_shorter_than_its_footprint():
    from dataclasses import replace

    import pytest

    from implicit_geometry_kernel.blade.shell_graph import _check_cap_runs

    cut = _blade().section_at(10.0)
    loop = tuple(cut.shell_graph().loop)
    _check_cap_runs(cut, loop)
    # drop the cap run's overhang and more, as the old rule did, and the check names the cap
    short = tuple(
        replace(r, points=r.points[3:]) if r.name == "spar_cap_suction_surface" else r for r in loop
    )
    with pytest.raises(ValueError, match="spar_cap_suction_surface.*BG-207"):
        _check_cap_runs(cut, short)
