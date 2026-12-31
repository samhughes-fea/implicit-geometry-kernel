"""BG-340: an element's wall is the section's half-way along its bay, so a wall that tapers is not one-sidedly off."""
from __future__ import annotations

from functools import lru_cache

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import assign_layer_extents, shell_mesh
from implicit_geometry_kernel.structure import LayerExtent, TableLaw

SPAN, CHORD = 4.0, 2.0
CAP = TableLaw([0.0, 1.2, 2.8, SPAN], [0.005, 0.005, 0.03, 0.03])
SKIN = TableLaw([0.0, 1.2, 2.8, SPAN], [0.02, 0.02, 0.005, 0.005])
WEB = TableLaw([0.0, SPAN], [0.02, 0.004])


@lru_cache(maxsize=1)
def _built():
    """An elliptic blade whose cap grows, whose skin thins in the middle and whose webs thin all the way."""
    foil = Airfoil.ellipse(0.4)
    geo = BladeGeometry([Station(z, CHORD, foil, pitch_axis=0.5) for z in (0.0, SPAN)], "2D-F-LC-0R", SKIN,
                        spar_cap_thickness=CAP, shear_web_thickness=WEB, web_positions=(0.35, 0.60), pitch_axis=0.5,
                        cap_windows=(np.array([0.0, SPAN]), np.array([[0.45, 0.65], [0.45, 0.65]])))
    return geo, shell_mesh(geo, h=0.4, zs=[float(z) for z in np.linspace(0.0, SPAN, 21)])  # rows where the laws bend


def _mean(law, z0: float, z1: float) -> float:
    """The mean of a gauge between two rows with no bend of it between them: the trapezoid is exact."""
    return 0.5 * (float(law(z0)) + float(law(z1)))


def test_a_tapering_wall_has_its_mean_gauge_in_every_bay():
    """Each wall layer against its own law integrated over the element's bay, so no material is lost or gained.

    The laws run straight between the rows, so the reference is exact and the tolerance is rounding. Read at the
    bay's root row a cap of 5 to 30 mm was up to 1.6 mm out in each bay, always too thin.
    """
    _geo, mesh = _built()
    seen = set()
    for i, surface in enumerate(mesh.surface):
        if surface not in ("skin", "web"):
            continue
        for key, t in zip(mesh.layers[i], mesh.layer_thicknesses[i]):
            kind, law = next((k, w) for k, w in (("spar_cap", CAP), ("shear_web", WEB), ("skin", SKIN)) if key.startswith(k))
            seen.add(kind)
            assert float(t) == pytest.approx(_mean(law, mesh.z0[i], mesh.z1[i]), rel=1e-9), (key, mesh.z0[i])
    assert seen == {"spar_cap", "shear_web", "skin"}


def test_every_wall_field_is_the_partitions_half_way_along_the_bay():
    geo, mesh = _built()
    runs: dict[float, dict] = {}
    for i, surface in enumerate(mesh.surface):
        if surface not in ("skin", "web"):
            assert mesh.wall_z[i] == mesh.owner_z[i]
            continue
        z = mesh.wall_z[i]
        assert z == 0.5 * (mesh.z0[i] + mesh.z1[i])
        assert mesh.owner_z[i] == mesh.z0[i]
        if z not in runs:
            graph = geo.section_at(z).shell_graph()
            runs[z] = {r.name: r for r in (*graph.loop, *graph.webs)}
        run = runs[z][mesh.partition[i]]
        assert mesh.thickness[i] == pytest.approx(run.thickness, abs=1e-12)
        assert mesh.eccentricity[i] == pytest.approx(run.eccentricity_m, abs=1e-12)
        assert mesh.layers[i] == tuple(run.layers)
        assert mesh.layer_thicknesses[i] == pytest.approx(tuple(run.layer_thicknesses_m), abs=1e-12)


def test_the_wall_agrees_with_a_layer_of_the_same_gauge():
    """A web's own wall and a layer extent with the web's own law are read at one place."""
    geo, mesh = _built()
    extent = LayerExtent("w", "shear_web_0", (0.0, 1.0), WEB, layer="w")
    laid = assign_layer_extents(mesh, geo, [extent])
    web = [i for i, p in enumerate(mesh.partition) if p == "shear_web_0" and len(mesh.elements[i]) == 4
           and np.ptp(np.unique(np.round(np.asarray(mesh.nodes)[list(mesh.elements[i]), 2], 9)))
           == pytest.approx(mesh.z1[i] - mesh.z0[i])]
    assert web
    for i in web:
        assert sum(laid.layer_thicknesses[i]) == pytest.approx(float(mesh.thickness[i]), rel=1e-9)


def test_the_checks_flag_a_wall_read_outside_the_bay():
    from dataclasses import replace

    from implicit_geometry_kernel.mesh.shell.invariants import check_shell_mesh

    _geo, mesh = _built()
    assert not [m for m in check_shell_mesh(mesh) if "wall" in m]
    bad = list(mesh.wall_z)
    bad[0] = mesh.z1[0] + 1.0
    assert any("outside their bay" in m for m in check_shell_mesh(replace(mesh, wall_z=tuple(bad))))
    assert any("wall_z has" in m for m in check_shell_mesh(replace(mesh, wall_z=mesh.wall_z[:-1])))
