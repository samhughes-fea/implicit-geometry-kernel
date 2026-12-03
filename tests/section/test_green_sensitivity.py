"""Section-property sensitivities through clipped labels (Hadamard on tagged boundaries, R7.21)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, resolve_system_type
from implicit_geometry_kernel.section.properties.green import (
    green_section_properties,
    section_property_sensitivity,
)
from implicit_geometry_kernel.section.spec import SectionGeometry, SectionOptions, SectionSpec

BASE = dict(skin_thickness=0.008, spar_cap_thickness=0.03, shear_web_thickness=0.015, twist_rad=0.1)
AF = Airfoil.naca4("2418").to_sdf(chord=2.0, n=161, spacing="uniform")


def _section_at(name):
    def build(value):
        kw = dict(BASE)
        kw[name] = value
        spec = SectionSpec.from_kwargs(resolve_system_type("2D-F-LC-0R"), AF, **kw)
        return SectionGeometry(spec, SectionOptions(outputs=())).execute().get_results().section
    return build


@pytest.mark.parametrize("name", ["skin_thickness", "spar_cap_thickness", "shear_web_thickness"])
def test_hadamard_matches_central_differences_of_the_green_backend(name):
    build = _section_at(name)
    p, h = BASE[name], 1e-5
    d = section_property_sensitivity(build, p)
    plus, _ = green_section_properties(build(p + h))
    minus, _ = green_section_properties(build(p - h))
    fd = {k: {q: (plus[k][q] - minus[k][q]) / (2 * h) for q in d[k]} for k in d}
    assert set(d) == set(plus)
    scale = {q: max(abs(fd[k][q]) for k in fd) for q in ("area", "cx", "cy", "Ixx", "Iyy", "Ixy")}
    scale["I"] = max(scale["Ixx"], scale["Iyy"])
    for k in d:
        for q in ("area", "Ixx", "Iyy", "Ixy"):
            s = scale["area"] if q == "area" else scale["I"]
            assert abs(d[k][q] - fd[k][q]) <= 2e-3 * s, (k, q, d[k][q], fd[k][q])
        for q in ("cx", "cy"):
            assert abs(d[k][q] - fd[k][q]) <= 0.05 * max(scale["cx"], scale["cy"]), (k, q, d[k][q], fd[k][q])


def test_twist_sensitivity_matches_central_differences():
    build = _section_at("twist_rad")
    p, h = BASE["twist_rad"], 1e-5
    d = section_property_sensitivity(build, p)
    plus, _ = green_section_properties(build(p + h))
    minus, _ = green_section_properties(build(p - h))
    here, _ = green_section_properties(build(p))
    for k, dk in d.items():
        fd = {q: (plus[k][q] - minus[k][q]) / (2 * h) for q in dk}
        a = here[k]
        # a turn moves the boundary tangentially almost everywhere, so the area
        # derivative is a small difference of the cut ends' motion
        assert abs(dk["area"] - fd["area"]) <= 2e-2 * a["area"], k
        for q in ("Ixx", "Iyy", "Ixy"):
            assert abs(dk[q] - fd[q]) <= 2e-2 * (a["Ixx"] + a["Iyy"]), (k, q)
        for q in ("cx", "cy"):
            assert abs(dk[q] - fd[q]) <= 1e-2 * np.hypot(a["cx"], a["cy"]) + 1e-4, (k, q)
