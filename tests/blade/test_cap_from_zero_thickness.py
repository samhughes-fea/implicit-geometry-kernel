"""A section whose cap is nearly zero thick is cut in bounded work (BG-283)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.provenance import capture_events
from implicit_geometry_kernel.section.assembly import cap_feasibility
from implicit_geometry_kernel.section.assembly.cap_feasibility import default_camber_clip_n_samples


def test_the_sample_count_is_bounded_and_unchanged_at_real_sizes():
    """Numerics: the bound is far above any count a section built at its own size asks for."""
    assert default_camber_clip_n_samples(0.0, 1.0e9) == 4096
    for band in (0.1, 1.0, 10.0):
        assert default_camber_clip_n_samples(0.0, band) == max(33, int(np.ceil(np.sqrt(0.04042368 * band / 1e-6))))


def test_a_cut_beside_the_place_where_the_cap_starts_keeps_its_cap(monkeypatch):
    """Numerics: the cap grows from nothing at the root, so a cut close to it is built many times larger."""
    foil = Airfoil.naca4("0018")

    def cap(z):
        """Width of the caps on the skin and their area at ``z``, and the events of the cut that name the limit."""
        blade = BladeGeometry([Station(0.0, 2.0, foil), Station(4.0, 2.0, foil)], "2D-F-LC-0R", 0.004,
                              spar_cap_thickness=lambda at: 0.005 * at, shear_web_thickness=0.004, pitch_axis=0.3)
        with capture_events() as events:
            section = blade.section_at(z)
        runs = [r for r in section.shell_graph(include_solids=False).loop if r.name.startswith("spar_cap")]
        width = [float(np.linalg.norm(np.diff(np.asarray(r.points)[:, :2], axis=0), axis=1).sum()) for r in runs]
        area = sum(w * 2.0 * r.eccentricity_m for w, r in zip(width, runs))
        return sum(width), area, [e for e in events if "the most taken" in e.message]

    width, area, limited = cap(1e-3)  # a thousand times larger
    assert limited and all(e.kind == "clamp" and e.data["samples"] == 4096 for e in limited)
    error = max(e.data["chord_error"] for e in limited) / 1000.0  # metres, scaled back
    assert error < 1e-8
    assert area == pytest.approx(0.005 * 1e-3 * width, rel=1e-9)
    monkeypatch.setattr(cap_feasibility, "_CAMBER_CLIP_N_MAX", 10**6)
    full_width, full_area, none = cap(1e-3)
    assert not none
    assert abs(width - full_width) <= error and abs(area - full_area) <= 0.005 * 1e-3 * error
    monkeypatch.undo()
    hair, _area, limited = cap(1e-6)
    assert limited and abs(hair - width) < 1e-4 * width  # R3.1
