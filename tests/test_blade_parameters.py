"""Named blade parameters for shape sensitivities (plan T4 follow-up)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import available_parameters, blade_family, parameter_value, with_parameter
from implicit_geometry_kernel.mesh.shell.morph import node_jacobian
from implicit_geometry_kernel.mesh.shell.shell_mesh import shell_mesh


def _blade(**kw):
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, foil, pitch_axis=0.3)]
    args = dict(spar_cap_thickness=0.008, shear_web_thickness=0.004, pitch_axis=0.3)
    args.update(kw)
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, **args)


def test_parameters_read_and_set_one_input_only():
    geo = _blade()
    names = available_parameters(geo)
    assert {"skin_thickness", "chord[0]", "twist[1]", "offset_y[1]"} <= set(names)
    assert parameter_value(geo, "chord[0]") == 1.0
    assert parameter_value(geo, "twist[-2]") == 5.0
    g = with_parameter(geo, "chord[0]", 1.2)
    assert g.stations[0].chord == 1.2 and g.stations[1].chord == 0.7
    assert geo.stations[0].chord == 1.0  # the original is untouched
    g = with_parameter(geo, "offset_y[1]", 0.05)
    assert g.stations[1].offset == (0.0, 0.05)
    g = with_parameter(geo, "skin_thickness", 0.005)
    assert parameter_value(g, "skin_thickness") == 0.005
    assert parameter_value(g, "spar_cap_thickness") == 0.008


def test_with_inputs_rebuilds_the_same_blade_and_refuses_unknown_arguments():
    geo = _blade()
    same = geo.with_inputs()
    a = [np.asarray(r.points, float) for r in geo.section_at(1.0).shell_graph().loop]
    b = [np.asarray(r.points, float) for r in same.section_at(1.0).shell_graph().loop]
    assert len(a) == len(b) and all(np.array_equal(x, y) for x, y in zip(a, b))
    assert [s.chord for s in same.stations] == [s.chord for s in geo.stations]
    with pytest.raises(TypeError):
        geo.with_inputs(not_an_argument=1.0)


def test_unknown_or_ambiguous_parameters_are_refused():
    geo = _blade(chord=lambda z: 1.0 - 0.075 * z)
    with pytest.raises(ValueError, match="overridden"):
        parameter_value(geo, "chord[0]")
    assert "chord[0]" not in available_parameters(geo)
    with pytest.raises(ValueError, match="unknown"):
        parameter_value(geo, "span")
    with pytest.raises(ValueError, match="no station"):
        parameter_value(geo, "twist[5]")
    per_web = _blade(shear_web_thickness=[0.004, 0.005])
    with pytest.raises(ValueError, match="one number"):
        blade_family(per_web, "shear_web_thickness")


def test_skin_mid_surface_moves_half_the_thickness_change():
    geo = _blade()
    mesh = shell_mesh(geo, h=0.2, method="partition")
    jac = node_jacobian(mesh, blade_family(geo, "skin_thickness"), 0.004, dp=1e-5)
    skin = [i for i, s in enumerate(mesh.surface) if s == "skin"]
    on = sorted({k for i in skin for k in mesh.elements[i]})
    # the mid-surface is t/2 inside the outer mould line; it moves further near the trailing edge
    assert np.median(np.linalg.norm(jac[on], axis=1)) == pytest.approx(0.5, rel=0.05)  # R13.3: geometric part, median


def test_with_parameter_keeps_each_span_law_kind():
    """BG-117: a step in a station value never flips a law between PCHIP and linear."""
    foil = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, foil, twist=8.0, pitch_axis=0.3), Station(2.0, 1.0, foil, twist=4.0, pitch_axis=0.3),
                Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.3)
    assert geo.span_law_interp == {"chord": "linear", "twist": "pchip"}
    # built afresh, the moved knots fail the sampling check and auto picks linear
    moved = [Station(s.z, s.chord, foil, twist=5.0 if i == 1 else s.twist, pitch_axis=0.3) for i, s in enumerate(stations)]
    assert BladeGeometry(moved, "0A-LC-0R", 0.004, pitch_axis=0.3).span_law_interp["twist"] == "linear"
    rates = []
    for step in (1e-3, 1e-2, 1e-1, 1.0):
        up, down = with_parameter(geo, "twist[1]", 4.0 + step), with_parameter(geo, "twist[1]", 4.0 - step)
        assert up.span_law_interp == down.span_law_interp == geo.span_law_interp
        assert up.span_interp == geo.span_interp
        rates.append((up.section_at(0.96).twist - down.section_at(0.96).twist) / (2 * step))
    # twist at z = 0.96 m is smooth in the parameter: one rate at every step size
    np.testing.assert_allclose(rates, rates[0], rtol=2e-2)
    far = with_parameter(geo, "twist[1]", 5.0)
    assert [r.ok for r in far.span_sampling_reports] == [False]  # built, and reported
    # the choice carries through a second step and through the recorded inputs
    again = with_parameter(far, "chord[1]", 1.01)
    assert again.span_law_interp == geo.span_law_interp
    assert type(far)(**far.inputs).span_law_interp == geo.span_law_interp


def test_span_interp_mapping_is_checked():
    foil = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, foil, pitch_axis=0.3), Station(4.0, 0.7, foil, pitch_axis=0.3)]
    with pytest.raises(ValueError, match="'twist' as 'quadratic'"):
        BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.3, span_interp={"twist": "quadratic"})
