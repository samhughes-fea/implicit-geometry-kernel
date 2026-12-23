"""Section shapes: the airfoil distance field, NACA generators and smooth curves."""

from implicit_geometry_kernel.sdf.shapes.airfoil import AirfoilSDF, chord_stations, resolve_spacing
from implicit_geometry_kernel.sdf.shapes.naca import (
    naca_five_digit_vertices,
    naca_four_digit_thickness,
    naca_four_digit_vertices,
    naca_six_series_vertices,
)
from implicit_geometry_kernel.sdf.shapes.smooth_curve import (
    CurveDistance,
    CurveSampling,
    SmoothCurve,
    distance_hessian,
    line_field,
)

__all__ = [
    "AirfoilSDF",
    "CurveDistance",
    "CurveSampling",
    "SmoothCurve",
    "chord_stations",
    "distance_hessian",
    "line_field",
    "naca_five_digit_vertices",
    "naca_four_digit_thickness",
    "naca_four_digit_vertices",
    "naca_six_series_vertices",
    "resolve_spacing",
]
