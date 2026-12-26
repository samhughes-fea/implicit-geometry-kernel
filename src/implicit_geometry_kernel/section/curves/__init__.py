"""Rings and polylines as arrays of points: arc length, nearest point, intersection.

In: arrays of 2-D points and nothing from the rest of ``section``; the modules here
import only the root modules of the kernel (``tolerance``, ``_numeric``). Out: the
closed-ring and open-polyline helpers that the mid-lines, the junctions and the
walls measure with. Second of the twelve directories of ``section`` (decision
0053).
"""

from __future__ import annotations

from implicit_geometry_kernel.section.curves.ring_geometry import (
    MIN_SEGMENT_LENGTH_M,
    arc_polyline_no_wrap,
    arc_polyline_wrap,
    closed_ring_edge_data,
    intersect_open_polylines_2d,
    intersect_open_segments_2d,
    intersect_web_axis_open_polyline_2d,
    merge_sorted_s_values,
    nearest_on_closed_polyline,
    nearest_on_closed_polyline_many,
    normal_2d_ccw,
    open_polyline_min_segment_length,
    open_polyline_prefix_lengths,
    point_to_open_polyline_nearest,
    points_to_open_polyline_distances,
    yz_at_s_on_closed_ring,
)

__all__ = [
    "MIN_SEGMENT_LENGTH_M",
    "arc_polyline_no_wrap",
    "arc_polyline_wrap",
    "closed_ring_edge_data",
    "intersect_open_polylines_2d",
    "intersect_open_segments_2d",
    "intersect_web_axis_open_polyline_2d",
    "merge_sorted_s_values",
    "nearest_on_closed_polyline",
    "nearest_on_closed_polyline_many",
    "normal_2d_ccw",
    "open_polyline_min_segment_length",
    "open_polyline_prefix_lengths",
    "point_to_open_polyline_nearest",
    "points_to_open_polyline_distances",
    "yz_at_s_on_closed_ring",
]
