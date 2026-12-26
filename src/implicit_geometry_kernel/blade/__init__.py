"""Blades and wings: airfoils, spanwise stations, lofting and cut sections."""

from implicit_geometry_kernel._deprecation import deprecated_exports
from implicit_geometry_kernel.blade.airfoil import Airfoil
from implicit_geometry_kernel.blade.concepts import (
    BladeConcept,
    SpanwiseScheme,
    read_planform_csv,
    write_windio,
)
from implicit_geometry_kernel.blade.cut import CellPolygon, SectionCut, SectionWall
from implicit_geometry_kernel.blade.feasibility import (
    FeasibilityMargin,
    FeasibilityMargins,
    check_feasible,
    feasibility_along_span,
    feasibility_margins,
    inscribed_radius,
)
from implicit_geometry_kernel.blade.outline import OmlArea, chord_point, oml_area
from implicit_geometry_kernel.blade.trailing_edge import (
    TrailingEdgeMeasures,
    trailing_edge_crossings,
    trailing_edge_measures,
    trailing_edge_measures_of_surfaces,
)
from implicit_geometry_kernel.blade.loft import BladeGeometry, SectionSample, SpanTable, Thickness, section_at
from implicit_geometry_kernel.blade.shell_graph import (
    MidSegment,
    MidSurface,
    PartitionEdge,
    ShellGraph,
    ShellRun,
    TopologyDiff,
    TopologyEvent,
    partition_edge_curve,
    shell_graph,
    shell_strips_from_graph,
    topology_diff,
    topology_events,
    topology_signature,
)
from implicit_geometry_kernel.blade.digest import geometry_digest
from implicit_geometry_kernel.blade.joints import JointAngles, joint_angles, joint_issues
from implicit_geometry_kernel.blade.foot_bands import FOOT_BAND_KINDS, foot_sub_partitions
from implicit_geometry_kernel.blade.field import (
    BladeField,
    FieldDerivative,
    FieldEvent,
    FieldLocation,
    FieldReport,
    RunCurve,
)
from implicit_geometry_kernel.blade.probe import (
    SECTION_JET_VERSION,
    JetCell,
    JetRegion,
    JetPlacement,
    JetProvenance,
    JetRates,
    JetRun,
    RunRates,
    JetTopology,
    PointRecord,
    SectionJet,
    probe,
)
from implicit_geometry_kernel.blade.cut_layers import CutLayerAssignment, PointLayers, point_layers
from implicit_geometry_kernel.blade.solid_regions import SolidRegion, solid_regions
from implicit_geometry_kernel.blade.hosts import host_width, resolve_insets
from implicit_geometry_kernel.blade.skeleton import (
    SectionSkeleton,
    SkeletonCurve,
    SkeletonNode,
    blade_skeleton,
    run_t,
    section_skeleton,
)
from implicit_geometry_kernel.blade.topology import (
    Anchor,
    Region,
    ShellTopologyTemplate,
    WallBranch,
    WallRegionGraph,
    WebMember,
    signatures_compatible,
    wall_meta_from_cut,
)
from implicit_geometry_kernel.blade.windio_arc import (
    ARC_CONVENTIONS,
    ArcConventionEvidence,
    cap_layer_sides_from_windio_structure,
    cap_side_series_from_windio_structure,
    cap_side_windows_fn_from_windio_structure,
    detect_arc_convention,
    section_arc_map,
    web_feet_fn_from_windio_structure,
    web_feet_series_from_windio_structure,
)
from implicit_geometry_kernel.blade.windio_blade import (
    AirfoilImportNote,
    WindIOImportReport,
    WindIOOuterShape,
    blade_from_windio,
    layer_extents_from_windio,
    read_windio_document,
    read_windio_outer_shape,
    windio_import_report,
)
from implicit_geometry_kernel.blade.windio import transverse_members_from_windio
from implicit_geometry_kernel.blade.parameters import (
    available_parameters,
    blade_family,
    parameter_value,
    with_parameter,
)
from implicit_geometry_kernel.blade.fibre_paths import FibrePath, fixed_angle_path, geodesic_path
from implicit_geometry_kernel.blade.fibre_rules import fibre_rule_angles
from implicit_geometry_kernel.blade.normal_cut import NormalSectionCut
from implicit_geometry_kernel.blade.concepts.web_anchoring import chord_fraction_from_pitch
from implicit_geometry_kernel.blade.reference_axis import (
    AxisFrames,
    ReferenceAxis,
    reference_axis,
    reference_axis_frames,
)
from implicit_geometry_kernel.blade.reach import MedialRadii, medial_radii
from implicit_geometry_kernel.blade.patch import CURVATURE_KINDS, PartitionPatch, PatchDistance, SurfacePoint, SurfaceTensors
from implicit_geometry_kernel.blade.stations import (
    PlyDrop,
    ShearWeb,
    SkinRegion,
    Station,
    Stringer,
    TipClosure,
    TransverseMember,
)

__all__ = [
    # public doors for deep imports downstream packages used (plan AF2)
    "cap_layer_sides_from_windio_structure", "cap_side_series_from_windio_structure",
    "cap_side_windows_fn_from_windio_structure", "chord_fraction_from_pitch", "read_windio_document",
    "section_arc_map", "web_feet_fn_from_windio_structure", "web_feet_series_from_windio_structure",
    "Airfoil",
    "Anchor",
    "BladeConcept",
    "BladeGeometry",
    "CellPolygon",
    "MidSegment",
    "MidSurface",
    "PartitionEdge",
    "PartitionPatch",
    "PatchDistance",
    "AxisFrames",
    "NormalSectionCut",
    "ReferenceAxis",
    "reference_axis",
    "reference_axis_frames",
    "FibrePath",
    "fibre_rule_angles",
    "fixed_angle_path",
    "geodesic_path",
    "available_parameters",
    "blade_family",
    "parameter_value",
    "with_parameter",
    "SurfaceTensors",
    "MedialRadii",
    "medial_radii",
    "SurfacePoint",
    "CURVATURE_KINDS",
    "Region",
    "SectionCut",
    "SectionSkeleton",
    "SkeletonCurve",
    "SkeletonNode",
    "blade_skeleton",
    "geometry_digest",
    "JointAngles",
    "joint_angles",
    "foot_sub_partitions",
    "CutLayerAssignment",
    "PointLayers",
    "point_layers",
    "BladeField",
    "FieldEvent",
    "FieldDerivative",
    "FieldLocation",
    "FieldReport",
    "RunCurve",
    "SECTION_JET_VERSION",
    "JetCell",
    "JetRegion",
    "JetPlacement",
    "JetProvenance",
    "JetRates",
    "JetRun",
    "RunRates",
    "JetTopology",
    "PointRecord",
    "SectionJet",
    "probe",
    "SolidRegion",
    "solid_regions",
    "host_width",
    "resolve_insets",
    "FOOT_BAND_KINDS",
    "joint_issues",
    "run_t",
    "section_skeleton",
    "SectionWall",
    "ShellGraph",
    "ShellRun",
    "ShellTopologyTemplate",
    "PlyDrop",
    "ShearWeb",
    "SkinRegion",
    "SpanTable",
    "Station",
    "SpanwiseScheme",
    "Stringer",
    "Thickness",
    "TipClosure",
    "TransverseMember",
    "WallBranch",
    "WallRegionGraph",
    "WebMember",
    "read_planform_csv",
    "write_windio",
    "WindIOOuterShape",
    "windio_import_report",
    "detect_arc_convention",
    "WindIOImportReport",
    "ArcConventionEvidence",
    "AirfoilImportNote",
    "ARC_CONVENTIONS",
    "blade_from_windio",
    "layer_extents_from_windio",
    "read_windio_outer_shape",
    "TopologyDiff",
    "TopologyEvent",
    "partition_edge_curve",
    "SectionSample",
    "OmlArea",
    "chord_point",
    "FeasibilityMargin",
    "FeasibilityMargins",
    "check_feasible",
    "feasibility_along_span",
    "feasibility_margins",
    "inscribed_radius",
    "TrailingEdgeMeasures",
    "trailing_edge_crossings",
    "trailing_edge_measures",
    "trailing_edge_measures_of_surfaces",
    "oml_area",
    "section_at",
    "signatures_compatible",
    "shell_graph",
    "shell_strips_from_graph",
    "topology_diff",
    "topology_events",
    "topology_signature",
    "transverse_members_from_windio",
    "wall_meta_from_cut",
]

__deprecated__ = {
    # old public name: (where it lives now, what to use instead); warns until 0.9.19
    "GeometricIntegrals": ("implicit_geometry_kernel.blade.geometric:GeometricIntegrals", "integration.ThinWallIntegrals"),
    "JetIntegrals": ("implicit_geometry_kernel.integration.boundary.thin_wall:ThinWallIntegrals", "integration.ThinWallIntegrals"),
    "geometric_integrals": ("implicit_geometry_kernel.blade.geometric:geometric_integrals", "SectionCut.integrals() or integration.thin_wall_integrals(cut)"),
}
__getattr__ = deprecated_exports(__name__, __deprecated__, removed_in="0.9.19")
