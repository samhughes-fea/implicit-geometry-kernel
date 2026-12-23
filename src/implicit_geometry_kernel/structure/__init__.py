"""Members of a thin-walled structure and how they combine (geometry only).

A structure is an outer mould line along a span with a wall and internal members.
Builders (:class:`MemberBuilder`) turn parameters into four kinds of contribution
(wall, branch, region, transverse), and :class:`StructureAssembler` combines them
into one :class:`Structure` of signed-distance fields. Thicknesses are span laws in
metres; plies, materials and meshes belong to downstream packages.

This layer sits between ``sdf`` and ``section``: it imports only ``sdf``.
"""

from implicit_geometry_kernel.structure.assembler import (
    BranchField,
    Structure,
    StructureAssembler,
    StructureError,
    WallThickness,
    assemble,
)
from implicit_geometry_kernel.structure.builders import BuildContext, BuilderRegistry, MemberBuilder
from implicit_geometry_kernel.structure.contributions import (
    BranchContribution,
    Contribution,
    RegionContribution,
    TransverseContribution,
    WallContribution,
)
from implicit_geometry_kernel.structure.laws import (
    ConstantLaw,
    CubicSplineLaw,
    GridThickness,
    PchipLaw,
    ProductLaw,
    SamplingReport,
    ScaledLaw,
    SpanLaw,
    SumLaw,
    TableLaw,
    ThicknessField,
    ThicknessLaw,
    UnderSampledSpanLaw,
    as_law,
    check_pchip_sampling,
    pchip_slopes,
)
from implicit_geometry_kernel.structure.subpartition import (
    SUB_PARTITION_KINDS,
    Inset,
    SubPartition,
    check_sub_partitions,
    resolve_t_range,
)
from implicit_geometry_kernel.structure.fibre_rule import (
    FIBRE_RULE_KINDS,
    AlongDirection,
    FibreRule,
    GeodesicFrom,
    check_fibre_rule,
    wrap_fibre_angle,
)
from implicit_geometry_kernel.structure.layer_extent import MESH_LINES, DropStation, LayerExtent, check_layer_extents, drop_stations

__all__ = [
    "BranchContribution", "BranchField", "BuildContext", "BuilderRegistry", "ConstantLaw", "CubicSplineLaw", "GridThickness",
    "Contribution", "MemberBuilder", "PchipLaw", "ProductLaw", "RegionContribution", "SamplingReport", "ScaledLaw", "SpanLaw",
    "Structure", "StructureAssembler", "StructureError", "SumLaw", "TableLaw", "ThicknessField",
    "ThicknessLaw", "TransverseContribution", "UnderSampledSpanLaw", "WallContribution", "WallThickness", "as_law",
    "assemble", "check_pchip_sampling", "pchip_slopes", "SUB_PARTITION_KINDS", "Inset", "SubPartition", "check_sub_partitions", "resolve_t_range",
    "DropStation", "LayerExtent", "MESH_LINES", "check_layer_extents", "drop_stations",
    "FIBRE_RULE_KINDS", "AlongDirection", "FibreRule", "GeodesicFrom", "check_fibre_rule", "wrap_fibre_angle",
]
