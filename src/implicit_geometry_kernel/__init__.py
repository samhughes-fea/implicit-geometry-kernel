"""implicit_geometry_kernel — geometry of blade and wing cross-sections.

The kernel describes the geometry of blade and wing sections and lofts it along the
span. It holds nothing about materials, plies, stiffness, loads or solvers; the
laminate and section models build those on top of it.

Public API
----------

========== ==================================================================
Airfoils   Airfoil (from coordinates, ``Airfoil.naca4``, ``Airfoil.ellipse``)
Catalogue  SYSTEM_TYPE_KEYS and resolve_system_type (WX-Y-Z-NR tokens)
Concept    BladeConcept (catalogue or parametric layout plus spanwise extras)
Station    Station (span position, chord, twist, pitch axis, offset),
           SkinRegion, ShearWeb
Loft       BladeGeometry (layout lofted between stations; optional span
           tables), interpolate(z), section_at(z) -> SectionCut,
           oml_polyline, oml_sdf. Scalars interpolate linearly; airfoils
           stay 2-D linear blends.
Section    implicit_geometry_kernel.section: one-station SectionSpec /
           SectionGeometry
Feature    FieldSample.meta ids, GeometrySolver, wall_meta / wall_mid_sdf,
           shell_graph / ShellGraph.
========== ==================================================================

Rare topology helpers (``TopologyDiff``, ``ShellTopologyTemplate``, …) live under
``implicit_geometry_kernel.blade`` / ``blade.topology`` only (the package-root
imports went in 0.9.8).

Subpackages
-----------
blade         airfoils, stations, lofting and cut sections
section       one 2-D station: layout, walls, midlines, junctions, cells, properties
structure     wall partitions, branches, regions and transverse members (geometry only)
sdf           signed-distance modelling, AirfoilSDF, GeometrySolver
frames        geometric coordinate frames
integration   quadtree and shoelace integrals
contract      ShellMidlineStrip, CellWallLoop (public DTOs)
extract       in-plane zero loops and feature curves (not a mesh)
catalogue     WX-Y-Z-NR tokens
mesh          conforming shell mesh (``shell_mesh``); optional Gmsh benchmark wrapper on ``mesh.gmsh``
geos          ctypes bindings to GEOS for polygon offset and overlay
plotting      Matplotlib figures (``[plots]`` extra)

Dependencies: numpy and numba; system/conda GEOS (``libgeos_c``) for polygon
offset and overlay; scipy (``[splines]``) for spline-resampled airfoils.
Matplotlib (``[plots]``) is ``implicit_geometry_kernel.plotting``, not imported
by geometry modules. Offset and overlay call GEOS through
``implicit_geometry_kernel.geos``. Public products are numpy.
"""

from __future__ import annotations

from implicit_geometry_kernel.blade import (
    Airfoil,
    Anchor,
    BladeConcept,
    BladeGeometry,
    GeometricIntegrals,
    geometric_integrals,
    ShearWeb,
    SectionSample,
    SectionCut,
    ShellGraph,
    SkinRegion,
    Station,
    Stringer,
    SpanwiseScheme,
    TipClosure,
    TransverseMember,
    WebMember,
    PlyDrop,
    read_planform_csv,
    read_windio_outer_shape,
    write_windio,
    rib_face_polygons,
    section_at,
    shell_graph,
    tip_closure_polygons,
    transverse_members_from_windio,
    wall_meta_from_cut,
)
from implicit_geometry_kernel.sdf import (
    FeatureTable,
    FieldSample,
    GeometrySolver,
    LoftedPolygonSDF,
    NO_FEATURE,
    PriorityUnionNode,
    TagNode,
)
from implicit_geometry_kernel.catalogue import (
    SYSTEM_TYPE_KEYS,
    SYSTEM_TYPE_LAYOUT_KEYS,
    resolve_system_type,
)

__version__ = "0.9.10"

__all__ = [
    "Airfoil", "Anchor", "BladeConcept", "BladeGeometry", "FeatureTable", "FieldSample",
    "GeometrySolver", "LoftedPolygonSDF", "NO_FEATURE", "PriorityUnionNode",
    "SYSTEM_TYPE_KEYS", "SYSTEM_TYPE_LAYOUT_KEYS",
    "GeometricIntegrals", "geometric_integrals",
    "SectionCut", "ShearWeb", "ShellGraph", "SkinRegion",
    "Station", "Stringer", "TagNode",
    "SpanwiseScheme", "TipClosure", "TransverseMember", "WebMember", "PlyDrop",
    "read_planform_csv", "read_windio_outer_shape", "write_windio", "resolve_system_type",
    "SectionSample",
    "rib_face_polygons",
    "section_at",
    "shell_graph", "tip_closure_polygons",
    "transverse_members_from_windio", "wall_meta_from_cut",
]

