# GEOS gateway

↑ [docs](../../README.md) · [module map](../../d/D11_module_map/geos.md)

The kernel's one door to GEOS, the C library behind polygon offset, overlay and
validity. It loads `libgeos_c` with `ctypes` and wraps the few calls the kernel makes
in NumPy-backed two-dimensional types, so the rest of the kernel never imports
Shapely or GEOS directly and a C++ port has one surface to replace.

**Import:** `implicit_geometry_kernel.geos`. It is internal: section and blade code
use it through [`section.boundary`](section.md), and callers normally never touch
it.

| Part | Holds |
|---|---|
| `geos.geom` | `Point`, `LineString`, `Polygon`, `MultiPolygon`, `GeometryCollection` (and `LinearRing`, `CoordinateSequence`): coordinates in NumPy arrays, with area, bounds and centroid; `loads` builds them from WKB and `signed_area` is the shoelace area of a ring |
| `geos.lib` | the C calls: `buffer`, `intersection`, `difference`, `unary_union`, `distance`, `make_valid`, `is_valid`, `is_valid_reason`; the precision grid (`precision_grid`, `set_precision_grid`) |
| `geos.predicates` | exact predicates (decision 0048): `orientation`, `segments_cross`, and the compiled `orient2d` and `incircle` for numba loops |
| `geos.wkb` | `dumps`: little-endian ISO WKB, the format geometries cross into GEOS in, and the decoder `loads` is built on. It names no geometry class, so it sits below `geos.geom` |

## Finding the library

`geos.lib` looks for `libgeos_c` in one fixed order, on every platform and whatever was
imported before: the file `GEOS_LIBRARY_PATH` names (a path that cannot be loaded is an
error), the active conda prefix, the copy bundled in an installed Shapely wheel, then the
system loader. `geos.lib.library_path()` and `geos.lib.geos_version()` report what was
loaded. CI takes it from the
Shapely wheel; [installation](../U1_installation.md) lists the options. The
validity check once always passed (fixed in 0.9.13; see the
[changelog](../../../CHANGELOG.md)).

## Precision model

GEOS runs every offset and overlay in a precision model. The kernel's is the
tolerance class `geos_grid` ([tolerances](../../../src/implicit_geometry_kernel/tolerance.py)),
`0` by default: GEOS's floating model, results as computed. A positive grid, set for
the process with `geos.lib.set_precision_grid(h)`, runs the overlays with snap
rounding on that grid (`GEOSIntersectionPrec`, `GEOSDifferencePrec`,
`GEOSUnaryUnionPrec`) and snaps each offset result to it. Snap rounding makes overlay
output robust and repeatable across machines at the cost of moving vertices by up to
`h/2`. Every provenance record carries the grid in force under
`tolerances["geos_grid"]`, so a result says which model made it (decision 0048).

