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
| `geos.geom` | `Point`, `LineString`, `Polygon`, `MultiPolygon`, `GeometryCollection` (and `LinearRing`, `CoordinateSequence`): coordinates in NumPy arrays, with area, bounds and centroid |
| `geos.lib` | the C calls: `buffer`, `intersection`, `difference`, `unary_union`, `distance`, `make_valid`, `is_valid`, `is_valid_reason` |
| `geos.wkb` | `dumps` and `loads`: little-endian ISO WKB, the format geometries cross into GEOS in |

## Finding the library

`geos.lib` looks for `libgeos_c` in this order: `GEOS_LIBRARY_PATH`, the active conda
prefix, the system loader, then the copy bundled in an installed Shapely wheel. CI takes it from the
Shapely wheel; [installation](../U1_installation.md) lists the options. The
validity check once always passed (fixed in 0.9.13; see the
[changelog](../../../CHANGELOG.md)).
