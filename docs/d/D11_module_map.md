<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · Module map

Every module in `src/implicit_geometry_kernel`, one page per package, with its public classes, functions and methods and the first sentence of each docstring. The pages are written from the source by `scripts/module_map.py`, and a test fails when they fall behind it, so the map is always the code on `main`. The [API reference](../api/index.md) documents the supported names (each package's `__all__`) in full; [API stability](../u/U5_stability.md) says which names are public. A name listed here but not in an `__all__` is internal: it may change without a deprecation.

| Package | Modules | Lines | Public names | Does |
|---|---|---|---|---|
| [`archive`](D11_module_map/archive.md) | 2 | 410 | 10 | Save kernel results to one versioned archive and load them back (decision 0047, U8). |
| [`blade`](D11_module_map/blade.md) | 60 | 18,933 | 421 | Blades and wings: airfoils, spanwise stations, lofting and cut sections. |
| [`catalogue`](D11_module_map/catalogue.md) | 3 | 501 | 7 | WX-Y-Z-NR catalogue: tokens, `SystemLayoutSpec`, and the web-count cascade. |
| [`contract`](D11_module_map/contract.md) | 5 | 312 | 8 | The geometry hand-off types that downstream mesh and section models consume. |
| [`extract`](D11_module_map/extract.md) | 3 | 261 | 4 | In-plane geometry extractors: polylines and feature curves, not meshes. |
| [`frames`](D11_module_map/frames.md) | 17 | 2,976 | 76 | Geometric coordinate frames R / B / S / S′ and the shell basis C, with point and tensor transforms. |
| [`geos`](D11_module_map/geos.md) | 6 | 1,548 | 66 | Kernel GEOS gateway: ctypes `libgeos_c`, WKB, numpy-backed 2-D types. |
| [`integration`](D11_module_map/integration.md) | 18 | 3,470 | 75 | Area and moment integrals of 2-D regions, by two independent methods. |
| [`mesh`](D11_module_map/mesh.md) | 53 | 19,403 | 258 | The blade's conforming shell mesh, with its checks, fills and writers. |
| [`plotting`](D11_module_map/plotting.md) | 13 | 3,304 | 50 | Matplotlib helpers behind extra `[plots]`. |
| [`sdf`](D11_module_map/sdf.md) | 26 | 5,486 | 210 | Generic 2-D signed distance field (SDF) and constructive solid geometry (CSG) toolbox. |
| [`section`](D11_module_map/section.md) | 81 | 14,415 | 371 | One structural cross-section built from an aerofoil, a layout and wall gauges. |
| [`structure`](D11_module_map/structure.md) | 8 | 1,977 | 80 | Members of a thin-walled structure and how they combine (geometry only). |
| [top level](D11_module_map/top_level.md) | 7 | 1,440 | 56 | The package root, deprecation helpers, profiling and tolerances. |
| **Total** | **302** | **74,436** | **1692** | |

## Package dependencies

Which kernel packages each package imports (any import, including ones made inside a function to break a cycle). Rows import columns. The layer rules that limit these edges are in [module architecture](D2_contributing/module_architecture.md) and are checked by `tests/test_import_boundary.py`.

| Imports → | `archive` | `blade` | `catalogue` | `contract` | `extract` | `frames` | `geos` | `integration` | `mesh` | `plotting` | `sdf` | `section` | `structure` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `archive` |  | ● |  |  |  |  |  |  |  |  |  |  |  |
| `blade` |  |  | ● | ● |  | ● | ● | ● | ● |  | ● | ● | ● |
| `catalogue` |  |  |  | ● |  |  |  |  |  |  |  |  |  |
| `contract` |  |  |  |  |  |  |  |  |  |  |  |  |  |
| `extract` |  | ● |  |  |  |  |  |  |  |  | ● |  |  |
| `frames` |  |  |  |  |  |  |  |  |  |  |  |  |  |
| `geos` |  |  |  |  |  |  |  |  |  |  |  |  |  |
| `integration` |  |  |  |  |  |  | ● |  |  |  | ● |  |  |
| `mesh` |  | ● |  | ● | ● |  | ● |  |  |  |  |  |  |
| `plotting` |  | ● |  | ● |  | ● |  | ● |  |  |  | ● |  |
| `sdf` |  |  |  |  |  |  |  |  |  |  |  |  |  |
| `section` |  |  | ● | ● |  | ● | ● | ● |  |  | ● |  | ● |
| `structure` |  |  |  |  |  |  |  |  |  |  | ● |  |  |

```{toctree}
:hidden:

D11_module_map/archive
D11_module_map/blade
D11_module_map/catalogue
D11_module_map/contract
D11_module_map/extract
D11_module_map/frames
D11_module_map/geos
D11_module_map/integration
D11_module_map/mesh
D11_module_map/plotting
D11_module_map/sdf
D11_module_map/section
D11_module_map/structure
D11_module_map/top_level
```
