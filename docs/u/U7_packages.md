# U7 · Package guides

One page per subpackage: what it does, its public names, how to call it, and links to
its source, examples and tests. The theory each one implements is in the
[R manual](../r/index.md).

| Package | Does |
|---|---|
| [section](U7_packages/section.md) | Builds one structural cross-section (one station) from an aerofoil, a layout token and wall gauges |
| [blade](U7_packages/blade.md) | Lofts a layout along a list of stations and cuts a section at any span |
| [blade field and probe](U7_packages/blade_field.md) | The blade as one 3D field between stations, its section jets, inverse map, ply reference and design derivatives |
| [structure](U7_packages/structure.md) | Describes the members of a thin-walled structure and combines them into signed-distance fields |
| [sdf](U7_packages/sdf.md) | Two-dimensional signed-distance fields, constructive solid geometry and feature tags |
| [integration](U7_packages/integration.md) | Area and second-moment integrals of planar regions |
| [frames](U7_packages/frames.md) | The section frames and every transform between them |
| [extract](U7_packages/extract.md) | In-plane polylines extracted from a section |
| [catalogue](U7_packages/catalogue.md) | Layout tokens, the frozen layout spec and the web-count cascade |
| [mesh](U7_packages/mesh.md) | The blade's conforming shell mesh: build, curve, layer, probe, check and export it |
| [contract](U7_packages/contract.md) | The records a section hands downstream, and the shared error type |
| [plotting](U7_packages/plotting.md) | Matplotlib figures of sections, fields and blades (extra `[plots]`) |
| [geos](U7_packages/geos.md) | The internal GEOS gateway behind polygon offset, overlay and validity |
| [utilities](U7_packages/utilities.md) | Tolerances, profiling and the deprecation helpers |

```{toctree}
:hidden:

U7_packages/section
U7_packages/blade
U7_packages/blade_field
U7_packages/structure
U7_packages/sdf
U7_packages/integration
U7_packages/frames
U7_packages/extract
U7_packages/catalogue
U7_packages/mesh
U7_packages/contract
U7_packages/plotting
U7_packages/geos
U7_packages/utilities
```
