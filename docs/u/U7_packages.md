# U7 · Package guides

One page per subpackage: what it does, its public names, how to call it, and links to
its source, examples and tests. The theory each one implements is in the
[R manual](../r/index.md).

| Package | Does |
|---|---|
| [section](U7_packages/section.md) | Builds one structural cross-section (one station) from an aerofoil, a layout token and wall gauges |
| [blade](U7_packages/blade.md) | Lofts a layout along a list of stations and cuts a section at any span |
| [structure](U7_packages/structure.md) | Describes the members of a thin-walled structure and combines them into signed-distance fields |
| [sdf](U7_packages/sdf.md) | Two-dimensional signed-distance fields, constructive solid geometry and feature tags |
| [integration](U7_packages/integration.md) | Area and second-moment integrals of planar regions |
| [frames](U7_packages/frames.md) | The section frames and every transform between them |
| [extract](U7_packages/extract.md) | In-plane polylines extracted from a section |
| [catalogue](U7_packages/catalogue.md) | Layout tokens, the frozen layout spec and the web-count cascade |

```{toctree}
:hidden:

U7_packages/section
U7_packages/blade
U7_packages/structure
U7_packages/sdf
U7_packages/integration
U7_packages/frames
U7_packages/extract
U7_packages/catalogue
```
