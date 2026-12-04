# implicit_geometry_kernel

Installable package root. Public loft API is re-exported here; one-station geometry
is `implicit_geometry_kernel.section`.

↑ [repository](../../README.md) · [docs](../../docs/README.md) ·
[glossary](../../docs/u/U9_glossary.md)

| Subpackage | Docs | Examples | Tests |
|---|---|---|---|
| [blade](blade/README.md) | [docs/blade](../../docs/u/U7_packages/blade.md) | [examples/blade](../../examples/blade/) | [tests/blade](../../tests/blade/) |
| [catalogue](catalogue/README.md) | [docs/catalogue](../../docs/u/U7_packages/catalogue.md) | via section / blade concepts | [tests/catalogue](../../tests/catalogue/) |
| [section](section/README.md) | [docs/section](../../docs/u/U7_packages/section.md) | [examples/section](../../examples/section/) | [tests/section](../../tests/section/) |
| [structure](structure/README.md) | [docs/structure](../../docs/u/U7_packages/structure.md) | [examples/structure](../../examples/structure/) | [tests/structure](../../tests/structure/) |
| [sdf](sdf/README.md) | [docs/sdf](../../docs/u/U7_packages/sdf.md) | [examples/sdf](../../examples/sdf/) | [tests/sdf](../../tests/sdf/) |
| [frames](frames/README.md) | [docs/frames](../../docs/u/U7_packages/frames.md) | [examples/frames](../../examples/frames/) | [tests/frames](../../tests/frames/) |
| [integration](integration/README.md) | [docs/integration](../../docs/u/U7_packages/integration.md) | via section / sdf | [tests/integration](../../tests/integration/) |
| [contract](contract/README.md) | [docs/contract](../../docs/u/U8_data_contract.md) | teaching handoff | [tests/contract](../../tests/contract/) |
| [extract](extract/README.md) | [docs/extract](../../docs/u/U7_packages/extract.md) | — | [tests/extract](../../tests/extract/) |

Optional extras (not geometry layers; geometry must not import them):

| Extra | Docs | Notes |
|---|---|---|
| [plotting](plotting/README.md) (`[plots]`) | [visualisation](../../docs/u/U7_packages/section.md) | matplotlib |
| [mesh/](mesh/README.md) | shell, health, quality, tables, export, fill; `[mesh]` = Gmsh only | station/CSG mesh stays `integration` quadtree |
| [blade/cad.py](blade/cad.py) (`[cad]`) | STEP writer | lazy cadquery |
| `profiling.py` | timers | `SECTION_GEOMETRY_PROFILE=1`; not on root `__all__` |
