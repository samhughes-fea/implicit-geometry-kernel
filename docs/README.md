# Documentation

Start here after the root [README](../README.md). This hub maps the kernel to
packages, examples, and tests.

↑ [repository](../README.md)

Two audiences share one tree. The **manual** is for library users and developers
of consuming tools. **Internal** pages are for maintainers of this repository.
The pages are four manuals: [U](u/index.md) use, [R](r/index.md) reference theory, [V](v/index.md) validation and [D](d/index.md) development; plans and reports stay in [internal/](internal/README.md).
House style: [documentation standards](d/D2_contributing/documentation_standards.md).
The same pages are published as a site with an API reference:
<https://samhughes-fea.github.io/implicit-geometry-kernel/>. Build it locally with
`pip install -e ".[docs]"` then `sphinx-build -W -b html docs docs/_build/html`.

## Manual

These pages define geometry, frames, catalogue tokens, and the three products.
Names: [glossary](u/U9_glossary.md). Frames: [which array](u/U7_packages/frames.md#which-array).

| Capability | Entry API | Products | Docs | Examples | Tests |
|---|---|---|---|---|---|
| Span loft | `BladeGeometry`, `Station`, `Airfoil` | `SectionCut`, OML / oracle SDFs, `shell_graph` | [blade](u/U7_packages/blade.md) (in-memory objects) | [examples/blade](../examples/blade/) | [tests/blade](../tests/blade/) |
| Blade concepts | `BladeConcept`, `resolve_system_type` | WX-Y-Z-NR + `SpanwiseScheme` | [taxonomy](u/U10_blade_concepts/taxonomy.md), [catalogue](u/U7_packages/catalogue.md) | [09_blade_concepts](../examples/blade/09_blade_concepts/) | [tests/blade/concepts](../tests/blade/concepts/), [tests/catalogue](../tests/catalogue/) |
| One station | `SectionGeometry` | `properties_map`, midlines, `cell_wall_loops` | [section](u/U7_packages/section.md) | [examples/section](../examples/section/) | [tests/section](../tests/section/) |
| Member model | `structure` builders, span laws | wall / branch / region / transverse | [structure](u/U7_packages/structure.md) | [examples/structure](../examples/structure/) | [tests/structure](../tests/structure/) |
| SDF / CSG | `sdf` | kernels, nodes, `AirfoilSDF`, `GeometrySolver` | [sdf](u/U7_packages/sdf.md) | [examples/sdf](../examples/sdf/) | [tests/sdf](../tests/sdf/) |
| Frames | `frames` | R / B / S / S′ / C transforms | [frames](u/U7_packages/frames.md) | [examples/frames](../examples/frames/) | [tests/frames](../tests/frames/) |
| Integration | `build_shared_quadtree` | area/moments; CSG occupancy mesh | [integration](u/U7_packages/integration.md) | [examples/integration](../examples/integration/), example 09 `csg_mesh` | [tests/integration](../tests/integration/) |
| Hand-off | `contract` | `ShellMidlineStrip`, `LaminateOffsetRegion`, `CellWallLoop` | [contract](u/U8_data_contract.md) | [contract/01](../examples/contract/01_three_products_dtos/), teaching `05` | [tests/contract](../tests/contract/) |
| Shell mesh | `mesh.shell_mesh` / `mesh.shell` (`[mesh]`) | conformal shell mesh + health | [mesh README](../src/implicit_geometry_kernel/mesh/README.md), [geometry to mesh](u/U3_how_to/geometry_to_mesh.md) | [15_shell_mesh](../examples/blade/15_shell_mesh/) | [tests/test_shell_mesh.py](../tests/test_shell_mesh.py) |
| Extract | `extract` | zero loops, feature curves | [extract](u/U7_packages/extract.md) | [examples/extract](../examples/extract/) | [tests/extract](../tests/extract/) |
| Plotting | `plotting` (`[plots]`) | figures | [section](u/U7_packages/section.md) | [demos](../examples/demos/) | [tests](../tests/README.md) |

### Package tree

Import layers are down-only (`tests/test_import_boundary.py`): `sdf` imports neither
`section` nor `blade`.

```mermaid
flowchart TB
  contract[contract]
  sdf[sdf]
  integration[integration]
  frames[frames]
  structure[structure]
  catalogue[catalogue]
  section[section]
  blade[blade]
  extract[extract]
  plotting[plotting]
  meshPkg[mesh]
  cad[blade.cad]
  sdf --> structure
  frames --> section
  integration --> section
  structure --> section
  catalogue --> section
  catalogue --> blade
  contract --> section
  section --> blade
  sdf --> blade
  blade --> extract
  plotting -.->|plots extra| section
  integration -.->|shared quadtree| section
  blade -.->|mesh extra leftover| meshPkg
  blade -.->|cad extra| cad
```

### Data flow

There are two nested entry points and one geometry engine. `BladeGeometry.section_at(z)`
returns a `SectionCut`, which calls `SectionGeometry`. The three products are what
beam, thin-wall, and shell consumers read. This kernel does not own constitutive
plies, loads, solvers, or a mesh driver. `SectionCut` is the loft wrap (`walls`,
`cells`, `shell_graph`). `SectionGeometryResult` is the gated station product.
[Loft cut versus station result](u/U7_packages/blade.md#loft-cut-versus-station-result).

```mermaid
flowchart LR
  InParam[ParametricAirfoilLayoutGauges]
  InWindio[PublishedWindIO]
  Blade[BladeGeometry]
  Cut[SectionCut]
  Station[SectionGeometry]
  Props[properties_map]
  Mid[ShellMidlineStrip]
  Loops[CellWallLoop]
  Oracles[oml_sdf_wall_mid_sdf_shell_graph]
  InParam --> Blade
  InWindio --> Blade
  InParam --> Station
  Blade -->|section_at| Cut
  Cut -->|calls| Station
  Station --> Props
  Station --> Mid
  Station --> Loops
  Blade --> Oracles
  Cut --> Oracles
```

### Learning path

1. Root [README](../README.md) (loft, then one station).
2. [glossary](u/U9_glossary.md) — public names and lookalikes.
3. [frames](u/U7_packages/frames.md#which-array) — which array is in which frame.
4. The [package guide](u/U7_packages.md) for the API required (U7).
5. [examples/README.md](../examples/README.md) — numbered examples by package.
6. [Quick start](u/U3_how_to/quickstart.md) and the other [how-to guides](u/U3_how_to.md) — teaching scripts.
7. [examples/demos/](../examples/demos/) — figure gallery (not the first on-ramp).

## Internal

Maintainer notes. Style is terse; each page carries an **Audience: internal** banner.
Long-form reports live under [internal/](internal/README.md) (K5).

| Topic | Page |
|---|---|
| Layered READMEs, page types, glossary rule | [documentation standards](d/D2_contributing/documentation_standards.md) |
| Worker runners | [API standards](d/D2_contributing/api_standards.md) |
| Import layers | [module architecture](d/D2_contributing/module_architecture.md) |
| Section loft bugs | [D7 section log](d/D7_bug_log/section.md) |
| Span loft bugs | [D7 blade log](d/D7_bug_log/blade.md) |
| Frame bugs | [D7 frames log](d/D7_bug_log/frames.md) |
| Architecture steps | [internal/REFACTOR_PLAN.md](internal/REFACTOR_PLAN.md) |
| Provenance | [internal/FORK.md](internal/FORK.md) |
| Section-local TOC | [section module notes](internal/section/modules/README.md) |
| Reports and ADRs | [internal/section/reports](internal/section/reports/README.md), [ADR_ZERO_WEB_SHELL_MESH](internal/section/ADR_ZERO_WEB_SHELL_MESH.md) |
