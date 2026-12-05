# section docs

**Audience: internal.** Maintainer notes; not part of the library manual.

Guides and reference (overview: package README).

↑ [`section`](../../../u/U7_packages/section.md) · [docs hub](../../../README.md)

## Table of contents

1. [Directory map](#directory-map)
2. [Doc map](#doc-map)
3. [Examples](#examples)
4. [Guides](#guides)
5. [Reference](#reference)
6. [Reports](#reports)
7. [Module pages](#module-pages)

---

## Directory map

- `guides/` — task-oriented walkthroughs: how to call the package and what to do next.
- `reference/` — what the identifiers and layouts *are*; look-up material.
- `reports/` — engineering records: acceptance narratives and performance findings.
- `bug_log.md` — required at this level by
  [`DOCUMENTATION_STANDARDS`](../../../d/D2_contributing/documentation_standards.md);
  do not move it into a subdirectory.

Redirect stubs (`*(moved)*`): `api/` → `spec/`; `placement/` → `layout/`;
`recipes/` → `section.walls`; `constructive/` → `section.boundary`; `props/` and
`props_emit/` → `section.properties`; `sections/` → package README;
`cell_wall_loops/` → `cells/`; `junction_preparation/` → `junctions/`;
`sdf/` → [`docs/sdf`](../../../u/U7_packages/sdf.md); `visualisation/` → `plotting` extra.

## Doc map

```mermaid
flowchart TB
  PkgReadme[package_README] --> Guides[guides]
  PkgReadme --> Examples[examples_scripts]
  PkgReadme --> Reference[reference]
  PkgReadme --> Reports[reports]
  PkgReadme --> Modules[module_READMEs]
  Guides --> Quickstart[quickstart]
  Guides --> Patterns[caller_patterns]
  Guides --> Anatomy[anatomy_on_a_figure]
  Guides --> Feas[feasibility_and_drops]
  Guides --> Handoff[geometry_to_mesh]
  Reference --> GMatrix[G_ROW_OWNERSHIP_MATRIX]
  Reference --> Taxonomy[system_type_xyz_taxonomy]
  Reference --> Gallery[structural_systems_gallery]
  Reports --> DualRep[DUAL_REP_ACCEPTANCE]
  Reports --> Perf[PERFORMANCE_WORK_SUMMARY]
  Examples --> Quickstart
  Examples --> Handoff
  Modules --> Spec[spec]
  Modules --> Layout[layout]
  Modules --> Assembly[assembly]
  Modules --> Walls[walls]
  Modules --> Boundary[boundary]
  Modules --> Properties[properties]
  Modules --> Mid[midlines]
  Modules --> CellWall[cells]
  Modules --> Junctions[junctions]
```

## Examples

| Path | Role |
|------|------|
| [`../../examples/section/teaching/`](../../../../examples/section/teaching/) | `01`–`06` newcomer path: first station → properties → resolve/size → anchors → midline hand-off → consumer seams |
| [`../../examples/section/`](../../../../examples/section/) | Numbered: catalogue, properties, mid-surface and cells |
| [`../../examples/demos/`](../../../../examples/demos/) | Figure generation / gallery |

## Guides

| Doc | Contents |
|-----|----------|
| [`guides/quickstart.md`](../../../u/U3_how_to/quickstart.md) | Progressive paths: first call → result → layout → sizing → spanwise webs |
| [`guides/caller_patterns.md`](../../../u/U3_how_to/caller_patterns.md) | Simple build, sizing loop, spanwise webs |
| [`guides/anatomy_on_a_figure.md`](../../../u/U3_how_to/anatomy_on_a_figure.md) | Labels / midlines / cells on a `"2D-F-LC-0R"` figure |
| [`guides/feasibility_and_drops.md`](../../../u/U3_how_to/feasibility_and_drops.md) | `InfeasibleSectionGeometry` vs dropped webs; `0A`/`0B` handoff |
| [`guides/choose_a_mesher.md`](../../../u/U3_how_to/choose_a_mesher.md) | Partition or ruled-strip shell mesher; region names |
| [`guides/geometry_to_mesh.md`](../../../u/U3_how_to/geometry_to_mesh.md) | Midlines → `ShellMidlineStrip` → downstream mesher; in-plane `h` sizing |

## Reference

| Doc | Contents |
|-----|----------|
| [`reference/G_ROW_OWNERSHIP_MATRIX.md`](../G_ROW_OWNERSHIP_MATRIX.md) | Internal G-row ownership matrix |
| [`../glossary.md`](../../../u/U9_glossary.md) | Public names (manual) |
| [`../blade/concepts/taxonomy.md`](../../../u/U10_blade_concepts/taxonomy.md) | Blade-concept token decode (WX-Y-Z-NR) |
| [`reference/structural_systems_gallery.md`](../../../u/U11_structural_systems_gallery.md) | All 40 layout cores (gallery figures) |
| [`reference/ADR_ZERO_WEB_SHELL_MESH.md`](../ADR_ZERO_WEB_SHELL_MESH.md) | `0A`/`0B` shell-mesh handoff (N = 0 strips) |

## Reports

Index: [`reports/README.md`](../reports/README.md).

| Doc | Contents |
|-----|----------|
| [`reports/DUAL_REP_ACCEPTANCE.md`](../reports/DUAL_REP_ACCEPTANCE.md) | Polygon vs SDF area acceptance |
| [`reports/PERFORMANCE_WORK_SUMMARY.md`](../reports/PERFORMANCE_WORK_SUMMARY.md) | Hybrid / quadtree performance notes |
| [`reports/SG009_JUNCTION_PRIMITIVES_SPIKE.md`](../reports/SG009_JUNCTION_PRIMITIVES_SPIKE.md) | SG-009 design spike — post-resample axis×cap junctions |
| [`reports/MERGED_SHELL_GAPS.md`](../reports/MERGED_SHELL_GAPS.md) | Pass 2 shell-graph gaps G1–G11 (G10/G11 closed here; G4 `T` locked) |
| [`reports/SHELL_FE_REPLACEMENT_GAPS.md`](../reports/SHELL_FE_REPLACEMENT_GAPS.md) | G-TE … G-ACC to retire a shell-FE consumer’s native kernel |
| [`../blade/reports/GRAPHIFY_EXTRACTED_NEXT.md`](../../blade/reports/GRAPHIFY_EXTRACTED_NEXT.md) | EXTRACTED graphify: no kernel-wide next step |
| [`bug_log.md`](../../../d/D7_bug_log/section.md) | Debug log — junction/tolerance findings and the standing invariant |

## Module pages

| Module | Topic |
|--------|-------|
| [`spec/`](spec.md) | Public runner, caller parameters, feasibility |
| [`layout/`](layout.md) | Layout ids and web cascade |
| [`assembly/`](assembly.md) | `MultiCellSection` |
| `walls/` (`section.walls`) | Dual-emission wall recipes. Docs redirect: [recipes](assembly.md) |
| `boundary/` (`section.boundary`) | Polygons. Docs redirect: [constructive](assembly.md) |
| `properties/` (`section.properties`) | `properties_map`. Docs redirect: [props](../../../u/U7_packages/section.md) |
| [`midlines/`](midlines.md) | Centreline strips |
| [`junctions/`](junctions.md) | Junction snap |
| [`cells/`](cells.md) | Cell-wall loops |
| [`sdf` package](../../../u/U7_packages/sdf.md) | Shape kernel (`implicit_geometry_kernel.sdf`) |
| [tests](../../../../tests/section/README.md) | How to run the package tests |
| [teaching](../../../../examples/section/teaching/) | Teaching scripts `01`–`06` |
| [demos](../../../../examples/demos/section/) | Demo run list |
