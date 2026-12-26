# Stacking map: groups, levels and doors

The map that [decision 0053](../decisions/0053-a-door-at-every-directory-level.md)
asks for (plan row DL2): every module of the library has a group (what it is about)
and a level (what it stands on), and the tree below is where each one goes. No module
moves except by a plan row of block DL in [REFACTOR_PLAN.md](REFACTOR_PLAN.md). Until
a row is done the tree on disk is the old one; `python scripts/check_doors.py` lists
what is left.

## How it was measured

On main at 0.9.16 plus the pull requests to #456, the 249 modules under
`src/implicit_geometry_kernel` (package `__init__.py` files are doors and are left
out) were read with `ast`. An import inside a function counts like one at the top of a
file, and a name taken from a package door is followed to the module that defines it.
A module's level is the length of the longest chain of modules below it; modules that
import each other in a ring share a level. A graph of the same commit built by another
tool from extracted code edges gave the same package order and the same rings.

| Measure | Value |
|---------|-------|
| Modules | 249 |
| Level-0 modules | 45 |
| Highest level | 23 |
| Rings of modules that import each other | 12, the largest of 6 modules |
| Imports that point up the package order | 1 (`provenance` reads the GEOS version inside a function) |

The order of the top-level packages is a clean stack. The work is inside `blade`,
`section` and `mesh`: their directories are named by topic and each topic runs from
the bottom of the stack to the top (`blade`'s 32 loose modules sit at levels 0 to 22,
`section/spec` at 3 to 20, `mesh/shell` at 0 to 21).

## Stacking rules

These decide where a module goes (decision 0053, amendment 1).

1. **Group by subject.** A directory is named for one thing the code is about, and
   holds nothing else. Where mathematics has a word for it, the directory takes that
   word.
2. **One band per directory.** A directory's modules sit in a contiguous band of
   levels. A directory that sits both far below and far above a sibling is two
   directories.
3. **Records below builders.** The types a step returns live below the step, where a
   caller can import them without importing the builder.
4. **File formats at the edge.** Readers and writers sit above what they read into or
   write from; nothing below imports them.
5. **A door holds no logic.** An `__init__.py` holds a docstring, imports and
   `__all__`.
6. **A file stays readable.** No file is longer than 1,000 lines, not counting lines
   that are only a comment (`check_doors.py` reports `long-file`). A directory holds
   about twelve modules at most.

## First level: seven tiers

The packages keep their names and their order.

| Tier | Subject | Packages | Knows about |
|------|---------|----------|-------------|
| 0 | Foundation | `_numeric`, `_env`, `_deprecation`, `tolerance`, `profiling`, `provenance` | Nothing |
| 1 | Mathematics | `geos`, `sdf`, `integration`, `frames` | Points, curves, fields, polygons, frames; no blade words |
| 2 | Vocabulary | `contract`, `catalogue`, `structure` | What a structure is made of: records, layout codes, span laws |
| 3 | Section | `section` | One 2-D section |
| 4 | Blade | `blade` | The span: definition, cuts, shell description, loft, field |
| 5 | Discretisation | `extract`, `mesh` | Curves and meshes taken from a blade |
| 6 | Edge | `archive`, `plotting`, and the readers and writers inside `blade` and `mesh` | Files and figures |

## Second level: the target tree

Each list is in stacking order, bottom first. Square brackets say where the modules
are today. `geos`, `contract`, `catalogue`, `structure`, `extract` and `plotting` keep
their layout.

**`sdf`**

1. `kernels/`: array kernels (CSG, polygon distance, transforms, grid, primitives).
2. `nodes/`: the node model and its combinators.
3. `shapes/`: NACA sections, smooth curves, aerofoil polylines as fields.
4. `analysis/`: `distance`, `gradient`, `solve`, `sensitivity` [loose in `sdf/`].

**`integration`**: the two property methods of decision 0042.

1. `boundary/`: `shoelace`, `green`, `offset_boundary` [loose].
2. `area/`: the quadtree and its quadrature [`quadtree/`, and loose `spec`, `types`,
   `build`, `contour`].

**`frames`**

1. `ids/`: `frame_ids`, `frame_tags`.
2. `transforms/`: `geometry`, `point_transforms`, `span`, `swapped`, `rotations`.
3. `tensors/`: `inertia`, `moments`, `forces`, `thickness`, `typed`.
4. `facade`: the one module that offers them together.

**`section`**: twelve directories in the order a section is built.

1. `inputs/`: `options`, `section_spec`, `results`, the label and host types
   [`spec/`, `assembly/labels`, `midlines/host`].
2. `curves/`: ring and polyline helpers, junction primitives [low half of
   `midlines/`].
3. `layout/`: where walls go.
4. `clip/`: the clip algebra and constructive polygons [`assembly/clips`,
   `assembly/clip_algebra`, low half of `boundary/`].
5. `walls/`: one module per wall type.
6. `assembly/`: plan, members, spar caps, the multi-cell section.
7. `boundary/`: exact polygons of the assembled section (`labels`, `walls`, `cores`).
8. `midlines/`: skin split and strip export [high half].
9. `junctions/`: web feet and cap bonds.
10. `cells/`: closed cell loops.
11. `properties/`: evaluator, the two backends, report.
12. `build/`: layout resolution, the worker and the runner [high half of `spec/`].

**`blade`**: eight directories and no loose modules.

1. `definition/`: `airfoil`, `stations`, `parameters`, `reference_axis`, `hosts`,
   `web_anchoring`, and the definition record of
   [decision 0054](../decisions/0054-a-blade-is-built-from-one-definition-record.md).
2. `topology/`: authored regions, templates, signatures, crossings [low half of
   `topology/`].
3. `cut/`: one section in the blade frame: `cut`, `normal_cut`, `cut_layers`,
   `solid_regions`, `outline`, `geometric`, `trailing_edge`.
4. `shell/`: the mid-surface description: `shell_graph`, `shell_graph_build`,
   `skeleton`, `patch`, `section_curves`, `joints`, `foot_bands`, `fibre_paths`,
   `tows`, `fibre_rules`, `reach`, and the station mapping [`topology/map`, `map_walk`, `network`, `ribs`].
5. `loft/`: `BladeGeometry` and its parts, the span SDF fields [`topology/fields`],
   `concept`, `feasibility`, `digest`.
6. `field/`: the blade field and its probe: `field`, `probe`.
7. `windio/`: the windIO readers and writer, the planform CSV.
8. `export/`: `oml`, `cad`.

**`mesh`**: the mesher apart from what is evaluated on a finished mesh.

1. `quality/`: element shape functions and Jacobians.
2. `tables/`: edge and corner tables and their records.
3. `health/`: the registry, checks, metrics and the dump.
4. `fill/`: polygon fill for ribs and the tip closure.
5. `shell/`: the mesher: `types`, `stations`, `spanwise`, `sizing`, `smooth_section`,
   `orient`, `partition_mesh`, `quadratic`, `shell_mesh`, `invariants`.
6. `fields/`: on a finished mesh: `fields`, `frames`, `fibre`, `node_records`, `reach`,
   `tolerance`, `random_field`, `morph`, `section_probe`.
7. `solid/section/` and `solid/layered/`: each of today's two files becomes a
   directory. This is the one place the tree is four levels deep.
8. `gmsh/` and `export/`: the benchmark wrapper and the file writers, at the edge.

**`archive`**: its code leaves the door for `archive/archive.py`, beside `codec.py`.

## Rings to break

A ring is broken by moving the shared records down (rule 3), not by moving an import
inside a function.

| Ring | Modules | How it is broken |
|------|---------|------------------|
| `mesh` tables and health | `health/registry`, `quality/metrics`, `tables/checks`, `tables/dump`, `tables/geometry`, `tables/tables` | Records and tables below; `metrics`, `checks` and `dump` move up into `health/` |
| `blade` cut and shell graph | `cut`, `shell_graph`, `shell_graph_build`, `topology/map`, `topology/map_walk` | The cut and shell-graph records go below the code that fills them; the station mapping joins `shell/` |
| `section` inputs and assembly | `spec/section_spec`, `spec/prep`, `spec/layout_resolution`, `assembly/from_layout` | `section_spec` becomes a record in `inputs/`; the other three go to `build/` |
| `sdf` CSG shapes | `nodes/bbox`, `nodes/csg`, `nodes/primitives` | The base class below the three |
| `blade` loft and windIO | `loft/loft`, `windio_blade` | Decision 0054: readers return a definition record and the loft imports no reader |
| `blade` field and probe | `field`, `probe` | One directory, `field/`; the jet records below both |
| Seven pairs | `geos/geom` and `wkb`; `section/boundary/clip_geom` and `polygons`; `assembly/clip_algebra` and `boundary/emitters`; `midlines/skin_split` and `skin_split_footprints`; `spec/runner` and `runner_lifecycle`; `integration/types` and `quadtree/tree`; `topology/graph` and `layout_compile` | Each pair lands in one directory of the target tree; the shared type moves below |

About 95 of the 249 modules change directory, almost all inside their own top-level
package. Every package door keeps exporting what it exports today, so the public tiers
and downstream imports do not change. The module map
([D11](../d/D11_module_map.md)) is generated from the tree and follows each move.

## Freeze order

A level is frozen when everything below it is frozen. Freezing a directory means its
lines are gone from `docs/door-baseline.txt`, the signatures behind its door are in
the snapshot, and its package docstring says what comes in, what goes out and which
door is below. The plan rows DL3 to DL9 follow this order: tiers 0 and 2 and `geos`;
then `sdf`, `frames` and `integration`; then `section`; then `blade` and `mesh`, which
wait for the shell sizing contract (rows SS) and the solid mesher to finish; then the
edge.
