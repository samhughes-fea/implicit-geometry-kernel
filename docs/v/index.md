# V · Validation

The V manual is the evidence that the kernel computes what the
[R manual](../r/index.md) derives. Each V document evaluates the code against a
closed form, an independent computation, a published reference or its own past
output; states the error measured and the tolerance asserted; and names the example
or test that keeps the check running. Each R document links to the V document that
checks it, and each V document links back.

## Documents

| Key | Title | Checks | Runs in |
|---|---|---|---|
| V1 | [Analytic checks](V1_analytic_checks.md) | Every numbered result of R1 to R10 against a closed form or an independent computation | `examples` and `pytest` jobs |
| V2 | [Integration convergence](V2_integration_convergence.md) | Quadtree against shoelace on the walls of a real section as the leaf shrinks; the default leaf; the probe setting [R7] | `examples` job |
| V3 | [Mesh convergence and element quality](V3_mesh_convergence.md) | Both shell meshers at four sizes: quality, distance from the mid-surface, volume, health detectors [R9] | `examples` job |
| V4 | [Golden numbers](V4_golden_numbers.md) | What the snapshots pin, how closely, and every time they moved | `pytest` job |
| V5 | [Published blades](V5_published_blades.md) | Lofts of five public windIO blades against the planform of their files | Maintainer's machine (private catalogue) |
| V6 | [Consumer compatibility](V6_consumer_compatibility.md) | Downstream test suites against the kernel's `main` | `consumers` job (off); by hand |
| V7 | [Manufactured solutions and independent tools](V7_manufactured_and_independent.md) | A self-similar blade's field, jet, rates, derivatives and inverse map to round-off; invariants of any valid blade; section regions and layered-solid region volumes against OpenCascade; both solid meshes against Gmsh | `pytest` job; `fuzz` workflow |
| V8 | [Limitations](V8_limitations.md) | What the kernel does not model, its approximations, fixed thresholds and open gaps | Reading; each row links its check |
| V9 | [Published benchmark sections](V9_benchmark_sections.md) | Sections from the literature built from their published geometry: an isotropic NACA 0012 against published 3D finite elements, a box against its closed form, a NACA 2412 with webs against its published contour | Maintainer's machine (data checkout) |
| V10 | [Published blades against their own definitions](V10_published_blade_definitions.md) | A windIO blade's spar-cap arcs and its `rthick` between aerofoils against its own file | Maintainer's machine (data checkout) |

## Findings

Writing V found three defects, logged in the
[blade bug log](../d/D7_bug_log/blade.md) and fixed in a separate pull request:

- [BG-063](../d/D7_bug_log/blade.md#bg-063): the `sheet_intersection` health detector
  reports crossings that are not there, and never runs on a partition mesh.
- [BG-064](../d/D7_bug_log/blade.md#bg-064): the `mid_surface_fold` detector flags the
  trailing-edge ridge.
- [BG-065](../d/D7_bug_log/blade.md#bg-065): the ruled-strip mesher, the default for
  `shell_mesh(geo)`, put nose nodes off the skin mid-surface, and its geometric
  error did not fall with $h$.

V6 also records one downstream test that fails against `main`.

```{toctree}
:maxdepth: 1
:caption: V documents

V1_analytic_checks
V2_integration_convergence
V3_mesh_convergence
V4_golden_numbers
V5_published_blades
V6_consumer_compatibility
V7_manufactured_and_independent
V8_limitations
V9_benchmark_sections
V10_published_blade_definitions
```
