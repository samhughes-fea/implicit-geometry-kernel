# V5 · Published blades

## 1. Purpose

V1 to V3 use made-up sections and blades, chosen so that the right answer is
known. This document checks the kernel on published blades: that the loft of each
reproduces the planform its file states, and that the section and mesh products
build along the whole span. The blade files are read from a private data
checkout outside version control. Nothing computed from them is committed
([decision 0010](../decisions/0010-no-private-data.md),
[G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md)), so
this page gives what is checked and how closely, not the measured values.

## 2. Blades

The five windIO 2.0 blades of the catalogue, all openly licensed:

| Blade | Length (m) |
|---|---|
| NREL 5 MW | 61.5 |
| IEA Wind 3.4 MW | 63.0 |
| IEA Wind 10 MW | 96.8 |
| IEA Wind 15 MW | 117.0 |
| IEA Wind 22 MW | 137.8 |

Each is read by `BladeGeometry.from_windio`
([decision 0027](../decisions/0027-windio-reader-in-the-library.md)): stations at the
file's aerofoil positions, chord, twist (windIO's twist is $\theta$, placed with
`twist_sense="nose_down"`), pitch axis and reference axis as span tables, webs and cap
edges from the file's arcs, and the region graph from its layers.

## 3. Results

### 3.1 The planform

[Blade 22](../../examples/blade/22_published_planforms/README.md) compares each loft
with its file:

| Check | Asserted |
|---|---|
| The cut's chord at every chord knot | $10^{-9}$ relative |
| The cut's twist at every twist knot | $10^{-9}$ deg |
| Extent of the placed outer mould line along the twisted chord line, against the chord | $10^{-9}$ of chord |
| Largest lofted chord against the largest knot, and its position | no overshoot, $10^{-9}$ m |

All five blades pass. The third line measures the outline itself, after the twist, the pitch-axis
offset and the reference-axis offset of (R8.1) have been applied, so it checks the
placement as well as the span tables. The last is (R3.11) on real data: no span
law invents a chord larger than any the file gives.

### 3.2 Sections and meshes along the span

The published-blade gallery (formerly blade 08, now a worked example in the private
data repository, drawn with `implicit_geometry_kernel.plotting.blade`) cuts each blade
at 16 stations from root to tip and draws every wall, the property quadtree and the cell
bays; [blade 15](../../examples/blade/15_shell_mesh/README.md) meshes the NREL 5 MW
blade and the DOE RM1 tidal rotor at the default size. Both are
evidence that the products build on real blades, not that they are accurate:
accuracy is V1 to V3. The blade 15
meshes use the ruled-strip mesher; its station nodes are on the skin mid ring since
[BG-065](../d/D7_bug_log/blade.md#bg-065) was fixed.

## 4. How it runs

The blade files are private, and the kernel's CI has no access to them
([decision 0010](../decisions/0010-no-private-data.md)). Blade 08, 15 and 22 look
for a checkout at `PRIVATE_DATA_DIR` (or a git-ignored `private_data/` folder)
and print a notice and exit 0 without one. So the checks
of this document run on a maintainer's machine, not in CI: they were last run on
2026-12-01 against `main` at 914ca3d.

## 5. What is not checked

- **Published structural results.** The catalogue also holds published section
  properties and blade masses, but those depend on materials, which are outside
  the kernel ([SCOPE](../u/U0_introduction/scope.md)). They validate the packages built on
  the kernel.
- **Sector-layup inputs** (SNL 61.5, RM1 sector files and others) are not read by
  these examples yet.
