# V5 · Reference blades

## 1. Purpose

V1 to V3 use made-up sections and blades, chosen so that the right answer is
known. This document checks the kernel on published blades: that the loft of each
reproduces the planform its file states, and that the section and mesh products
build along the whole span. The blades are read from the private
[reference-blades](https://github.com/samhughes-fea/reference-blades) catalogue,
which holds openly licensed and restricted inputs. Its rules allow summary numbers
and figures of open blades in public repositories, and nothing else: no aerofoil
coordinates, layups or planform tables are copied here
([decision 0010](../decisions/0010-no-private-data.md)).

## 2. Blades

The five windIO 2.0 blades of the catalogue, all openly licensed:

| Blade | Length (m) | Aerofoil stations | Largest chord (m) | at $z$ (m) |
|---|---|---|---|---|
| NREL 5 MW | 61.500 | 9 | 4.6520 | 14.350 |
| IEA Wind 3.4 MW | 63.000 | 9 | 4.2978 | 16.258 |
| IEA Wind 10 MW | 96.755 | 8 | 6.0157 | 20.018 |
| IEA Wind 15 MW | 117.000 | 10 | 5.7648 | 23.878 |
| IEA Wind 22 MW | 137.800 | 16 | 7.2198 | 24.804 |

Each is loaded as in [blade 08](../../examples/blade/08_reference_blades/README.md):
stations at the file's aerofoil positions, chord, twist, pitch axis and reference
axis as span tables, webs and cap edges from the file's arcs, and the region graph
from its layers. The example's `load_windio` assembles the blade from the kernel's
windIO helpers (`blade.windio`, `blade.windio_arc`, `WallRegionGraph.from_windio_structure`);
the kernel has no one-call windIO reader.

## 3. Results

### 3.1 The planform

[Blade 22](../../examples/blade/22_reference_planforms/README.md) compares each loft
with its file:

| Check | Largest error over the five blades | Asserted |
|---|---|---|
| The cut's chord at every chord knot | $3\times10^{-11}$ relative | $10^{-9}$ |
| The cut's twist at every twist knot | $5\times10^{-10}$ deg | $10^{-9}$ deg |
| Extent of the placed outer mould line along the twisted chord line, against the chord | $3\times10^{-16}$ of chord | $10^{-9}$ |
| Largest lofted chord against the largest knot, and its position | equal; same $z$ | no overshoot, $10^{-9}$ m |

The second line measures the outline itself, after the twist, the pitch-axis
offset and the reference-axis offset of (R8.1) have been applied, so it checks the
placement as well as the span tables. The third is (R3.11) on real data: no span
law invents a chord larger than any the file gives.

```{figure} ../../examples/blade/22_reference_planforms/figures/reference_planforms.png
:alt: Chord over largest chord and twist against span fraction for five reference blades; lofted lines pass through the file's knots
:width: 100%

**Figure V5.1.** Lofted chord and twist (lines) of the five windIO blades through
the knots of their files (dots). Drawn by
`examples/blade/22_reference_planforms/reference_planforms.py`.
```

### 3.2 Sections and meshes along the span

[Blade 08](../../examples/blade/08_reference_blades/README.md) cuts each blade at 16
stations from root to tip and draws every wall, the property quadtree and the cell
bays; [blade 15](../../examples/blade/15_shell_mesh/README.md) meshes the NREL 5 MW
blade and the DOE RM1 tidal rotor at the default size. Their committed figures are
evidence that the products build on real blades, not that they are accurate:
accuracy is V1 to V3. The blade 15
meshes use the ruled-strip mesher; its station nodes are on the skin mid ring since
[BG-065](../blade/bug_log.md#bg-065) was fixed.

## 4. How it runs

The catalogue is private, and the kernel's CI has no access to it
([decision 0010](../decisions/0010-no-private-data.md)). Blade 08, 15 and 22 look
for a checkout at `REFERENCE_BLADES_DIR` (or `REFERENCE_BLADES`, or a sibling
`reference-blades` folder) and print a notice and exit 0 without one. So the checks
of this document run on a maintainer's machine, not in CI: they were last run on
2026-12-01 against `main` at 914ca3d. The figures in the example folders are
committed and are regenerated when the subject of an example changes.

## 5. What is not checked

- **Published structural results.** The catalogue also holds published section
  properties and blade masses, but those depend on materials, which are outside
  the kernel ([SCOPE](../project/scope.md)). They validate the packages built on
  the kernel.
- **Sector-layup inputs** (SNL 61.5, RM1 sector files and others) are not read by
  these examples yet.
