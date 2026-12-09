# V3 · Mesh convergence and element quality

## 1. Purpose

[R9](../r/R9_shell_mesh.md) derives how the shell mesh is sized and placed: the
target edge, the sagitta edge that keeps every chord within $\varepsilon$ of the
mid-surface (R9.4), and the invariants every mesh must hold (R9.14).
[V1](V1_analytic_checks.md) checks each formula on its own. This document refines
whole meshes of one blade and measures what a consumer sees: element quality,
how far the mesh lies from the geometry it represents, and whether that distance
falls as the mesh is refined. It also runs the mesh health detectors on the clean
meshes, to see whether they report anything that is not there.

## 2. Case

One blade, built in [blade 21](../../examples/blade/21_mesh_refinement/README.md):
`2D-F-LC-0R` on a NACA 2418, chord 1.5 m at the root to 0.8 m at the tip over
6 m, twist 8° to 0°, pitch axis at $0.3c$, skin 6 mm, caps 12 mm, webs 6 mm, a rib
at $z = 3$ m. $\varepsilon = 0.0015c$.

It is meshed at $h$ = 0.12, 0.08, 0.05 and 0.03 m by both shell meshers:

- **partition** (`method="partition"`), the (t, z) mesher of decision 0015, which
  `shell_mesh(geo, h=...)` uses by default;
- **ruled** (`method="ruled"`), the ruled-strip mesher, which `shell_mesh(geo)` with
  no size used, as did any mesh sized by `n_span`, `h_over_c`, `region_h` or
  `refine`. It was deprecated in 0.9.7 and removed in 0.9.9. Its rows below are
  the 0.9.7 record; the example and Figure V3.1 now run the partition mesher only.

The measures are:

- **Quality** of the skin and web quads, from `mesh.element_quality`: corner angles,
  skew, the scaled Jacobian, warp and aspect ratio.
- **Fidelity** at the root, rib and tip stations, which every mesh shares: the
  distance of each station node from the skin mid ring of the cut
  (`shell_graph().loop_polygon()`, R6.2), and the largest distance of the mid ring
  from the mesh's polygon, over $\varepsilon$ (the realised (R9.4)).
- **Flux.** $\sum_e \mathbf{a}_e\cdot\mathbf{x}_e$ over the skin quads, in the
  $(x, y)$ plane, over twice the volume enclosed by the mid ring (Simpson over 61
  cuts). It equals 1 for a closed surface on the mid ring (R9.13), so its deviation
  measures the mesh's volume error.

## 3. Results

### 3.1 Size and quality

| Mesher | $h$ (m) | Nodes | Elements | Corner angles (°) | Skew | Jacobian | Warp | Aspect | Time (s) |
|---|---|---|---|---|---|---|---|---|---|
| partition | 0.12 | 3406 | 3627 | 79.9–100.1 | 0.112 | 0.895 | $5.2\times10^{-2}$ | 4.96 | 12 |
| partition | 0.08 | 3781 | 3994 | 85.1–94.9 | 0.054 | 0.968 | $1.0\times10^{-2}$ | 5.90 | 12 |
| partition | 0.05 | 8983 | 9338 | 85.1–94.9 | 0.054 | 0.991 | $3.2\times10^{-3}$ | 4.37 | 13 |
| partition | 0.03 | 24218 | 24860 | 85.1–94.9 | 0.054 | 0.992 | $2.2\times10^{-3}$ | 3.40 | 30 |
| ruled | 0.12 | 4258 | 4532 | 85.1–94.9 | 0.054 | 0.981 | $4.7\times10^{-3}$ | 8.85 | 2 |
| ruled | 0.08 | 4852 | 5152 | 85.1–94.9 | 0.054 | 0.988 | $3.4\times10^{-3}$ | 5.82 | 1 |
| ruled | 0.05 | 18111 | 18766 | 85.1–94.9 | 0.054 | 0.992 | $2.1\times10^{-3}$ | 3.69 | 6 |
| ruled | 0.03 | 40904 | 41992 | 85.1–94.9 | 0.054 | 0.997 | $1.5\times10^{-3}$ | 1.64 | 13 |

Skew, Jacobian and warp are the worst element; angles are the range over all quads.
Both meshers keep every hard invariant (R9.14) at every size.

- **The count does not grow as $h^{-2}$ at coarse $h$.** Between 0.12 and 0.08 m
  both meshes grow by about 10 %. At these sizes the chordwise edge is set by the
  sagitta edge at the nose and by the anchors, not by $h$; once $h$ is below the
  sagitta edge (about 30 mm at this root) the count grows faster than $h^{-2}$.
- **Quality improves under refinement** and is never poor: the worst corner angle
  is 79.9°, the worst Jacobian 0.895, both at the coarsest partition mesh.
  Warp falls roughly as $h$, the twist per bay.
- **Aspect ratio** is largest at coarse $h$, where the nose edge is the short
  sagitta edge and the span bay is $h$. It falls as $h$ approaches the sagitta edge.

### 3.2 Fidelity

| Mesher | $h$ (m) | Node off the mid ring | Chord-to-arc height / $\varepsilon$ | Flux $-1$ |
|---|---|---|---|---|
| partition | 0.12 | $2\times10^{-14}$ mm | 1.00 | $-4.1\times10^{-3}$ |
| partition | 0.08 | $3\times10^{-14}$ mm | 1.00 | $-2.8\times10^{-3}$ |
| partition | 0.05 | $3\times10^{-14}$ mm | 0.93 | $-1.6\times10^{-3}$ |
| partition | 0.03 | $3\times10^{-14}$ mm | 0.86 | $-8.3\times10^{-4}$ |
| ruled | 0.12 | $6\times10^{-14}$ mm | 0.84 | $-3.9\times10^{-3}$ |
| ruled | 0.08 | $6\times10^{-14}$ mm | 0.84 | $-3.2\times10^{-3}$ |
| ruled | 0.05 | $6\times10^{-14}$ mm | 0.84 | $-2.5\times10^{-3}$ |
| ruled | 0.03 | $6\times10^{-14}$ mm | 0.84 | $-2.3\times10^{-3}$ |

- **Partition.** Station nodes lie on the mid ring to round-off. The chord-to-arc
  height is $\varepsilon$ while the sagitta edge governs the nose and falls once
  $h$ is shorter. The volume error falls with $h$.
- **Ruled.** Station nodes lie on the mid ring to round-off and the chord-to-arc
  height is $0.84\varepsilon$: the nose is sized by the sagitta edge at every $h$
  tried. Before [BG-065](../d/D7_bug_log/blade.md#bg-065) was fixed its nose nodes lay
  up to 1.74 mm (0.12 % of the root chord) inside the ring, the height was
  $1.31\varepsilon$ at every size and the volume error stalled at
  $-3.5\times10^{-3}$. The volume error now falls to $-2.3\times10^{-3}$ but more
  slowly than the partition mesher's: between stations the ruled mesher lofts on
  blended cuts, not on the section at each $z$.

```{figure} ../../examples/blade/21_mesh_refinement/figures/mesh_refinement.png
:alt: Left, element count against target edge; centre, largest chord-to-arc height over epsilon, at or below 1; right, distance of the root station nodes from the skin mid ring, at round-off
:width: 100%

**Figure V3.1.** Left: element count. Centre: the realised (R9.4) at the root, rib
and tip stations. Right: the root station's nodes at $h = 0.08$ m, distance from
the skin mid ring against distance from the leading edge (the nodes are on the ring
and plotted at the axis floor). Partition mesher only since 0.9.9. Drawn by
`examples/blade/21_mesh_refinement/mesh_refinement.py`.
```

### 3.3 Health detectors on clean meshes

`mesh.health.run_mesh_health` at $h = 0.08$ m:

| Mesher | `sheet_intersection` | `mid_surface_fold` | `edge_over_target` |
|---|---|---|---|
| partition | 0 | 0 | 6, rib triangles, 1.5–2.05 |
| ruled | 0 | 0 | 0 |

- **`sheet_intersection`** reported 347 crossings of the two trailing-edge sheets on
  the ruled mesh, none real, and never ran on a partition mesh
  ([BG-063](../d/D7_bug_log/blade.md#bg-063)). It now tests crossings exactly (an edge of
  one triangle through the interior of the other) and pairs the trailing-edge
  sheets by partition, so it runs on both meshers and finds nothing on either.
- **`mid_surface_fold`** flagged every bay of the trailing-edge ridge, 76 hits at a
  dihedral of about $180° - \beta$ ($\beta \approx 24°$, the NACA 2418 wedge angle):
  a corner of the geometry ([BG-064](../d/D7_bug_log/blade.md#bg-064)). The ridge is now
  skipped; a fold anywhere else is still flagged.
- **`edge_over_target`** flags six rib triangle edges of the partition mesh at 1.5
  to 2.05 times the target edge: the fill joins ring nodes the skin placed, so its
  edges follow them. It is a warning by design.

### 3.4 Element Jacobian quality

The scaled Jacobian $\hat{J}$ and condition number $\kappa_J$ of (R9.21), both 1
for the ideal element, for the same meshes (`mesh.element_quality`), the Gmsh
benchmark mesh of the partition mesher's partitions (`mesh.gmsh.mesh_partitions`,
decision 0019), and at $h$ = 0.12 and 0.08 m the curved mesh
(`quadratic_shell_mesh`, `curved_jacobian_quality`). Worst element, median in
brackets:

| Mesher | $h$ (m) | Quads $\hat{J}$ | Quads $\kappa_J$ | Triangles $\hat{J}$ | Triangles $\kappa_J$ | 8-node $\hat{J}$ | 6-node $\hat{J}$ | 6-node $\kappa_J$ |
|---|---|---|---|---|---|---|---|---|
| partition | 0.12 | 0.985 (1.000) | 2.58 (1.05) | 0.575 (0.89) | 1.78 (1.13) | 0.962 | 0.574 | 1.79 |
| partition | 0.08 | 0.996 (1.000) | 3.03 (1.08) | 0.531 (0.93) | 1.96 (1.08) | 0.962 | 0.525 | 1.98 |
| partition | 0.05 | 0.996 (1.000) | 2.30 (1.06) | 0.519 (0.92) | 2.01 (1.09) | | | |
| partition | 0.03 | 0.996 (1.000) | 1.85 (1.05) | 0.576 (0.93) | 1.77 (1.09) | | | |
| ruled | 0.12 | 0.996 (1.000) | 4.48 (1.22) | 0.573 (0.93) | 1.91 (1.08) | 0.951 | 0.573 | 1.91 |
| ruled | 0.08 | 0.996 (1.000) | 3.00 (1.17) | 0.577 (0.94) | 1.77 (1.07) | 0.951 | 0.577 | 1.78 |
| ruled | 0.05 | 0.996 (1.000) | 1.98 (1.04) | 0.580 (0.95) | 1.76 (1.05) | | | |
| ruled | 0.03 | 0.996 (1.000) | 1.13 (1.02) | 0.581 (0.96) | 1.76 (1.05) | | | |
| Gmsh | 0.12 | 0.463 (0.997) | 2.29 (1.17) | 0.569 (0.91) | 1.81 (1.11) | | | |
| Gmsh | 0.08 | 0.307 (0.916) | 3.26 (1.40) | 0.574 (0.93) | 1.79 (1.08) | | | |
| Gmsh | 0.05 | 0.005 (0.896) | 186 (1.50) | 0.576 (0.93) | 1.78 (1.08) | | | |
| Gmsh | 0.03 | 0.152 (0.981) | 8.32 (1.95) | 0.579 (0.92) | 1.77 (1.10) | | | |

Every element of every mesh has $\hat{J} > 0$, so all pass the strict gate.

- **Skin and web quads** of both kernel meshers are nearly ideal in shape
  ($\hat{J} \ge 0.985$); their condition number is the aspect ratio the sagitta
  edge sets at the nose, and it falls under refinement. The Gmsh quads, recombined
  from triangles, are less regular: one at $h$ = 0.05 m is close to folding
  ($\hat{J} = 0.005$, $\kappa_J = 186$).
- **Curving the quads costs little.** The 8-node quads stay above 0.95: the
  mid-side nodes follow the surface without folding the element.
- **Rib and tip triangles** are the weakest elements of every mesher, at
  $\hat{J} \approx 0.52$ to 0.58. The nose skin nodes are spaced by the sagitta
  edge (R9.4), far closer than the fill's interior spacing $h$; the fill grades
  its interior points down to that spacing (R9.12), so the triangles at the nose
  stay close to equilateral and curving them costs almost nothing. Before the
  grading (plan D2) the fill joined three consecutive nose nodes into a flat ear
  (corner angles near 15°, 15° and 147°): $\hat{J} \approx 0.35$ linear and
  0.03 curved ($\kappa_J \approx 38$).

**Thresholds.** The hard gate (R9.14) refuses only $\hat{J} \le 0$, which no
correct mesh has. For an analysis mesh, the acceptable ranges of the Verdict
library {cite:p}`stimpson2007` are the recommended thresholds, available as
`mesh.quality.ACCEPTABLE` and passed to `check_shell_mesh(min_scaled_jacobian=...)`
when a consumer wants them enforced:

| Element | $\hat{J}$ at least | $\kappa_J$ at most |
|---|---|---|
| Triangle (3- and 6-node) | 0.5 | 1.3 |
| Quad (4- and 8-node) | 0.3 | 4 |

Every mesher's triangles meet the $\hat{J}$ range; their worst condition
number, 1.8 to 2.0, misses the triangle bound, and some quads at the nose
exceed the quad bound through aspect alone, which
(R9.4) chooses on purpose: an aspect a sagitta rule asks for is not a defect, so
the condition bound is advice, not a gate.

## 4. Conclusions

1. Both meshers produce valid, well-shaped quads at every size tried, and quality
   improves with refinement.
2. The partition mesher meets (R9.4): its nodes are on the mid-surface and its
   chords within $\varepsilon$. Its volume error falls with $h$.
3. The ruled mesher met it too once BG-065 was fixed, with a volume error that fell
   more slowly than the partition mesher's. It was removed in 0.9.9, so every mesh
   is now the partition mesher's, sized by `h`.
4. The health detectors report nothing false on a clean mesh since BG-063 and
   BG-064 were fixed.
5. No element of any mesh folds, linear or curved (R9.21). The weakest are the
   rib and tip triangles, at a scaled Jacobian above 0.5 in every mesh.

## 5. Checks in CI

| Check | Asserted | Where |
|---|---|---|
| Invariants at every size, both meshers | no problem | blade 21, check 1 |
| Quad quality, both meshers | angle above 60°, Jacobian above 0.85, skew below 0.35, warp below 0.1 | blade 21, check 2 |
| Station nodes on the mid ring; chord height, both meshers | below $10^{-9}$ m; at most $1.02\varepsilon$; partition below $0.95\varepsilon$ at 0.03 m | blade 21, check 3 |
| Partition flux | falls with $h$, below $2\times10^{-3}$ at 0.03 m | blade 21, check 4 |
| Health hits | no `sheet_intersection` or `mid_surface_fold` hit, both meshers | blade 21, check 5 |
| Quad Jacobian quality, both meshers | scaled Jacobian above 0.95, condition below 5 (R9.21) | blade 21, check 2 |
| No folded element, linear and curved | scaled Jacobian above 0 on every fuzzed blade | `tests/test_mesh_invariants.py`, `tests/test_jacobian_quality.py` |

`tests/test_mesh_fidelity_bg063_065.py` checks the same on a shorter blade in the
test suite.
