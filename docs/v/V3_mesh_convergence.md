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
  no size uses, and so does any mesh sized by `n_span`, `h_over_c`, `region_h` or
  `refine`.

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
| ruled | 0.12 | 4082 | 4346 | 85.1–94.9 | 0.054 | 0.981 | $4.7\times10^{-3}$ | 8.90 | 2 |
| ruled | 0.08 | 4686 | 4972 | 85.1–94.9 | 0.054 | 0.988 | $3.3\times10^{-3}$ | 5.86 | 1 |
| ruled | 0.05 | 17678 | 18316 | 85.1–94.9 | 0.054 | 0.992 | $2.1\times10^{-3}$ | 3.71 | 6 |
| ruled | 0.03 | 40901 | 41986 | 85.1–94.9 | 0.054 | 0.997 | $1.3\times10^{-3}$ | 1.64 | 13 |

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
| ruled | 0.12 | 1.74 mm | 1.31 | $-4.6\times10^{-3}$ |
| ruled | 0.08 | 1.74 mm | 1.31 | $-3.6\times10^{-3}$ |
| ruled | 0.05 | 1.74 mm | 1.31 | $-3.4\times10^{-3}$ |
| ruled | 0.03 | 1.74 mm | 1.31 | $-3.5\times10^{-3}$ |

- **Partition.** Station nodes lie on the mid ring to round-off. The chord-to-arc
  height is $\varepsilon$ while the sagitta edge governs the nose and falls once
  $h$ is shorter. The volume error falls with $h$.
- **Ruled.** Station nodes near the nose lie up to 1.74 mm (0.12 % of the root
  chord) inside the mid ring, and 0.1 to 0.2 mm off it aft of mid-chord. The
  chord-to-arc height is $1.31\varepsilon$ at every size, and the volume error stops
  falling at $-3.5\times10^{-3}$. Refining the ruled mesh does not bring it closer to
  the geometry. This is logged as [BG-065](../blade/bug_log.md#bg-065).

```{figure} ../../examples/blade/21_mesh_refinement/figures/mesh_refinement.png
:alt: Left, element count against target edge for both meshers; centre, largest chord-to-arc height over epsilon, flat at 1.31 for the ruled mesher and at or below 1 for the partition mesher; right, distance of the root station nodes from the skin mid ring, zero for the partition mesher and up to 1.7 mm at the nose for the ruled mesher
:width: 100%

**Figure V3.1.** Left: element count. Centre: the realised (R9.4) at the root, rib
and tip stations. Right: the root station's nodes at $h = 0.08$ m, distance from
the skin mid ring against distance from the leading edge (partition nodes are on
the ring and plotted at the axis floor). Drawn by
`examples/blade/21_mesh_refinement/mesh_refinement.py`.
```

### 3.3 Health detectors on clean meshes

`mesh.health.run_mesh_health` at $h = 0.08$ m:

| Mesher | `sheet_intersection` | Crossings found by an exact test | `mid_surface_fold` | `edge_over_target` |
|---|---|---|---|---|
| partition | 0 | 0 | 76, all on the TE ridge, dihedral 156.4°–156.6° | 6, rib triangles, 1.5–2.05 |
| ruled | 347 | 0 | 76, all on the TE ridge, dihedral 156.5°–156.7° | 0 |

- **`sheet_intersection`** reports 347 crossings of the two trailing-edge sheets on
  the ruled mesh. An exact segment–triangle test finds none: the detector's test
  (each triangle straddles the other's plane) is necessary for a crossing but not
  sufficient, and pairs that share one node are not skipped. It looks only at
  regions named `te_su` and `te_pr`, so on a partition mesh, whose regions are named
  after the cut's partitions, it never runs. Logged as
  [BG-063](../blade/bug_log.md#bg-063).
- **`mid_surface_fold`** flags every bay of the trailing-edge ridge. The dihedral
  there is about $180° - \beta$, with $\beta \approx 24°$ the NACA 2418
  trailing-edge wedge angle: a corner of the geometry, not a fold of the mesh. Logged as
  [BG-064](../blade/bug_log.md#bg-064).
- **`edge_over_target`** flags six rib triangle edges of the partition mesh at 1.5
  to 2.05 times the target edge: the fill joins ring nodes the skin placed, so its
  edges follow them. It is a warning by design.

## 4. Conclusions

1. Both meshers produce valid, well-shaped quads at every size tried, and quality
   improves with refinement.
2. The partition mesher meets (R9.4): its nodes are on the mid-surface and its
   chords within $\varepsilon$. Its volume error falls with $h$.
3. The ruled mesher, which `shell_mesh(geo)` uses by default, does not: its nose
   nodes are off the mid-surface by 0.12 % of chord and its error does not fall
   with $h$ (BG-065). Until that is fixed, a consumer that needs a converged
   geometry should mesh with `h` (partition) rather than `h_over_c`.
4. Two health detectors report false positives on clean meshes (BG-063, BG-064), so
   their counts are not a verdict on a mesh.

## 5. Checks in CI

| Check | Asserted | Where |
|---|---|---|
| Invariants at every size, both meshers | no problem | blade 21, check 1 |
| Quad quality, both meshers | angle above 60°, Jacobian above 0.85, skew below 0.35, warp below 0.1 | blade 21, check 2 |
| Partition nodes on the mid ring; chord height | below $10^{-9}$ m; at most $1.02\varepsilon$, below $0.95\varepsilon$ at 0.03 m | blade 21, check 3 |
| Partition flux | falls with $h$, below $2\times10^{-3}$ at 0.03 m | blade 21, check 4 |
| Health hits | no real crossing; folds only on the TE partitions | blade 21, check 5 |

The ruled mesher's fidelity is printed, not asserted, while BG-065 is open; the fix
adds the partition mesher's assertions for it.
