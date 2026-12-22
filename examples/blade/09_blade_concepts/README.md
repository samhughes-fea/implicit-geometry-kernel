# 09 · Blade concepts

Catalogue layouts (`BladeConcept` / `SYSTEM_TYPE_KEYS`) lofted on a **made-up**
planform. This is not a published turbine: airfoils, chord, and twist are invented.
Published windIO blades are drawn by the same `implicit_geometry_kernel.plotting.blade` figures in the private data repository's worked examples.

```bash
python examples/blade/09_blade_concepts/blade_concepts.py
```

Eighteen tokens share one 12 m loft: the original 20 m knots scaled uniformly
(span, chord, and wall gauges × 12/20). Circular root → NACA family, eleven
design knots, chord 1.08 → 1.44 → 0.45 m, twist 12° → −2°.

## Reading the shell maps

`figures/<concept>/conformal_maps/` contains paired LE and TE views at the root, transition, maximum chord, 70% span and tip. Run the following from the kernel root to rebuild them. Add `--keys 5D-F-PA-10R` to select one concept.

```bash
python examples/blade/09_blade_concepts/blade_concepts.py --conformal-maps-only
```

Each chart uses span and signed distance along the section midsurface, both in metres. Positive arc points toward the suction side (SS), negative toward the pressure side (PS). Zero follows the physical TE junction, or the most forward section point for the LE view. This flattening preserves section arc length. Read physical angles and areas from the 3D mesh measurements.

[5D transition TE map](figures/5D-F-PA-10R/conformal_maps/transition_te.png) · [Two-web control](figures/2D-F-LC-10R/conformal_maps/transition_te.png)

- **Partition map.** Bold edges separate named patches, including adjacent web bays on the same material. The reflection panel folds the PS mesh onto the SS mesh. Dots and crosses on TE charts mark the respective limits of the named closure at each row where it exists.
- **Quality maps.** Fixed scales show scaled Jacobian, maximum corner deviation from the ideal angle (90° for a quad, 60° for a triangle), aspect ratio and the largest ratio of shell volume across a shared edge. Shell volume is 3D element area times gauge. Volume jumps can also reflect changes in gauge and neighbours outside the displayed skin. Colour-bar extensions and panel extrema identify values beyond the plotted scale.
- **Patch measurements.** `patch_quality.csv` groups whole cells by region, edge, patch name and number of corners. It includes cells whose chart interior intersects the arc window, sums their shell volumes and identifies the worst aspect and Jacobian elements by zero-based mesh ID. The span limits are the nearest realised station rows to the gallery crop. Root and transition can cover the same rows. Windows overlap, so their volumes cannot be added to obtain a blade total.
- **Symmetry measurements.** `row_symmetry.csv` records row position, displayed half-width, node counts, maximum reflected-node gap and the physical SS and PS closure widths. Each displayed node is compared with the nearest opposite-side arc position on the same row, including neighbours just beyond the crop. The maximum is taken in both directions. A seam node counts on both sides. An empty closure width means the named run is absent. Use the gap to locate rows for inspection and the quality fields to assess their elements.

## Shared web-foot split experiment

The upper panels show the aft skin in the signed-arc chart. The lower panels unfold the two adjacent faces about the marked web foot. The original 5D mesh and both trial placements use the same outer boundaries. The three-sheet split introduced seven intersecting element pairs in the aft skin. [Trial method and results](blade_skin_quad_partitioning_maths_report.md#10-split-a-shared-web-foot-edge)

![5D trailing-edge interruption before and after the shared web-foot split](web_contact_trial/5D-F-PA-10R_0.08_auto_interruption_48.png)

## Pressure-cap subdivision at closure loss

The red dot marks the last shared vertex of the pressure cap and the closing TE face. Red edges show the new cut through the cap. The lower row enlarges the 0.126 mm span interval immediately inboard of the event. At 80 mm with automatic rows, the split removes the seven intersecting pairs from the previous trial. The sharpest remaining cap corner measures 4.25° in 3D. [Comparison across station settings](blade_skin_quad_partitioning_maths_report.md#11-subdivide-the-continuing-pressure-cap-at-closure-loss) · [Patch measurements](cap_subdivision_trial/patch_quality.csv)

![Pressure cap in the original 5D mesh, the previous layout, and the subdivision before and after smoothing](cap_subdivision_trial/5D-F-PA-10R_0.08_auto_48.png)

## Web anchoring

Catalogue tokens: [WX-Y-Z-NR taxonomy](../../../docs/u/U10_blade_concepts/taxonomy.md).
Code: `implicit_geometry_kernel.blade.concepts`.

All three modes use **hard-coded positions** in native units. For PA, `n_webs`
sets a uniform root lattice (up to three interiors); extra webs continue that
lattice (first extra at root TE).

| Mode | Quantity | Planform |
|---|---|---|
| `LC` | chord fractions | slide with local chord (not parallel to PA) |
| `LE` | metres from the LE (root chord as the stick) | track the LE / taper (not parallel to PA) |
| `PA` | blade-x from the pitch axis | **parallel to PA** — primary = uniform interiors of root `[x_LE, x_TE]`; secondary continues the same Δx (first extra at root TE) |

Primary/secondary **slots are PA-only**. LE/PA omit a web that misses
the inner skin (the same index may seed later). Rib count is required: `0R`
none, `4R` four faces, `10R` ten faces from just after the root through the tip.

| Key | Layout |
|---|---|
| `2D-F-LC-0R` | two webs, box cap, local chord, no ribs |
| `2D-F-LC-4R` | same, four ribs |
| `2D-F-LC-10R` | same, ten ribs |
| `2D-F-LE-0R` | two webs, box cap, leading-edge offsets, no ribs |
| `2D-F-LE-4R` | same, four ribs |
| `2D-F-LE-10R` | same, ten ribs |
| `2D-F-PA-10R` | two webs, box cap, PA blade-x (primary about PA), ten ribs |
| `3D-F-LC-10R` | three webs, box cap, local chord, ten ribs |
| `3D-F-LE-10R` | three webs, box cap, leading-edge offsets, ten ribs |
| `3D-F-PA-10R` | three webs, box cap, PA blade-x (primary about PA), ten ribs |
| `4D-F-PA-10R` | four webs, box cap, PA blade-x (three uniform primary + one lattice-step secondary), ten ribs |
| `5D-F-PA-10R` | five webs, box cap, PA blade-x (three uniform primary + two lattice-step secondaries), ten ribs |
| `0A-LC-0R` | no webs, no caps (skin only) |
| `0B-LC-0R` | no webs, one cap pair |
| `1B-F-LC-10R` | one flapwise web, one cap band, ten ribs |
| `2A-F-LC-10R` | two webs, no spar caps, local chord, ten ribs |
| `2C-F-LC-10R` | two webs, per-web cap patches, local chord, ten ribs |
| `2D-CN-LC-10R` | two webs, box cap, chord-normal webs, local chord, ten ribs |

Each concept compiles `BladeConcept(key)` → `BladeGeometry.from_concept`. The 3-D figures draw the kernel's shell mesh (`mesh.shell_mesh(geo, h=0.08)`): skin, caps and webs as quads, ribs and the tip closure as polygon cells, coloured by region. Unnamed 3-D PNGs use the leading-edge camera; `*_te.png` is the trailing-edge twin.

The shell-mesh plots label inter-web patches by side and bounding web numbers. For example, `PS cap 1-2` is the pressure-side cap between webs 1 and 2. The OBJ groups carry both web names.

Figures per key under `figures/<key>/`:

```
cross_sections/sections.png   (4×4 grid, shared root-anchored window)
cross_sections/01.png … 16.png   (root window | station window)
csg_mesh/01.png … 16.png         (constructive | occupancy | property QT; bays | nodes | property by label)
csg_mesh/te_01.png … te_16.png   (section nodes at the trailing edge, with shape and regime)
regions/{root,transition,max_chord,span70,tip}.png
regions/{root,transition,max_chord,span70,tip}_te.png
conformal_maps/{root,transition,max_chord,span70,tip}_{le,te}.png
conformal_maps/{patch_quality,row_symmetry}.csv
region_cutaways/{root,transition,max_chord,span70,tip}.png
region_cutaways/{root,transition,max_chord,span70,tip}_te.png
planform/{axes,structure}.png   (axes: LE/TE, pitch, thin-wall geometric centroid; structure: web loci + chordwise rib lines)
full_blade/{elevation,closeups,closeups_te,cutaway,cutaway_te}.png
```

`csg_mesh/` is a 2×3: constructive polygons (`emit_constructive_polygons`, including cores) | `wall_meta` occupancy | property quadtree (union of wall solids); cell bays | mid-surface nodes (`h`) | property occupancy by label on that same tree.
The node panels sample the cut's shell graph, including its actual trailing-edge closure or bond.

Regen also writes debug meshes at `figures/<key>/` (gitignored; same loft as the PNGs):

```
mids.obj / mids.vtk     full mapped loft (skins, webs, rib n-gons)
cutaway.obj / cutaway.vtk   same loft with suction skin omitted
samples.npz             station polylines, loft quads, all polygons + roles
```

![2D-F-LC-0R sections](figures/2D-F-LC-0R/cross_sections/sections.png)

![2D-F-LE-4R planform structure](figures/2D-F-LE-4R/planform/structure.png)

![2D-F-LE-10R close-ups](figures/2D-F-LE-10R/full_blade/closeups.png)

![2D-F-LE-10R close-ups TE](figures/2D-F-LE-10R/full_blade/closeups_te.png)

![2D-F-LE-10R elevation](figures/2D-F-LE-10R/full_blade/elevation.png)

![2D-F-LE-10R full blade without suction skin](figures/2D-F-LE-10R/full_blade/cutaway.png)

![3D-F-LC-10R full blade without suction skin](figures/3D-F-LC-10R/full_blade/cutaway.png)

![3D-F-LE-10R planform structure](figures/3D-F-LE-10R/planform/structure.png)

![4D-F-PA-10R planform structure](figures/4D-F-PA-10R/planform/structure.png)

![5D-F-PA-10R planform structure](figures/5D-F-PA-10R/planform/structure.png)

![4D-F-PA-10R transition shell mesh from the trailing edge](figures/4D-F-PA-10R/regions/transition_te.png)

![5D-F-PA-10R transition shell mesh from the trailing edge](figures/5D-F-PA-10R/regions/transition_te.png)

![5D-F-PA-10R transition aft skin in section coordinates](figures/5D-F-PA-10R/regions/transition_te_flat.png)

Each region has a leading-edge pair (`*_le.png`, `*_le_flat.png`) and a
trailing-edge pair (`*_te.png`, `*_te_flat.png`). The flat views plot the
skin nodes by span and signed section arc, measured from the edge named
in the filename. Outlines flag acute closure triangles and skewed quads.

```text
python examples/blade/09_blade_concepts/blade_concepts.py --region-flats-only
```

Use `--keys` to select concepts, or `--transition-te-only` to write only
the 3D and flat transition TE pair.
