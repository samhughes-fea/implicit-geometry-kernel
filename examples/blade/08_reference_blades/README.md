# 08 · Reference blades

Published windIO 2.0 blades from the private [reference-blades](https://github.com/samhughes-fea/reference-blades)
catalogue, read by `BladeGeometry.from_windio` (decision 0027), lofted and cut with
the kernel. This pass draws the five IEA and NREL windIO files (NREL 5 MW, IEA 3.4 /
10 / 15 / 22 MW). The catalogue keeps a derived windIO file beside each legacy
sector-layup file, so those blades read the same way. Catalogue `BladeConcept` keys on a
made-up planform (not these YAML files) live in [09_blade_concepts](../09_blade_concepts/).

The catalogue is the **only** git history those YAML/PDF files belong in. Following
its [RULES.md](https://github.com/samhughes-fea/reference-blades/blob/main/RULES.md),
this repository never copies them in and never records the catalogue as a
submodule. The script looks for a separate checkout at `REFERENCE_BLADES_DIR`, then at
the git-ignored `reference_blades/` in the kernel root
([`_shared/reference_catalogue.py`](../../_shared/reference_catalogue.py)).

If neither exists the script prints a one-line notice and exits 0, so
`scripts/run_examples.py` stays green in CI.

```bash
git clone https://github.com/samhughes-fea/reference-blades.git reference_blades
pip install -e ".[plots,reference]"
python examples/blade/08_reference_blades/reference_blades.py
# or, with a checkout elsewhere:
REFERENCE_BLADES_DIR=/path/to/reference-blades python examples/blade/08_reference_blades/reference_blades.py
```

Optional Gmsh OML probe (IEA 15 MW only; skipped if `gmsh` is not installed).
The kernel does not depend on or advertise Gmsh. If present locally, the script
may write a gitignored `figures/iea15/oml.msh` as a ThruSections experiment on
`oml_polyline` rings, not a conformal wall-strip mesh.
`figures/iea15/mesh_closeup.png` shows those triangles in the same short z-window.

Figures are per blade under `figures/<stem>/` in five visualisation folders.
Unnamed 3-D PNGs use the leading-edge camera; `*_te.png` is the trailing-edge twin.

```
figures/<stem>/
  cross_sections/sections.png   (4×4 grid, shared root-anchored window)
  cross_sections/01.png … 16.png   (root window | station window)
  csg_mesh/01.png … 16.png         (constructive | occupancy | property QT; bays | nodes | property by label)
  regions/{root,transition,max_chord,span70,tip}.png
  regions/{root,transition,max_chord,span70,tip}_te.png
  region_cutaways/{root,transition,max_chord,span70,tip}.png
  region_cutaways/{root,transition,max_chord,span70,tip}_te.png
  planform/{axes,structure}.png
  full_blade/{elevation,plan,iso,closeups,closeups_te}.png
```

`csg_mesh/` is a 2×3 of constructive polygons, `wall_meta` occupancy, and the
property quadtree (union + by label), then cell bays and mid-surface nodes (`h`).
Not the optional IEA 15 Gmsh `mesh_closeup.png`.

Regen also writes debug dumps `mids.obj` / `mids.vtk` / `samples.npz` at the stem root
(gitignored). PNGs stay committed.

**Planform** splits outline vs structure: `axes.png` is LE/TE plus pitch and the
thin-wall geometric centroid (midline × thickness); `structure.png` is LE/TE plus live web
loci from `shell_graph()`. A comparison of centroid routes is
[14 geometric centroid](../14_geometric_centroid/).

**Coloured wall strips** (`full_blade` elevation / plan / iso, region close-ups,
region cutaways) loft the **authored `WallRegionGraph`** with `loft_mapped_strips`.
`shell_graph()` is still the 2-D assemble view. Colour on loft views is **region role**
(`RETRO_PANELS`); `cross_sections/sections.png` is a 4×4 span grid (navy/red/teal by kind). The blade's
tip closure (part of the skin) is drawn at the tip. Region cutaways drop suction-side loop
roles (`bay_su_*` included). Cross-section exaggeration on the orthographic views is
**stated in the title**.

The kernel now also exposes the geometry primitives that make a real feature field
possible (`FeatureTable`, `TagNode`, `LoftedPolygonSDF`, `wall_meta`,
`GeometrySolver`, `station_network` / `station_network_from_meta`) without importing
Gmsh. Small worked examples: [10 loft oracles](../10_loft_oracles/),
[11 station network](../11_feature_station_network/).

![NREL 5 MW stations](figures/nrel5mw/cross_sections/sections.png)

![NREL 5 MW planform axes](figures/nrel5mw/planform/axes.png)

![NREL 5 MW planform structure](figures/nrel5mw/planform/structure.png)

![NREL 5 MW elevation](figures/nrel5mw/full_blade/elevation.png)

![NREL 5 MW close-ups](figures/nrel5mw/full_blade/closeups.png)

![NREL 5 MW close-ups TE](figures/nrel5mw/full_blade/closeups_te.png)

![NREL 5 MW max-chord cutaway](figures/nrel5mw/region_cutaways/max_chord.png)

![IEA 15 MW stations](figures/iea15/cross_sections/sections.png)

![IEA 15 MW Gmsh close-up](figures/iea15/mesh_closeup.png)

## What is taken from the file

| windIO | Kernel |
|---|---|
| `outer_shape` airfoil coordinates at spanwise stations | `Station` foils (linear 2-D blend between them) |
| `outer_shape` chord, twist, `section_offset_y` | span tables on `BladeGeometry` (`interpolate`) |
| `reference_axis` x, y | span table `offset` (sweep, prebend) |
| shell / skin / triax, any `spar_cap`, glass layers tagged `web:` | geometric wall gauges `f(z)` |
| `structure.webs` + `anchors` `start_nd_arc` / `end_nd_arc` | span table `web_positions` (`x/c` at each `z`; no 2D-F overlay) |
| spar/cap layer `nd_arc` windows | span table `cap_windows` and `WallRegionGraph` cap anchors |
| (no tip block in the file) | `BladeGeometry.tip_closure`, standard on every blade (skin partition and skin gauge at the tip) |

`section_at(z)` and `oml_polyline(z)` share `interpolate`. Chord/twist/offset follow the
YAML tables, not only the airfoil-change stations. Airfoils are not 3-D-morphed.
Materials, plies and Gmsh stay out of the kernel.

Web chord fractions and cap windows come from the published `nd_arc` grids at each
span station. Contrast with root-anchored metres in
[02_web_placement](../02_web_placement/). Cores stay solids. The mesh is the skin-mid
loop; constitutive OFFSET lives on `offset_regions()`.

Cuts at the five landmarks (root, transition, max chord, 70% span, tip). An
infeasible station is left blank on the gallery and printed.
