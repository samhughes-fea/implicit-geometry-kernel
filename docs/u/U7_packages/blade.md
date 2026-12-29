# Span loft

↑ [docs](../../README.md) · [src](../../../src/implicit_geometry_kernel/blade/README.md) ·
[examples](../../../examples/blade/README.md) · [tests](../../../tests/blade/README.md)

`BladeGeometry` lofts a layout along a list of stations. A cut at span \(z\)
calls `SectionGeometry` and returns a `SectionCut` in the blade frame.

**Import:** `from implicit_geometry_kernel import BladeGeometry, Station, Airfoil`

Concepts: [taxonomy](../U10_blade_concepts/taxonomy.md).

The placement, thin-wall scaling, tilted and anchored webs, member stations, locked
resampling and partition patches are derived in
[R8 · Spanwise members and the loft](../../r/R8_loft_members.md). Known defects are in
the [loft bug log](../../d/D7_bug_log/blade.md).

## Contents

1. [Stations and interpolant](#stations-and-interpolant)
2. [In-memory objects](#in-memory-objects)
3. [Loft cut versus station result](#loft-cut-versus-station-result)
4. [Web freeze](#web-freeze)
5. [What the windIO reader decides](#what-the-windio-reader-decides)
6. [Products](#products)
7. [Examples](#examples)
8. [See also](#see-also)

---

## Stations and interpolant

A `Station` carries span \(z\), chord \(c\), geometric twist \(\theta\), pitch-axis
fraction, offset, and an `Airfoil`. `interpolate(z)` blends those scalars and the
aerofoil. `section_at(z)` then builds the section. Outer-mould and wall oracles
(`oml_polyline`, `oml_sdf`, `wall_mid_sdf`, `wall_meta`) are extra fields on the
same interpolant, not a second geometry engine. Skin+ply thickness is
`thickness_at` / `query()["thickness"]`; cavity IML uses `StackThickness` via
`cavity_sdf` ([which thickness?](../U3_how_to/geometry_to_mesh.md#which-thickness)).

```mermaid
flowchart LR
  Stations[StationList] --> Interp[interpolate_z]
  Interp --> SG[SectionGeometry]
  SG --> Cut[SectionCut]
  Cut --> Graph[shell_graph]
```

`BladeGeometry` requires `pitch_axis` (the \(\mathrm{S}\)-frame origin). There
is no implicit \(1/3\) fallback. Catalogue concepts compile through `BladeConcept`
([taxonomy](../U10_blade_concepts/taxonomy.md)).

---

## In-memory objects

`BladeGeometry` is a class of interpolants, not a frozen snapshot of every wall
along the span. Construction stores stations, layout, thickness laws, and web
freeze. A cut at span \(z\) is materialised on demand as a `SectionCut`. The
loftable `ShellGraph` is derived from that cut and is not stored on the geometry.

```mermaid
flowchart TB
  Concept[BladeConcept optional] --> Geom[BladeGeometry]
  Stations[Station tuple] --> Geom
  Spec[SectionLayout or catalogue spec] --> Geom
  Geom -->|"section_at z"| Cut[SectionCut]
  Cut --> Walls[SectionWall]
  Cut --> Cells[CellPolygon]
  Cut -->|"shell_graph"| Graph[ShellGraph]
```

```python
cut = geo.section_at(4.0)
w = cut.walls[0]
w.label, w.kind, w.points.shape
len(cut.cells)
cut.shell_graph().loop
```

| Role | Type | File |
|---|---|---|
| Loft owner | class `BladeGeometry` | [`blade/loft/loft.py`](../../../src/implicit_geometry_kernel/blade/loft/loft.py) |
| Input station | dataclass `Station` | [`blade/stations.py`](../../../src/implicit_geometry_kernel/blade/stations.py) |
| Cut at \(z\) | frozen dataclass `SectionCut` | [`blade/cut.py`](../../../src/implicit_geometry_kernel/blade/cut.py) |
| Wall / cell | frozen `SectionWall`, `CellPolygon` | same |
| Loftable graph | frozen `ShellGraph` | [`blade/shell_graph.py`](../../../src/implicit_geometry_kernel/blade/shell_graph.py) |
| Constructor compile | frozen `BladeConcept`, `SpanwiseScheme` | [`blade/concepts/concept.py`](../../../src/implicit_geometry_kernel/blade/concepts/concept.py) |

Public attributes on a built `BladeGeometry`:

- `stations` — sorted `tuple[Station, …]`
- `spec` — resolved layout. For a catalogue key this is a `SystemLayoutSpec` with
  `key`, `n_webs`, `web_anchoring`, `web_chord_fracs`, `n_ribs`
  ([taxonomy](../U10_blade_concepts/taxonomy.md))
- `layout` — catalogue key string when the spec has one
- `web_offsets` — LE freeze, metres from the leading edge, or `None`
- `transverse`, `stringers`, `ply_drops` — frozen member tuples
- `region_graph` — keyed `WallRegionGraph` ([`blade/topology/graph.py`](../../../src/implicit_geometry_kernel/blade/topology/graph.py))
- `n_airfoil_points`, `merge_cap_and_skin`

`Station` fields: `z`, `chord`, `airfoil`, `twist`, `pitch_axis`, `offset`.

`SectionCut` fields: `z`, `chord`, `twist`, `pitch_axis`, `offset`, `layout`
(authored concept token), `station_webs`, `station_family` (realised W and X),
`walls`, `cells`, `dropped_webs`, `dropped_web_indices`, `transverse`,
`stringers`, `host`, `scale`. `host` is the station `SectionMidlineHost`
(usually a `MultiCellSection`).

`SectionWall` fields: `label`, `kind` (`skin` / `web` / `cap`), `points` of shape
\((n, 3)\), `thickness`, `side`, `bonds`.

`CellPolygon` fields: `id`, `points`, `area`, `wall_labels`.

`ShellGraph` holds `loop`, `webs`, and `faces` of `ShellRun`. Caps are partitions
on the skin loop; webs are branches. Default `merge_cap_and_skin=False` keeps
stacked cap solids on `cut.walls`. `True` follows `shell_graph` runs (caps as
partitions, combined thickness).

The shell mesh (`mesh.shell_mesh`) carries a surviving name through a topology
event on persistent mesh lines ([geometry to mesh](../U3_how_to/geometry_to_mesh.md)).

---

## Loft cut versus station result

| | Loft | Station |
|---|---|---|
| Call | `BladeGeometry.section_at(z)` | `SectionGeometry.execute()` |
| Product | frozen `SectionCut` | frozen `SectionGeometryResult` |
| File | [`blade/cut.py`](../../../src/implicit_geometry_kernel/blade/cut.py) | [`section/spec/results.py`](../../../src/implicit_geometry_kernel/section/spec/results.py) |
| Solids / interiors | `cut.walls`, `cut.cells` | `result.section` (`MultiCellSection`) |
| Emit strips / loops | `cut.shell_graph()`; optional `shell_strips_from_graph` | gated `midline_strips`, `cell_wall_loops` |
| Properties | not on the cut | gated `properties_map` |

Do not merge `SectionWall` with `ShellMidlineStrip`, or `CellPolygon` with
`CellWallLoop`. Field tables: this page; [section Results](section.md#results).
Names: [glossary](../U9_glossary.md).

---

## Web freeze

Anchoring letter **Z** selects the conserved quantity (`blade.concepts.web_anchoring`).
Let \(f_k\) be an authored chord fraction, \(c(0)\) the root chord, and \(x\) the
blade-frame coordinate from the pitch axis (trailing edge positive).

$$
s_k^{\mathrm{LC}}(z)=f_k,
\qquad
\xi_k^{\mathrm{LE}}=f_k\,c(0),
\qquad
x_k^{\mathrm{PA}}=\mathrm{const}.
\tag{1}
$$

Pitch-axis webs are parallel to the pitch axis. Up to three primary slots are
uniform interiors of the root chord band; extra slots continue that lattice
(first extra at root TE):

$$
\Delta x=\frac{x_{\mathrm{TE}}(0)-x_{\mathrm{LE}}(0)}{n_{\mathrm{pri}}+1},\quad
x_i=x_{\mathrm{LE}}(0)+i\,\Delta x.
\tag{2}
$$

A web that does not intercept the inner skin at \(z\) is omitted. The same
authored index may seed later. Local-chord stations continue to slide with
\(c(z)\). Mapped loft identity follows \((1)\), not the catalogue LC table, when
PA or LE is in force. Standing loft rules: [bug_log.md](../../d/D7_bug_log/blade.md).

---

## What the windIO reader decides

`blade_from_windio` and `layer_extents_from_windio` follow the windIO 2 schema. Where the schema gives no
rule, or the reader departs from it, this is what they do.

| Question | What windIO says | What the kernel does |
|---|---|---|
| Values between two rows of a table (chord, twist, pitch axis, reference axis, layer thickness, arcs) | No rule | Straight lines. Other readers differ: WISDEM fits a PCHIP to every table, so the two agree at the rows and not between them. `span_interp="pchip"` does that for the outer shape's tables; layers stay on straight lines. |
| The aerofoil shape between two positions | `rthick` places it, and wins over `spanwise_position`. Without `rthick`, a PCHIP over `spanwise_position`. Points are paired at the same share of the surface length. | One bay at a time, between its two aerofoils, so that the thickness ratio follows `rthick` where the file has it. `rthick` itself is read through a PCHIP. Points are paired at the same chord fraction, a known departure (BG-307, #722): halfway from a circle to an aerofoil of 0.4 thickness ratio, windIO's pairing gives 5.5 % less area. `airfoil_morph="pchip", relative_thickness=None` puts one PCHIP through all the aerofoils over the span, so the thickness may leave `rthick`; it is refused where they are too far apart for it unless `span_sampling="flag"` is given. |
| Where arc 0 is on an open trailing edge | The middle of the base | Taken from the file where its widths in metres show it. Where they do not, the corner of the suction side, which is a known departure (BG-287, #695). The reader then warns with the largest move, half a base, unless the base is under a thousandth of the arc. Pass `arc_convention="with_base"` for the schema's rule. |
| Where a width in metres starts on an open trailing edge | No rule | At the corner of its own side, whatever the convention (BG-226). |
| Which counts where a web's arcs and its plane (`plane_intersection`) differ | The plane defines the arcs. | The arcs. `blade_from_windio` warns where the lean of the arcs' line differs from the plane's and another way of writing the arcs fits it three times better: from the pressure side's trailing edge, or with the twist's sign turned. It compares planes with `rotation` 0 over at least six rows, says nothing where the choice of blend between aerofoils could explain the difference, and leaves the reading alone. `anchor_source="planes"` takes the planes instead, as below. |
| Whether a strip that starts at the trailing edge covers an open base too | Yes where its arc counts the base. Nothing for a width. | It does, on top of its width: the whole base on one side's strip with `trailing_edge="pinch"`, shared by the two with `"medial"`. A `clamp` event gives the area (BG-292, #702); read it by placing the layers inside `capture_events()`. |
| A layer on a web that covers only part of it | Allowed: the layer's arcs run from 0 to 1 along the web | Refused with a `ValueError` that names the layers and the part each covers (BG-290, #699), by `blade_from_windio` and `layer_extents_from_windio`. |
| Where a web starts and stops along the span | Its arc tables | There too, but no further than its own layers have thickness (BG-142). |
| How thick a wall is | Its layers say | The skin, cap and web layers added, cores left out; every web takes the thickest web's ([V8](../../v/V8_limitations.md)). The names decide which layers those are, unless `skin_id` and `cap_id` do. A wall with no such layer is a placeholder of 2.5 mm (skin), 5 mm (cap) or 4 mm (web); the reader warns only where a file with webs names no cap. |
| A pitch axis within 5 % of the chord of either edge | Allowed | Moved to 5 %, with a `clamp` event. |
| A missing value in a table | Not allowed | Refused with a `ValueError` that names the table and the row (BG-306, #721), in every table the reader takes: the reference axis, chord, twist, `section_offset_y`, `rthick`, aerofoil positions and coordinates, and the thickness, arcs, widths and plane offsets in `structure`. |
| A span position given twice | Meant to be refused, but the schema's rule does not catch it | A step: both values are read, and the shell mesh has a row there (BG-273). |
| Two rows closer together than the thickness, or the width in metres, that comes or goes between them | No rule | A step, not a taper (BG-273, BG-284). |

### Webs and caps by the file's planes

A file can give a web, or the middle of a spar cap, twice: as arcs and as a plane. The two do not always agree.
By default the arcs count. To place them by the planes:

```python
geo = blade_from_windio("blade.yaml", anchor_source="planes")
extents, skipped = layer_extents_from_windio("blade.yaml", geo)   # follows geo
```

- **Webs** get both feet where their plane meets the section, so they lie in it over the whole span of its offset
  table. **Caps** get their middle from the plane and end half their `width` in metres to either side.
  Panels, cores and layers whose arcs refer to these anchors follow. The derivation is
  [R3, Section 3.11](../../r/R3_span_laws.md#311-a-windio-files-planes).
- **A file with no planes** is refused with a `ValueError`: nothing in it could be placed by them.
- **A web or a cap without a plane**, in a file that has others, stays on its arcs, and a warning names it.
- **Refused by name:** a plane that misses the section or meets a side twice, a plane that gives a middle and no
  width, `plane_type2`, and a plane on another curve than the reference axis.
- `layer_extents_from_windio` takes the choice from the blade it is given. Pass it `anchor_source` only to
  overrule that, or where the blade was not read from a windIO file.
- With `concept` the layout is the concept's, not the file's, so the choice has no effect on the blade.
- Span positions are added where the arcs bend, so reading the blade and placing its layers take longer than by the arcs.

A layer the reader cannot place (no thickness, no arcs, or a web the file does not have) is not an error:
`layer_extents_from_windio` returns its name in `skipped`. A layer whose edge crosses from one panel of the
section into the next between two span samples is a little narrow there; more samples (`zs`) shrink the loss
(BG-289, #698). A windIO 1.x file, an aerofoil with no coordinates and a file with fewer than two aerofoil
positions are refused.

Most of these are readings that another tool may make otherwise, so compare at the file's own rows when you
check the kernel against one. [V7](../../v/V7_manufactured_and_independent.md) does so with WISDEM on a
made-up blade.

---

## Products

The blade as one field between stations, and the sections consumers read from it,
are in [blade field and probe](blade_field.md).

`section_at` yields `SectionCut` (solids on `walls`, interiors on `cells`,
loftable graph on `shell_graph()`). Caps remain solids; conformal strips are
skin-mid plus web branches. Write helpers: `write_oml`; `mesh.write_mid_surfaces` writes the shell mesh.

Public names: [glossary](../U9_glossary.md) (loft group). On this package:
`Airfoil`, `Station`, `SkinRegion`, `ShearWeb`, `Stringer`, `TransverseMember`,
`PlyDrop`, `BladeGeometry`, `BladeConcept`, `SectionCut`, `SectionWall`,
`CellPolygon`, `shell_graph`, `WallRegionGraph`.

---

## Examples

| Folder | Shows |
|---|---|
| [01_loft_and_cut](../../../examples/blade/01_loft_and_cut/) | Tapered twisted loft, cuts |
| [02_web_placement](../../../examples/blade/02_web_placement/) | Chord fractions versus offsets; dropped webs |
| [03_airfoils_and_root_transition](../../../examples/blade/03_airfoils_and_root_transition/) | NACA, ellipse, flatback; circular root |
| [04_airfoil_families](../../../examples/blade/04_airfoil_families/) | CST, \(t/c\) family, NACA 5/6 |
| [05_span_laws](../../../examples/blade/05_span_laws/) | Linear `TableLaw` and `PlyDrop` ramps |
| [06_blade_queries](../../../examples/blade/06_blade_queries/) | Thickness field, batched query, validate |
| [07_mid_surfaces](../../../examples/blade/07_mid_surfaces/) | Shell-mesh mid-surface OBJ next to the OML |
| [09_blade_concepts](../../../examples/blade/09_blade_concepts/) | Catalogue concepts on a synthetic planform |
| [10_loft_oracles](../../../examples/blade/10_loft_oracles/) | `oml_sdf`, `wall_mid_sdf`, `wall_meta` |
| [13_planform_csv_roundtrip](../../../examples/blade/13_planform_csv_roundtrip/) | `read_planform_csv`, `write_windio(version="2.0")` |
| [14_geometric_centroid](../../../examples/blade/14_geometric_centroid/) | Geometric centroid of the walls (three routes) |
| [15_shell_mesh](../../../examples/blade/15_shell_mesh/) | Conformal `shell_mesh` twin ([geometry to mesh](../U3_how_to/geometry_to_mesh.md)) |
| [19_loft_checks](../../../examples/blade/19_loft_checks/) | Checks of R8 (Figure R8.1) |

---

## See also

- Names: [glossary](../U9_glossary.md)
- Frames: [which array](frames.md#which-array)
- One station: [section](section.md)
- Hand-off types: [contract](../U8_data_contract.md)
- Catalogue / LC/LE/PA: [taxonomy](../U10_blade_concepts/taxonomy.md)
- Geometry to mesh: [geometry_to_mesh.md](../U3_how_to/geometry_to_mesh.md)
- Loft bug log: [bug_log.md](../../d/D7_bug_log/blade.md)
- Structure probes: [STRUCTURE_PROBES](../../internal/blade/reports/STRUCTURE_PROBES.md)
- Graphify EXTRACTED (no next kernel step): [GRAPHIFY_EXTRACTED_NEXT](../../internal/blade/reports/GRAPHIFY_EXTRACTED_NEXT.md)
