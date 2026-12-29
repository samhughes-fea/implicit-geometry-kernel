# U8 · Data contracts

What the kernel hands downstream, field by field: each array's shape, units, frame
and sign. Section models read the **section jet**; shell models read the **shell
mesh** and its records. The older strip records are kept at the end for the
callers that still use them.

↑ [docs](../README.md) · theory [R11](../r/R11_blade_field.md),
[R12](../r/R12_frames_rates.md), [R13](../r/R13_sensitivities.md),
[R9](../r/R9_shell_mesh.md) · guide [blade field and probe](U7_packages/blade_field.md) ·
frames [U7 frames](U7_packages/frames.md)

## Contents

1. [Conventions](#conventions)
2. [What each consumer reads](#what-each-consumer-reads)
3. [The section jet](#the-section-jet)
4. [The shell mesh](#the-shell-mesh)
5. [Records on the mesh](#records-on-the-mesh)
6. [Provenance record](#provenance-record)
7. [Archive (.igk)](#archive-igk)
8. [Legacy strip records](#legacy-strip-records)

---

## Conventions

| Rule | Statement |
|---|---|
| Units | SI: metres, m², m⁴, radians; rates per metre of axis arc $s$ |
| `xyz` | The kernel's Cartesian order: $x$ chordwise, $y$ flapwise, $z$ spanwise from the root (R1.11). Mesh nodes, cut points and frame rows are in `xyz` |
| B | The blade frame in swapped (flapwise, chordwise) order (R1). An output that stores B says so in its `FIELD_FRAMES` |
| D | The axis section frame of decision 0035: rows $\mathbf{d}_1$ (chord, measured twist), $\mathbf{d}_2$, $\mathbf{d}_3$ (axis tangent) |
| Frame tags | Every output class with vector arrays declares `FIELD_FRAMES = {name: (frame, kind)}`; `frames.typed_field(obj, name).to(frame)` converts one (R1.30 to R1.33) |
| Pseudo-vectors | Angular velocities and Darboux vectors are `"pseudo"`: they map by $\det(\mathsf{M})\,\mathsf{M}$ |
| $s$ | Arc length along the reference axis from the root (decision 0044). $z$ is an input format; `ReferenceAxis.z_at(s)` and `arc_length(z)` convert |
| $t$ | A run's normalised chord-length parameter, $[0, 1]$; not material, it slides when a run's ends move (R11, Definition 2) |
| $a$, $n$ | Arc length around a wall (m, decision 0037) and distance along its laminate normal (m, decision 0036) |

---

## What each consumer reads

| Product | Call | Type | Version |
|---|---|---|---|
| A section of the blade | `blade.probe(field, s, plane="z" \| "normal")` | `SectionJet` | `SECTION_JET_VERSION` = (0, 7) |
| Design derivatives | `BladeField.derivative(p)` | `FieldDerivative` | R13 |
| The shell mesh | `mesh.shell_mesh(geo, h=)`, `quadratic_shell_mesh` | `ShellMesh`, `QuadraticShellMesh` | `ShellMesh.FRAME` = `"xyz"` |
| A section of the mesh | `mesh.probe_mesh(mesh, z)` | `MeshSection` | – |
| Per-node geometry | `mesh.node_records(mesh, geo)` | `NodeRecords` | – |
| Per-element layers | `mesh.assign_layer_extents(mesh, geo, extents)` | `LayerAssignment` | – |
| Rates of the layer shares with the layers' edges | `mesh.layer_share_rates(mesh, geo, extents)`, `SectionJet.layer_share_rates(extents)` | tuple of `blade.LayerShareRate` | – |

A consumer that may not import the kernel reads a jet by duck typing and checks
`jet.version >= (0, k)` for the members it needs; minor versions only add members.

---

## The section jet

`probe(field, s, plane)` returns a frozen `SectionJet`. Points are **plane
coordinates** $\boldsymbol\xi = (\xi_1, \xi_2)$: on `"z"` they are blade `xyz`'s
$(x, y)$ at $z = z(s)$; on `"normal"` they are along the plane's rotation-minimising
basis from the axis point (R11.8). `to_blade(xy)` places either in `xyz`.

### `SectionJet`

| Member | Shape, units | Meaning |
|---|---|---|
| `s`, `z` | m | Axis arc length and span position of the section |
| `plane` | `"z"` or `"normal"` | The plane probed |
| `placement` | `JetPlacement` | Where the section sits (below) |
| `provenance` | `JetProvenance` | Where its numbers come from (below) |
| `runs` | `dict[str, JetRun]` | Every run of the shell graph at $s$ (skin partitions, webs) |
| `cells` | `tuple[JetCell, ...]` | Closed cells, leading edge to trailing edge |
| `topology` | `JetTopology` | Runs at $s$ and the nearest events |
| `version` | `(int, int)` | Protocol version |
| `mid_surface()` | `MidSurface` | The walls as a graph: `points` $(n, 2)$ m in plane coordinates; `segments`, each `start`, `end` (point indices), `name`, `kind` (`"skin"`, `"web"`), `layers` (wall labels, inside first) |
| `wall(label)`, `walls` | `SectionWall` | Kind, thickness (m) and side of a wall, as the builder gives them at $z$ |
| `integrals(eccentric=True)` | `integration.ThinWallIntegrals` | Thin-wall area and second moments, each layer a strip at its own depth with its end faces (R11.12, R7.24); `eccentric=False` sums every layer on the mid-surface |
| `regions()` | `tuple[JetRegion, ...]` | Exact solid regions with their properties (R11.13) |
| `rates()` | `JetRates` | Span rates (R11.16, R12.8, R12.9) |
| `point_record(host, t, extents=None)` | `PointRecord` | Points of one run with frame, curvature and layers (R11.14) |
| `layer_assignment(extents)`, `point_layers(extents, host, t)` | layer reports | Layers per mid-surface segment, or per point (decision 0036). `layer_angles` gives each layer's fibre angle in rad about the wall's normal (out of the section on the skin, towards the trailing edge on webs) from the projected axis tangent, NaN for a layer with no fibre rule, `()` when no extent has one (decision 0051) |
| `layer_share_rates(extents)` | `tuple[blade.LayerShareRate, ...]` | Rate of each segment's layer shares with each layer edge (R9.47) |

### `JetPlacement`

| Field | Shape, units | Frame | Meaning |
|---|---|---|---|
| `s`, `z` | m | – | As on the jet |
| `point` | $(3,)$ m | `xyz` | Axis point $\mathbf{r}(z)$ |
| `frame` | $(3, 3)$ | rows in `xyz` | Rows $\mathbf{d}_1, \mathbf{d}_2, \mathbf{d}_3$ of D (R8.26) |
| `kappa` | $(3,)$ 1/m | D, pseudo | Darboux vector: bending, bending, twist rate $\kappa_3 = -\mathrm{d}\tau/\mathrm{d}s$ (R8.27) |
| `ds_dz` | – | – | $\mathrm{d}s/\mathrm{d}z \ge 1$ |
| `origin` | $(3,)$ m | `xyz` | Origin of plane coordinates: $\mathbf{0}$ on `"z"`, $\mathbf{r}(z)$ on `"normal"` |
| `basis` | $(3, 3)$ | rows in `xyz` | Plane axes $\mathbf{b}_1, \mathbf{b}_2$ and normal $\mathbf{b}_3$: the identity on `"z"`, $(\mathbf{u}_1, \mathbf{u}_2, \mathbf{d}_3)$ on `"normal"` |

### `JetProvenance`

| Field | Units | Meaning |
|---|---|---|
| `source` | – | `"field"` |
| `gap_bound_m` | m | The field's measured midpoint gap to the builder in the bay holding $z$ (R11.4); 0 at a station on `"z"` |
| `stations` | m | The bay's two stations |
| `fidelity` | m | The field's fidelity tolerance $\varepsilon$ |
| `unmatched` | count | Mid-surface vertices on no run, left at the builder's position |

### `JetRun`

| Field | Shape, units | Meaning, sign |
|---|---|---|
| `name`, `surface`, `kind` | – | Run name (`spar_cap_suction_surface`, a web, …); `skin` or `web`; colour class (`cap`, …) |
| `points` | $(n, 2)$ m | Plane coordinates at the builder's own $t$ |
| `t` | $(n,)$ | Normalised chord-length parameter |
| `a` | $(n,)$ m | Arc length along the jet's polyline from the run's first point |
| `tangent` | $(n, 2)$ | Unit tangent, along increasing $t$ |
| `curvature` | $(n,)$ 1/m | Signed: positive where the run turns anticlockwise in the plane (R11.11) |
| `z` | $(n,)$ m | Span position of each point (constant on `"z"`) |
| `length` | m | `a[-1]` |

### `JetCell`, `ThinWallIntegrals`, `JetRegion`

| Type | Field | Shape, units | Meaning |
|---|---|---|---|
| `JetCell` | `id`, `points`, `area`, `wall_labels` | –, $(n, 2)$ m closed, m², – | A cell's wall loop on the field and its walls |
| `ThinWallIntegrals` | `area`, `centroid`, `ixx`, `iyy`, `ixy` | m², (m, m), m⁴ | The one record of `integration.thin_wall_integrals`, `SectionCut.integrals()` and `SectionJet.integrals()`: thin-wall integrals about the centroid; $I_{xx} = \int \xi_2^2$, $I_{yy} = \int \xi_1^2$, $I_{xy} = \int \xi_1\xi_2$ (R11.12) |
| `JetRegion` | `name`, `kind`, `layers` | – | Region by shell-graph partition, its kind, its layer keys (never a laminate) |
| | `area`, `centroid`, `ixx`, `iyy`, `ixy` | m², (m, m), m⁴ | Exact boundary integrals of its rings, about its own centroid |
| | `rings` | $(n, 2)$ m each | Outer rings, then holes |

The regions tile the material: their areas and first moments add up to the whole
section's.

### `JetRates` and `RunRates`

Per metre of axis arc, at fixed $t$ (R11.16, R12).

| Field | Shape, units | Frame | Meaning |
|---|---|---|---|
| `JetRates.screw` | `frames.Screw` | `xyz` | $\boldsymbol\omega = \mathsf{F}^{\mathsf T}\boldsymbol\kappa$ (1/m, pseudo) and $\mathbf{v} = \mathbf{d}_3$ (R12.5) |
| `JetRates.runs` | `dict[str, RunRates]` | | Per run |
| `RunRates.total` | $(n, 2)$ | plane | $\partial_s\boldsymbol\xi$ |
| `RunRates.normal` | $(n,)$ | – | $v_n$ along the run's left normal $(-T_2, T_1)$: the geometric part |
| `RunRates.tangential` | $(n,)$ | – | $v_t$: how $t$ slides; not material |
| `RunRates.shape` | $(n, 2)$ | plane | `total` minus the rigid motion of the screw (R12.8; on `"normal"` minus the twist rotation, R12.9) |
| `RunRates.ends` | $(2, 2)$ | plane | Full rates at $t = 0$ and $1$: velocities of web feet, cap and band edges |
| `RunRates.thickness` | – | – | Rate of the run's wall gauge (R11.17); NaN where unknown |

On `"z"` the rates are analytic; on `"normal"` they are centred differences of plane
solves in the moving basis (R12.9). At a station they are one-sided towards the tip.

### `JetTopology`, `PointRecord`

| Type | Field | Meaning |
|---|---|---|
| `JetTopology` | `runs`, `before`, `after`, `one_sided` | Runs at $s$; nearest `FieldEvent` either side or `None`; True inside an event's bracket |
| `PointRecord` | `host`, `kind`, `s` | Run, the run's kind (`web`, or a skin colour class such as `cap`), axis arc length |
| | `t`, `a` $(n,)$ | Parameters and arc length (m) |
| | `x` $(n, 2)$ m, `X` $(n, 3)$ m | Plane coordinates; blade `xyz` |
| | `tangent`, `normal` $(n, 2)$ | Unit vectors in the plane; `normal` is the laminate normal: out of the section on a skin run, the left normal on a web |
| | `curvature` $(n,)$ 1/m | Signed so the parallel curve at $n$ has length $1 - n\kappa$ per unit $a$ (R11.14) |
| | `intervals`, `layers` | Per point, $(k, 2)$ intervals of $n$ (m) and their keys, with `extents`; else `None` |
| | `metric(n)`, `band_area(n0, n1)`, `layer_areas()` | $1 - n\kappa$; $\int(1 - n\kappa)\,\mathrm{d}n$ (R11.15) |

### Versions

| Version | Adds |
|---|---|
| 0.1 | `placement`, `mid_surface()`, `wall()`, `provenance` |
| 0.2 | the normal plane, `runs` with arc length, tangent and curvature, `cells`, `integrals()`, layer reports, `topology` |
| 0.3 | `rates()` on `"z"`, with the screw |
| 0.4 | `point_record()` with the through-thickness metric |
| 0.5 | `rates()` on `"normal"`, in the moving basis |
| 0.6 | `RunRates.thickness` |
| 0.7 | `regions()` and `JetRegion` |
| 0.8 | `RunRates.second`, `shape_second` and `thickness_second` |
| 0.9 | `integrals()` integrates each layer at its own depth, `integrals(eccentric=False)` for the sums on the mid-surface; a jet keeps its wall gauges |

---

## The shell mesh

`ShellMesh` (and `QuadraticShellMesh`, which adds mid-side nodes and keeps the
corner mesh as `linear`). Node coordinates are in `xyz` (`ShellMesh.FRAME`). Every
per-element tuple or array has one entry per element, in element order.

| Field | Shape, units | Meaning, sign |
|---|---|---|
| `nodes` | $(N, 3)$ m, `xyz` | Skin and web nodes first (`nodes[:n_source]`), then interior rib and tip nodes |
| `elements` | tuple of node-id tuples | 4 per quad (skin, web), 3 per triangle, more for a polygon; in loop order. The right-hand normal points **out of the section on the skin**, **towards the trailing edge on webs**, **$+z$ on ribs and the tip closure** |
| `surface` | str | `skin`, `web`, `rib`, `tip_closure` |
| `partition` | str | The cut's partition the element lies on (one naming scheme, decision 0020) |
| `name` | str | Mesh region (`cap_su`, `bay_pr_0`, a web, a rib cell) |
| `side` | str | `suction_surface` or `pressure_surface` on the skin, `""` elsewhere |
| `thickness` | $(E,)$ m | Gauge of the node surface: on the skin the skin's own, a cap left out; on webs, ribs, tip the wall's |
| `eccentricity` | $(E,)$ m | Half the cap stack; the stack's mid-plane is at $n = -e$, inside the skin (decision 0004) |
| `layers`, `layer_thicknesses` | per element, keys and m | The stack, inside first; `sum(layer_thicknesses[i])` is the stack's total |
| `stations` | m | Span stations of the mesh |
| `bay`, `z0`, `z1`, `owner_z` | int, m | Span bay, its ends, and the station whose partition gives the element its data |
| `node_host`, `node_arc` | per node, str and m | Where a node's parameters live: `"loop"`, a web or the trailing-edge bond, or `"face"` inside a rib or the tip closure; its arc position there, NaN in a face (decisions 0038, 0055) |
| `node_face` | per face-interior node, (ids, –) | The nodes of the face's boundary and one weight each, summing to one: the node is their weighted sum (mean value coordinates, decision 0055) |
| `section_distance` | $(N,)$ m | Distance of each node from the section at its span; 0 at stations |
| `element_quality` | structured, one row per element | Aspect, skew, angles, Jacobian, area, shell volume, warp (R9.21) |
| `edges`, `corners` | structured tables | One row per undirected edge; one per element corner |
| `skeleton` | `SkeletonLine`s | Tagged mesh lines (junctions, partition boundaries, bands, free edges) with their node id per station |
| `blocks` | `BlockGraph` or None | The mesh's topology as decided before any node: each member's mesh lines (keys as in `skeleton`), their place and the column count of each segment at each station; `blocks.blocks()` gives every block with its two counts and what fills it |
| `geometry_digest` | str | SHA-256 of the blade at `stations` |
| `recipe`, `quality` | | Size controls; per-partition quality rollup |

Every wall thickness the kernel gives (`ShellMesh.thickness`, a wall's `thickness_m`, a web's gauge) is geometric: it is how much room the wall takes and where its mid-surface lies. For a web read from windIO it is the sum of all the web's layers, its sandwich core included (BG-275). It carries no stiffness: a tool that multiplies it by one laminate's moduli makes a sandwich web far too stiff. Stiffness comes from the layers (`layers`, `layer_thicknesses`, the layer extents), each with its own material.

A windIO web starts and ends where its layers end. Where they grow from zero or fade to zero, it starts and ends where they together are the smaller of 1 mm and 5 % of the web's thickest stack, between the file's rows, and never runs past the span the web's own tables give (BG-279). The sliver of taper below that is left out of the geometry, with a `clamp` event giving its share of the web's layers.

Curvatures, frames and thicknesses per node or element are computed on request:
`mesh.shell.fields.element_curvature` (curvature positive where the surface bends
towards the normal, decision 0029; `orient="mesh"` takes each element's own normal),
`node_frame`, `node_curvature`, `node_thickness`, `surface_tensors`,
`geometric_error` (R9.23, R9.24).

---

## Records on the mesh

### `NodeRecords` (`mesh.node_records(mesh, geo)`)

| Field | Shape, units | Meaning |
|---|---|---|
| `host`, `a` | per node, str and m | Host and arc position (decision 0038) |
| `s` | $(N,)$ m | Axis arc length of the node's span position |
| `partition` | per node | The partition the frame and curvatures were read on; the first in name order on a seam; `""` inside a rib or the tip |
| `frame` | $(N, 3, 3)$, rows in `xyz` | Laminate frame E: $\mathbf{e}_1$ the axis tangent projected (decision 0044), $\mathbf{e}_3$ the normal; NaN where none |
| `mean`, `gaussian` | $(N,)$ 1/m, 1/m² | Mean and Gaussian curvature; NaN where none |
| `area_ratio(n)`, `band_area(n0, n1)` | | $1 - 2Hn + Kn^2$ and its integral in $n$ (R8.20) |

### `LayerAssignment` (`mesh.assign_layer_extents`)

| Field | Meaning |
|---|---|
| `layers`, `layer_thicknesses` | Per element, the covering extents' keys and thicknesses (m), innermost first; a layer carried in part has its thickness times its share |
| `covered` | True where at least one extent covers the element |
| `straddles` | True where an extent edge with `mesh_lines="all"` falls inside the element, further from its mesh line than `SkeletonLine.offset` records |
| `layer_shares` | Per element and layer, the share of the element's width covered |

### `LayerShareRate` (`mesh.layer_share_rates`, `SectionJet.layer_share_rates`)

One entry per element or segment, extent and edge whose share changes when the edge moves
(R9.47). An element an edge only borders has an entry too, though the layer is not in its
`layers` yet.

| Field | Meaning |
|---|---|
| `host`, `item` | The extent's host, a run or a region in pieces (R9.43); the element of the mesh, or the segment of `cut.mid_surface().segments` |
| `extent`, `layer` | The extent's name and its layer key |
| `index` | The place in the report's `layers[item]` of the entry the extent's share is in; `None` where the layer has not reached the item. A mesh adds up the extents of one layer key in an element, a cut lists each |
| `edge` | `"start"` or `"end"` |
| `z` | The rows the edge moves at: the cut's `z`, or the element's two rows, root side first, held inside the layer's span window where an end of it cuts the element (m) |
| `backward`, `forward` | Per row, the change of the share per metre along `+t` (1/m) for an edge that moves towards `-t` and towards `+t`, before the share is rounded near none or all; 0 outwards at the end of the host |
| `on_boundary` | True where the two differ: the edge runs along a side of the item |
| `mesh_follows` | True on a mesh for an extent with `mesh_lines="all"`, but on the pieces of a region it is hosted on: a mesh built again follows the edge, so use these rates or the motion of its nodes, not both |
| `rounded` | True where the reported share was rounded to none or all of the element's part on the host and the covered share is another value; `backward` and `forward` are the unrounded rates there too. Where it is false, an item with `index` `None` has a rate of 0 for the way the layer retreats (`forward` of a start edge, `backward` of an end edge) |

### `MeshSection` and `MeshSegment` (`mesh.probe_mesh`)

| Field | Shape, units | Meaning |
|---|---|---|
| `MeshSection.origin`, `normal` | $(3,)$, `xyz` | The cutting plane; `z` its span position |
| `MeshSection.segments` | tuple | One per crossed skin or web element |
| `MeshSection.at_station` | bool | True when the plane is a mesh station (the section is then the station nodes exactly) |
| `MeshSegment.element`, `partition`, `surface`, `name` | | The crossed element and its labels |
| `MeshSegment.points` | $(2, 3)$ m, `xyz` | The two ends |
| `MeshSegment.edges`, `weights` | $(2, 2)$ node ids, $(2,)$ | Each end is $(1 - w)\,\mathbf{x}_a + w\,\mathbf{x}_b$ on edge $(a, b)$ |
| `MeshSegment.thickness`, `eccentricity`, `layers`, `layer_thicknesses` | m | The element's shell data |
| `MeshSegment.interpolate(nodal)` | | A nodal field at the two ends |

---

## Provenance record

Every product and every file the kernel writes carries one
`implicit_geometry_kernel.provenance.Provenance` record
([decision 0047](../decisions/0047-provenance-and-archive.md)), schema
`igk.provenance/1`, all plain JSON:

| Key | Type | Meaning |
|-----|------|---------|
| `schema` | str | `"igk.provenance/1"` |
| `product` | str | `shell_mesh`, `section_jet`, `section_geometry`, `windio`, `oml`, `mid_surface_step`, `section_json` |
| `kernel_version` | str | `__version__` |
| `git_sha`, `git_dirty` | str or null, bool or null | the kernel commit (git checkout, or pip's `direct_url.json` for a git install); null for a wheel |
| `dependencies` | object | `python`, `numpy`, `scipy`, `shapely`, `numba`, `geos` (the loaded `libgeos_c`); null when not installed |
| `platform` | object | `system`, `release`, `machine`, `implementation` |
| `tolerances` | object | the `Tolerances` classes in force (`coincident`, `collinear`, `parameter`, `solve`, `gap`, `fidelity`) |
| `environment` | object | every `IGK_*` variable that was set |
| `inputs_digest` | str or null | SHA-256 of the inputs: the geometry digest for a mesh, the blade's digest at its defining stations for a jet |
| `details` | object | product facts: mesher, size controls, counts and `digest` for a mesh; `s`, `z`, `plane` for a jet (enough to probe it again); options for a section result |
| `events` | list | `{kind, where, message, data}`: where the kernel clamped, snapped, fell back or applied an environment setting instead of following its input |
| `created` | str | UTC time, ISO 8601 |

| Where | How it is stored |
|-------|------------------|
| `ShellMesh.provenance_record()`, `.provenance()` | the record; `.provenance()` also keeps the mesh facts at the top level (`mesher`, `h`, `digest`, ...) |
| `SectionJet.provenance.record` | the record |
| `SectionGeometryResult.provenance` | the record |
| `.vtu` | JSON in the header comment, key `provenance` |
| `.vtk`, `.obj`, `.stl`, `.step` | sidecar `<stem>.provenance.json` |
| mesh tables | `provenance.json` in the directory |
| windIO 2.0 document | the `comments` text (windIO allows no other extra key) |
| section JSON | key `provenance` |

`read_provenance(path_or_document)` reads the record back from any of these.
The mesher label is `partition`, `gmsh`, `mixed` or `unknown`.

---

## Archive (.igk)

`implicit_geometry_kernel.archive.save(path, blade=, field=, mesh=, jets=, fields=, notes=)`
writes results to one file and `load(path)` reads them back
([decision 0047](../decisions/0047-provenance-and-archive.md)); worked example
[blade/33](../../examples/blade/33_provenance_and_archive/). An archive is a zip:

| Member | Holds |
|--------|-------|
| `manifest.json` | `format` (`"igk.archive"`), `schema` (an integer, now `1`), `provenance` (the archive's own record, product `archive`, `inputs_digest` the blade recipe digest), `digests`, `contents` |
| `arrays/<key>.npy` | every NumPy array, saved without pickle, named by the key the manifest uses |

`digests`: `blade_recipe` (`recipe_digest(blade)`, SHA-256 of the encoded inputs),
`blade_geometry` (the geometry digest at the defining stations) and `mesh`
(`ShellMesh.digest()`). `load` checks the last two after rebuilding and refuses a
mismatch unless `verify=False`; it refuses a `schema` newer than it knows.

`contents`, each entry optional:

| Key | Encoded value | Loaded as |
|-----|---------------|-----------|
| `blade` | `{"class": "module:Name", "inputs": ...}`: the constructor inputs, or for a windIO blade `{"__door__": {"method": "from_windio", "source": <document>, "kwargs": ...}}` | the blade, built again from that recipe |
| `field` | `stations`, `tolerances`, `samples`, `report` | `BladeField(blade, zs=stations, refine=False)`: the same stations |
| `mesh` | the `ShellMesh` (or `QuadraticShellMesh`) state, every field, its build record | the same mesh, never re-meshed |
| `jets` | each `SectionJet` without its builder cut, field and blade: placement, runs, cells, topology, mid-surface, wall gauges, provenance | jets that answer from their arrays (`runs`, `cells`, `mid_surface()`, `integrals()`); `rates()` and `regions()` read the field and raise `ValueError` naming `Archive.reprobe(i)`, which probes the loaded field at the saved `s` and `plane` |
| `fields` | named arrays | `dict` of arrays |
| `notes` | text | text |

Values are encoded as JSON types (codec in `archive/codec.py`): a tuple is
`{"__tuple__": [...]}` (a long numeric one `{"__tuple_array__": key}`), a dict
`{"__map__": [[k, v], ...]}`, an array `{"__array__": key}`, a non-finite float
`{"__float__": "nan"}`, and a kernel object `{"__class__": "module:Name", "state": {...}}`.
Objects are restored without running their constructors, so a loaded aerofoil holds
the samples it was saved with. Only kernel classes load: an archive cannot name other
code to run. A callable input (a function in place of a span table) cannot be saved.

An archive of a published blade holds that blade's inputs: keep such archives with
the private data, not in a public repository.

---

## Legacy strip records

`implicit_geometry_kernel.contract` keeps the one-station hand-off types of 0.2:
`ShellMidlineStrip` (a wall mid-line, $(N, 2)$ in B, with `thickness_m`, `kind` and
skin tags), `StripBond` (a cap strip and its host skin), `CellWallLoop` (a closed cell
loop in B with its shoelace area), `LaminateOffsetRegion` (a cap footprint and its
`eccentricity_m`), and the shared error `InfeasibleSectionGeometry`. They come from
`SectionGeometry.execute()` with `"midlines"` or `shell_strips_from_graph`, and are
polyline-first: no downstream code evaluates a signed distance past them. No current
consumer imports them; new code reads the section jet. The package guide is
[contract](U7_packages/contract.md) and the worked example
`examples/contract/01_three_products_dtos/`.
