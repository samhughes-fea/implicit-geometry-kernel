# U8 · Contract

Hand-off types between station geometry and downstream mesh or beam models.

↑ [docs](../README.md) · [src](../../src/implicit_geometry_kernel/contract/README.md) ·
[tests](../../tests/contract/README.md) ·
[examples/contract/01](../../examples/contract/01_three_products_dtos/) · teaching
[05_midline_handoff](../../examples/section/teaching/05_midline_handoff.py)

**Import:** `implicit_geometry_kernel.contract`

Live types: `ShellMidlineStrip`, `StripBond`, `CellWallLoop`, `LaminateOffsetRegion`,
`InfeasibleSectionGeometry`. Loads and Saint-Venant resultants are not in this
kernel ([FORK.md](../internal/FORK.md) 0.2.0). Frame sense lives in
[frames](U7_packages/frames.md). Names: [glossary](U9_glossary.md).

Do not merge this package into the station worker. Downstream tools speak these
DTOs; none of them owns the types. Geometry oracles on `BladeGeometry`
(`oml_sdf`, `wall_mid_sdf`, `wall_meta`) are not DTOs and do not replace
`ShellMidlineStrip`.

## Contents

1. [Ownership](#ownership)
2. [Polyline-first](#polyline-first)
3. [Types](#types)
4. [Quick start](#quick-start)
5. [Provenance record](#provenance-record)
6. [Archive (.igk)](#archive-igk)
7. [See also](#see-also)

---

## Ownership

| Owns | Does not own |
|------|----------------|
| Frozen hand-off types listed above | SDF solids, CSG, IR ([section](U7_packages/section.md)) |
| Polyline-first invariant (no SDF eval past the boundary) | Strip mesh density, Q4 connectivity |
| Shared `InfeasibleSectionGeometry` | Laminate stacks, element counts, FE solve |

```mermaid
flowchart LR
  SG[SectionGeometry] --> DTOs[contract_DTOs]
  Cut[SectionCut] --> Graph[shell_graph]
  Graph --> DTOs
  DTOs --> Mesh[DownstreamMesher]
```

Consume table: [geometry to mesh](U3_how_to/geometry_to_mesh.md).

---

## Polyline-first

Let \(\varphi_\ell(x,y)\) be the signed distance of wall \(\ell\). After a
`ShellMidlineStrip` or `CellWallLoop` exists,

$$
\gamma_\ell = \{\mathbf{x}: \varphi_\ell(\mathbf{x})=0\}
\quad\text{is stored as a polyline in }\mathrm{B};
\quad
\text{no downstream code may evaluate }\varphi_\ell.
\tag{1}
$$

Canonical \(\mathrm{B}\) storage on
`midline_twisted_pitch_axis_blade_frame` and
`polyline_twisted_pitch_axis_blade_frame`:

| Rule | Statement |
|------|-----------|
| Storage | \((X_B,\, Y_B)\) |
| \(+X_B\) | Up on the section (flapwise) |
| \(+Y_B\) | Toward the trailing edge |
| Origin | Pitch pivot |
| Twist | Outline = \(\mathrm{S}\) rotated by geometric twist about \(Z\) |

Which array: [frames](U7_packages/frames.md#which-array).

A strip carries no MITC4 element count, no laminate stack, and no FE junction
clustering.

---

## Types

### `ShellMidlineStrip`

| Field | Meaning |
|-------|---------|
| `label` | Region / panel name |
| `kind` | `"skin"`, `"web"`, or `"cap"` |
| `midline_twisted_pitch_axis_blade_frame` | \((N, 2)\) polyline in \(\mathrm{B}\) |
| `thickness_m` | Wall thickness [m] |
| `closed` | Legacy full skin loop only |
| `surface` / `alignment` | Cap surface or web alignment |
| `skin_side` / `skin_arc` / `bay_index` | Hierarchical skin tags |

`StripBond` pairs a cap strip with its host skin (`host_label`, `points`,
`host_points`).

### `CellWallLoop`

| Field | Meaning |
|-------|---------|
| `id` | Cell index (LE → TE) |
| `polyline_twisted_pitch_axis_blade_frame` | Closed \((N, 2)\) loop in \(\mathrm{B}\) |
| `area_m2` | Shoelace area [m²] |
| `web_labels`, `piece_labels`, `wall_labels` | Bounding / construction tags |

This is not `CellPolygon` (loft cut interior).

### `LaminateOffsetRegion`

Cap (or doubler) footprint on the conformal skin mid. `eccentricity_m` is the
stack offset from the skin mid. Mesh \(xy\) stays on the skin mid.

### `InfeasibleSectionGeometry`

Raised when a station cannot be built (cavity too thin, last required web
dropped, …). Distinct from a dropped web on `StationLayoutResolution`.

---

## Quick start

```python
import numpy as np
from implicit_geometry_kernel.contract import ShellMidlineStrip

skin = ShellMidlineStrip(
    label="skin_suction_surface:bay_0",
    kind="skin",
    midline_twisted_pitch_axis_blade_frame=np.array([
        [0.06, 0.20],
        [0.04, 0.10],
        [0.01, 0.02],
    ]),
    thickness_m=0.006,
    closed=False,
    skin_side="SS",
    skin_arc="LE",
)
```

Production strips come from `SectionGeometry.execute()` with `"midlines"` or from
`shell_strips_from_graph` on a loft `shell_graph`. Twin:
`examples/section/teaching/05_midline_handoff.py`.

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
| `environment` | object | every `SECTION_GEOMETRY_*` / `IGK_*` variable that was set |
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
([decision 0047](../decisions/0047-provenance-and-archive.md)). An archive is a zip:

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
| `jets` | each `SectionJet` without its builder cut, field and blade: placement, runs, cells, topology, mid-surface, provenance | jets that answer from their arrays; `Archive.reprobe(i)` probes the loaded field at the saved `s` and `plane` |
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

## See also

- [frames](U7_packages/frames.md)
- [section](U7_packages/section.md)
- [geometry to mesh](U3_how_to/geometry_to_mesh.md)
- [glossary](U9_glossary.md)
