# 0047. Every result carries one provenance record, and results round-trip through one archive

*Accepted 2026-12-15 (API review, research-grade gaps G1, G2 and the provenance items
of G3/G4): executed on the maintainer's instruction of 2026-12-15 to carry out the
review's plan.*

**Decision.**

1. **One record.** `implicit_geometry_kernel.provenance.Provenance` is the only
   provenance layout (schema `igk.provenance/1`): product, kernel version, git commit
   and dirty flag, dependency versions (Python, NumPy, SciPy, Shapely, Numba and the
   loaded GEOS C library), platform, the tolerance set in force, every
   `SECTION_GEOMETRY_*` / `IGK_*` environment variable that was set, an inputs digest,
   product details, events, and the UTC time. It is plain JSON.
2. **On every product.** `ShellMesh.provenance_record()` (made at build time by
   `shell_mesh` and the Gmsh benchmark), `SectionJet.provenance.record` (with the probe
   key `s`, `z`, `plane`, so the jet can be made again), and
   `SectionGeometryResult.provenance` (with the options that change numbers).
   `ShellMesh.provenance()` keeps its flat keys for existing readers.
3. **In every file.** VTU header comment, VTK / OBJ / STL / STEP sidecar
   `<stem>.provenance.json`, mesh tables `provenance.json`, the section JSON's
   `provenance` key, and the windIO 2.0 `comments` text (windIO allows no other extra
   key). `read_provenance(path_or_doc)` reads any of them back.
4. **No stale labels.** The mesher label is `partition`, `gmsh`, `mixed` or `unknown`;
   the `ruled` fallback (a mesher removed in 0.9.9) is gone.
5. **Events.** Code that departs from its input (a clamp, a snap, a fallback, an
   environment setting) calls `emit_event`; builders collect events with
   `capture_events` into their product's record. Outside a capture the call does
   nothing.
6. **Environment variables are recorded, not removed.** The `SECTION_GEOMETRY_*`
   variables stay (their rename is an API question), but each one set is in every
   record, and one that sets an option emits a `setting` event. (0.9.15 renamed them
   `IGK_*`; from 0.9.18 the old names are neither read nor recorded.)
7. **One archive** (G2): `implicit_geometry_kernel.archive`, a versioned `.igk` zip
   with a JSON manifest and NumPy `.npy` members (no pickle). It holds the blade's
   recipe (its constructor inputs, or a windIO blade's document and reader
   arguments), a field's stations, the mesh as built, section jets as data, named
   arrays and notes, with their digests and records. Objects are restored from their
   saved state, not rebuilt, except the blade (rebuilt from its recipe and checked
   against its geometry digest). Only kernel classes load. Schema in U8.

**Why.** A result must say what made it: a reader holding one file should name the
code, dependencies, settings and inputs, and see where the kernel departed from its
input. Before this, only the mesh had a partial record, file writers other than VTK
had none, and the mesher label fell back to a mesher that no longer exists. A zip of
JSON and `.npy` needs no new dependency (HDF5 or NetCDF would) and every language can
read it.

**Follows.** `tests/test_provenance.py`, `tests/test_archive.py`; the U8 sections
"Provenance record" and "Archive (.igk)". Clamp and threshold sites gain
`emit_event` calls one by one.
