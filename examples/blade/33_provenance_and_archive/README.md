# 33 · Provenance, events, tolerances and the archive

What made a result, and how to keep it
([decision 0047](../../../docs/decisions/0047-provenance-and-archive.md)). Every
product carries one `Provenance` record (kernel version and commit, dependency
versions with the GEOS library, platform, the `Tolerances` in force, an inputs
digest, events); every file the kernel writes carries it too, and `read_provenance`
reads it back. Code that departs from its input emits an event (a clamp, a fallback,
a repair) into the record. `archive.save` / `archive.load` keep a blade, its field,
a mesh, jets and named arrays in one `.igk` zip of JSON and `.npy` members. The
schema is in [U8 · Data contract](../../../docs/u/U8_data_contract.md).

![A field's stations under two tolerance sets, what an archive holds, and its record](figures/provenance_and_archive.png)

```bash
python examples/blade/33_provenance_and_archive/provenance_and_archive.py
```

The files are written to a temporary folder and removed.

## Checks

| # | Result | Source | Value |
|---|---|---|---|
| 1 | The mesh's record names the mesher, version, tolerances and inputs; the jet's names its probe key, which makes the same section | decision 0047 | `partition`; area and $I_{xx}$ equal exactly |
| 2 | A VTU and a windIO 2.0 document carry the record | `read_provenance` | same digest |
| 3 | A windIO pitch axis on the leading edge is clamped, and the event reaches the jet's and mesh's records | `emit_event` | 4 clamp events on each |
| 4 | The tolerance set decides the field and is recorded | `Tolerances.fidelity` | 1 mm: 5 stations, gap 0.99 mm; 0.25 mm: 9 stations, gap 0.25 mm |
| 5 | Blade, field, mesh, jets and arrays round-trip; a changed geometry digest is refused | `archive` | all equal, a saved jet's `integrals()` too; `ArchiveError`; its `rates()` names `Archive.reprobe` (BG-120 fixed) |

↑ [blade examples](../README.md)
