# D7 · Bug and fix log

Every geometry defect found in the kernel is logged with its symptom, the evidence,
the root cause, the fix and the test that keeps it fixed. Entries stay after they
close. GitHub Issues is the live tracker ([D10](D10_tracker.md)); these logs are the
technical record that outlives an issue thread. Changelog lines cite the ids.

## Logs

| Prefix | Covers | Log | Entries | Open |
|---|---|---|---|---|
| SG | One station: layouts, walls, mid-lines, cells, feasibility (`section/`, `catalogue/`) | [section](../section/bug_log.md) | SG-001 to SG-041 | 0 |
| BG | The loft, spanwise members, the shell graph and the shell mesh (`blade/`, `mesh/`) | [blade](../blade/bug_log.md) | BG-001 to BG-069 | 1 |
| CF | Coordinate frames and transforms (`frames/`) | [frames](../frames/bug_log.md) | CF-001 to CF-004 | 0 |
| SD | Signed distance fields and CSG (`sdf/`) | [sdf](../sdf/bug_log.md) | SD-001 to SD-004 | 0 |
| IN | Integration: shoelace and quadtree (`integration/`) | [integration](../integration/bug_log.md) | IN-001 | 0 |

Counts as of 2026-12-03. Some older BG entries carry `BL-nnn` ids from a retired
log at the repository root; the blade log says which.

## Open defects

- [BG-066](../blade/bug_log.md#bg-066): the partition mesher meshes a web over the
  whole span when `region_graph` gives it a span window (#168).

It was found by a consumer moving to 0.9.7, as were
[BG-067](../blade/bug_log.md#bg-067) (fixed by #174) and
[BG-068](../blade/bug_log.md#bg-068) and [BG-069](../blade/bug_log.md#bg-069)
(mesh sizing, #175). The
three before them, [BG-063](../blade/bug_log.md#bg-063) to
[BG-065](../blade/bug_log.md#bg-065), found by [V3](../v/V3_mesh_convergence.md), are
fixed.

## How to log a defect

1. **Pick the log** by the package where the root cause lies, not where the
   symptom showed. Take the next free id after checking every log and the changelog
   for it: entries are not always in id order.
2. **Add a row** to the log's index table and an entry with four parts:
   - **Symptom.** What a caller sees, with the smallest input that shows it and the
     numbers.
   - **Evidence.** How it was found (a V study, an R derivation, a consumer, the
     fuzzer) and the script or test that reproduces it.
   - **Root cause.** The line of reasoning or code that is wrong. "Not traced yet"
     is allowed while the entry is open.
   - **Fix.** What changed and the test, by name, that fails without the fix.
     While open: the intended fix and any workaround.
3. **Fix in a separate pull request** when the defect was found while writing a
   manual document: the docs pull request logs it, the fix pull request closes it
   and updates the status to `Fixed (#N)`.
4. **Cite the id** in the changelog line and in the test name.
5. **Update R and V.** If the fix changes a formula, the R document changes in the
   same pull request; if it changes a measured error, so does the V row.
