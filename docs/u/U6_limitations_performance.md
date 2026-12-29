# U6 · Known limitations and performance

## 1. Limitations that change what you can build

Each R document ends with a Limits section that states what its formulas do not
cover. The ones a caller is most likely to meet:

| Limitation | Effect | Detail |
|---|---|---|
| Straight blade axis | `section_at` cuts normal to $z$, and the 2-D frames assume no precone, prebend or sweep. On a curved C1 axis `blade.probe(field, s, plane="normal")` cuts the blade field normal to the axis instead (thin-wall flap moment 1 % to 3 % lower at 95 % span on IEA 15 MW and 22 MW) | R1, Limit 3; R8, (R8.28) |
| Sparse stations and PCHIP | A smooth span law needs enough stations near each extremum, or it falls back to linear (`auto`) or raises (`pchip`) | R3, Limit 1; (R3.13) |
| The aerofoil between stations | The default morph is linear (or smoothstep) within each bay, so the surface is only $C^0$ in $z$ at a station, even when the planform is PCHIP; `airfoil_morph="pchip"` makes it $C^1$ where the stations pass the $t/c$ check | R3, Limit 2; (R3.20) |
| Thick walls | Wall fields are exact slabs only where the skin offset keeps every polygon edge; past the first vanishing edge the mid-surface identities are approximate | R5, Limit 1; R6, Limit 1 |
| Thin-wall properties | Second moments from mid-lines carry an $O(t^2)$ error; the polygon properties do not | R6, Limit 3; (R6.10) |
| Shallow cavities | A cavity shallower than the probe spacing may be dropped although it exists (about 0.33 mm per metre of chord on a 6 % section) | R10, Limit 1; (R10.2) |
| Mesh lines keep their order | The partition mesher needs a closed skin loop and the same order of partitions along the span; other blades raise `PartitionMeshError` (no fallback since 0.9.9) | R9, Limit 1 |
| Span sagitta | Both meshers check the leading and trailing edges' bow along the span against $\varepsilon$ when they choose the stations; other spanwise lines (web feet, cap edges) are not checked | R9, Limit 2 |

## 2. Open defects

Defects that are logged and not yet fixed, with their effect on results. The
[D manual](../d/index.md) holds every bug log.

The ones a caller is most likely to meet are below; the [D7 index](../d/D7_bug_index.md#open-defects) keeps
the whole list. If a shell mesh has badly shaped elements, start at
[Find out why a shell mesh looks wrong](U3_how_to/bad_shell_mesh.md).

| Defect | Effect | Issue |
|---|---|---|
| [BG-277](../d/D7_bug_log/blade.md#bg-277) | The default shell mesh has quads 30 to 50 degrees off square where a column count changes along the span; `column_shell_mesh(counts="span")` has none | #615 |
| [BG-278](../d/D7_bug_log/blade.md#bg-278) | A skin that thins at one span position puts a step in the shell mesh's trailing edge, or inside it with a bond | #679 |
| [BG-097](../d/D7_bug_log/blade.md#bg-097) | Partition-mesher lines born mid-span, or held near the ring start, change order, so some windIO blades meshed with their layers raise `PartitionMeshError` | #277 |
| [BG-096](../d/D7_bug_log/blade.md#bg-096) | The windIO pressure-side cap band lands about 1 % of the cap width off its own partition | #268 |
| [SG-043](../d/D7_bug_log/section.md#sg-043) | A spar cap's bond spills 0.52 mm onto the skin panel past the aft web foot | #242 |

[BG-082](../d/D7_bug_log/blade.md#bg-082) to [BG-089](../d/D7_bug_log/blade.md#bg-089)
are open modelling gaps rather than defects in what the kernel builds: trailing-edge
figures near the root, cap thickness held per span only, triangles in transition
bands, no bond flange at web feet, structure rotation and section-frame alignment,
web twist without a core, and close-up mesh span bounds.

## 3. Performance

Times on one core of the CI runner class of machine, from the V studies:

| Task | Size | Time | Source |
|---|---|---|---|
| One section, hybrid properties | 2D-F, 2 m chord | well under 1 s | [V2](../v/V2_integration_convergence.md) |
| One section, quadtree properties | leaf 4 mm / 1 mm / 0.5 mm | 0.6 s / 3.7 s / 8.1 s | V2 |
| Shell mesh, partition mesher | 6 m blade, $h$ = 0.08 / 0.03 m (4 000 / 25 000 elements) | 12 s / 30 s | [V3](../v/V3_mesh_convergence.md) |
| Load a windIO published blade | 60 m to 138 m, 8 to 16 aerofoil stations | 25 to 45 s, with 100 cuts | [V5](../v/V5_published_blades.md) |

- The first call compiles the Numba kernels (the polygon signed distance, under
  a second; the Delaunay fill, about 5 s, used only when SciPy is not installed)
  and caches them on disk (`cache=True` on every kernel). Later processes load
  them in well under a second. The cache sits in `__pycache__` beside the
  installed module, or in a user cache directory when that is read-only; set
  `NUMBA_CACHE_DIR` to a writable path, and cache that path between CI runs, so
  a fresh CI job or container does not compile again.
- `shell_mesh(geo, h=..., workers=-1)` builds the station cuts in a process pool
  (every core; or give a count). The cuts are independent, so the mesh is the
  same for any count; on the 4 m test blade at $h$ = 0.04 m four workers build
  its 103 cuts in about half the time. Workers start with `spawn`, so a script
  needs an `if __name__ == "__main__":` guard, and a blade built from a callable
  that does not pickle (a lambda) is cut serially with a warning. Worth it for
  long blades with many stations; for a small blade starting the pool costs more
  than it saves.
- `section_at(z)` builds a full section each time. Code that needs only the
  planform at many $z$ should cut once per station it needs.
- `scripts/bench_shell_mesh.py` times the shell mesh step by step, and
  [blade 16](../../examples/blade/16_bottleneck_splits/README.md) splits the time of
  a whole run.
