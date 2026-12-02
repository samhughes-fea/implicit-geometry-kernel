# U6 · Known limitations and performance

## 1. Limitations that change what you can build

Each R document ends with a Limits section that states what its formulas do not
cover. The ones a caller is most likely to meet:

| Limitation | Effect | Detail |
|---|---|---|
| Straight blade axis | Every section is cut normal to $z$. The frames assume no precone, prebend or sweep | R1, Limit 3 |
| Sparse stations and PCHIP | A smooth span law needs enough stations near each extremum, or it falls back to linear (`auto`) or raises (`pchip`) | R3, Limit 1; (R3.13) |
| The aerofoil between stations | The default morph is linear (or smoothstep) within each bay, so the surface is only $C^0$ in $z$ at a station, even when the planform is PCHIP; `airfoil_morph="pchip"` makes it $C^1$ where the stations pass the $t/c$ check | R3, Limit 2; (R3.20) |
| Thick walls | Wall fields are exact slabs only where the skin offset keeps every polygon edge; past the first vanishing edge the mid-surface identities are approximate | R5, Limit 1; R6, Limit 1 |
| Thin-wall properties | Second moments from mid-lines carry an $O(t^2)$ error; the polygon properties do not | R6, Limit 3; (R6.10) |
| Shallow cavities | A cavity shallower than the probe spacing may be dropped although it exists (about 0.33 mm per metre of chord on a 6 % section) | R10, Limit 1; (R10.2) |
| Mesh lines keep their order | The partition mesher needs a closed skin loop and the same order of partitions along the span; other blades fall back to the ruled-strip mesher | R9, Limit 1 |
| Span sagitta | Both meshers check the leading and trailing edges' bow along the span against $\varepsilon$ when they choose the stations; other spanwise lines (web feet, cap edges) are not checked | R9, Limit 2 |

## 2. Open defects

Defects that are logged and not yet fixed, with their effect on results. The
[D manual](../d/index.md) holds every bug log.

| Id | Effect | Workaround |
|---|---|---|
| [BG-063](../blade/bug_log.md#bg-063) | `sheet_intersection` health hits are mostly false; it never runs on partition meshes | Do not treat its count as a verdict |
| [BG-064](../blade/bug_log.md#bg-064) | `mid_surface_fold` flags every bay of a sharp trailing edge | Ignore hits on trailing-edge partitions |
| [BG-065](../blade/bug_log.md#bg-065) | The ruled-strip mesh (`shell_mesh(geo)` with no size, or sized by `h_over_c`, `n_span`, `region_h`, `refine`) puts nose nodes up to 0.12 % of chord off the skin mid-surface, and refining does not reduce it | Size the mesh with `h`, which uses the partition mesher |

## 3. Performance

Times on one core of the CI runner class of machine, from the V studies:

| Task | Size | Time | Source |
|---|---|---|---|
| One section, hybrid properties | 2D-F, 2 m chord | well under 1 s | [V2](../v/V2_integration_convergence.md) |
| One section, quadtree properties | leaf 4 mm / 1 mm / 0.5 mm | 0.6 s / 3.7 s / 8.1 s | V2 |
| Shell mesh, partition mesher | 6 m blade, $h$ = 0.08 / 0.03 m (4 000 / 25 000 elements) | 12 s / 30 s | [V3](../v/V3_mesh_convergence.md) |
| Shell mesh, ruled mesher | same blade, $h$ = 0.08 / 0.03 m (5 000 / 42 000 elements) | 1 s / 13 s | V3 |
| Load a windIO reference blade | 60 m to 138 m, 8 to 16 aerofoil stations | 25 to 45 s, with 100 cuts | [V5](../v/V5_reference_blades.md) |

- The first call in a process compiles the signed-distance kernels with Numba; it
  adds a few seconds once.
- `section_at(z)` builds a full section each time. Code that needs only the
  planform at many $z$ should cut once per station it needs.
- `scripts/bench_shell_mesh.py` times the shell mesh step by step, and
  [blade 16](../../examples/blade/16_bottleneck_splits/README.md) splits the time of
  a whole run.
