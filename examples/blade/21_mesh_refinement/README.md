# 21 · Mesh refinement study

Figure V3.1 of the V manual: one tapered, twisted `2D-F` blade meshed at four
element sizes by the shell mesher (the partition mesher; the ruled-strip mesher it
was compared with until 0.9.7 went in 0.9.9, and V3 keeps its rows). The study is written up in
[V3 · Mesh convergence and element quality](../../../docs/v/V3_mesh_convergence.md);
the mesher is derived in [R9 · Shell mesh generation](../../../docs/r/R9_shell_mesh.md).

![Element count, chord-to-arc height over epsilon, and node distance from the skin mid ring](figures/mesh_refinement.png)

```bash
python examples/blade/21_mesh_refinement/mesh_refinement.py   # about 2 minutes
```

## Checks

| # | Result | Equation | Asserted |
|---|---|---|---|
| 1 | The mesh keeps every hard invariant at $h$ = 0.12, 0.08, 0.05 and 0.03 m; the element count grows as $h$ falls | (R9.14) | no problem reported |
| 2 | Skin and web quads: corner angles, skew, Jacobian, warp | (R9.10) | in bays without a count change: angle above 60°, Jacobian above 0.85, skew below 0.35, warp below 0.1; in bays where a column count changes (R9.29): scaled Jacobian at least 0.3 |
| 3 | Station nodes on the skin mid ring; largest chord-to-arc height at most $\varepsilon$, falling once $h$ is below the sagitta edge | (R6.2), (R9.4) | off the ring below $10^{-9}$ m, height at most $1.02\varepsilon$; below $0.95\varepsilon$ at 0.03 m at the root, where $h$ is below the nose's sagitta edge of 0.031 m (at the rib that edge is 0.024 m) |
| 4 | Skin flux over twice the enclosed volume converges ($-4.1\times10^{-3}$ to $-8.3\times10^{-4}$) | (R9.13) | falls, below $2\times10^{-3}$ at 0.03 m |
| 5 | Health detectors on a clean mesh: no `sheet_intersection` hit on the trailing-edge sheets ([BG-063](../../../docs/d/D7_bug_log/blade.md#bg-063)); no `mid_surface_fold` hit, the trailing-edge ridge being a corner ([BG-064](../../../docs/d/D7_bug_log/blade.md#bg-064)) | — | no hit of either |
