# 21 · Mesh refinement study

Figure V3.1 of the V manual: one tapered, twisted `2D-F` blade meshed at four
element sizes by both shell meshers, the partition mesher (`method="partition"`) and
the ruled-strip mesher (`method="ruled"`, which `shell_mesh(geo)` and any
`h_over_c` size use). The study is written up in
[V3 · Mesh convergence and element quality](../../../docs/v/V3_mesh_convergence.md);
the mesher is derived in [R9 · Shell mesh generation](../../../docs/r/R9_shell_mesh.md).

![Element count, chord-to-arc height over epsilon, and node distance from the skin mid ring for both meshers](figures/mesh_refinement.png)

```bash
python examples/blade/21_mesh_refinement/mesh_refinement.py   # about 2 minutes
```

## Checks

| # | Result | Equation | Asserted |
|---|---|---|---|
| 1 | Both meshers keep every hard invariant at $h$ = 0.12, 0.08, 0.05 and 0.03 m; the element count grows as $h$ falls | (R9.14) | no problem reported |
| 2 | Skin and web quads: corner angles, skew, Jacobian, warp | (R9.10) | angle above 60°, Jacobian above 0.85, skew below 0.35, warp below 0.1 |
| 3 | Both meshers' station nodes on the skin mid ring; largest chord-to-arc height at most $\varepsilon$ (ruled $0.84\varepsilon$; partition falling once $h$ is below the sagitta edge). Before [BG-065](../../../docs/d/D7_bug_log/blade.md#bg-065) was fixed the ruled mesher's nose nodes left the ring by 1.7 mm | (R6.2), (R9.4) | both: off the ring below $10^{-9}$ m, height at most $1.02\varepsilon$; partition below $0.95\varepsilon$ at 0.03 m |
| 4 | Skin flux over twice the enclosed volume converges for the partition mesher ($-4.1\times10^{-3}$ to $-8.3\times10^{-4}$); the ruled mesher's falls more slowly, to $-2.3\times10^{-3}$ | (R9.13) | partition: falls, below $2\times10^{-3}$ at 0.03 m |
| 5 | Health detectors on a clean mesh: no `sheet_intersection` hit, on both meshers' trailing-edge sheets ([BG-063](../../../docs/d/D7_bug_log/blade.md#bg-063)); no `mid_surface_fold` hit, the trailing-edge ridge being a corner ([BG-064](../../../docs/d/D7_bug_log/blade.md#bg-064)) | — | no hit of either |
