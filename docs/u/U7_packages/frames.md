# Coordinate frames

↑ [docs](../../README.md) · [src](../../../src/implicit_geometry_kernel/frames/README.md) ·
[examples](../../../examples/frames/README.md) · [tests](../../../tests/frames/README.md)

The `frames` package is the single home of the frames R, B, S, S′, C, D, E and `xyz`,
their short tags (`FRAME_*`) and every transform between them. The definitions and
derivations are in **[R1 · Coordinate frames and twist](../../r/R1_frames.md)**; this
page only says which array is in which frame. Do not reimplement the twist rotation,
the pitch-axis shift or the moment polarity outside this package.

**Import:** `from implicit_geometry_kernel.frames import …`; plot helpers
`section_plot_axes` and `setup_section_axes` are in
`implicit_geometry_kernel.plotting.frames`.

## Which array

| Object | Frame |
|---|---|
| `Station` scalars and aerofoil vertices | Aerofoil coordinates $(x_c, y_t)$ |
| `SectionGeometry` solids, `properties_map` | Authoring frame near S (LE-origin rotation when twisted) |
| `SectionCut.walls`, `CellPolygon.points` | B in swapped $(x, y)$ order, twist $\tau=-\theta$, (R1.11) |
| `ShellMidlineStrip`, `CellWallLoop` | B (`*_twisted_pitch_axis_blade_frame`) |
| `shell_graph` runs | B |
| `ShellMesh` nodes and normals, `reference_frames`, `reference_axis_frames` points and rows | `xyz`: B in swapped order, a reflection; read pseudo-vectors in B with `transform_vectors_swapped_to_B(..., pseudo=True)` (R1.27)–(R1.29) |
| `AxisFrames.kappa` (Darboux vector) | D, the axis section frame whose rows are `AxisFrames.frame` (decision 0035) |
| `ReferenceFrames.frame`, `ElementAxes.basis` | Rows of E in `xyz` at each point |

## Typed vectors and tensors

An output that holds vectors or tensors declares each array's frame and kind in
`FIELD_FRAMES` (and, for a per-point frame, which field holds its bases in
`FIELD_ATLAS`). `typed_field` reads one with all of it, so a transform needs nothing
from the caller but the target frame (R1, Section 3.14):

```python
from implicit_geometry_kernel.frames import typed_field
from implicit_geometry_kernel.blade import reference_axis

frames = reference_axis(blade).frames([1.0, 2.0])
kappa_B = typed_field(frames, "kappa").to("B").values   # pseudo-vector sign of 0025 applied
```

`TypedVectors(values, frame, kind)` takes `"point"`, `"vector"` or `"pseudo"`;
`TypedTensors(values, frame)` a symmetric 2-tensor, 3 x 3 or in-plane 2 x 2.
`.voigt(order, shear)` writes a tensor as a column that remembers its order and shear
factor (1 tensor, 2 engineering, $\sqrt{2}$ Mandel), and `.tensor()` reads it back.
S and S′ need the twist and D, C and E their bases: pass them in a `FrameAtlas`, or
let `typed_field` take them from the output. Maps into M (ply material) or R (rotor)
are refused: they need a ply angle or the turbine, which are not geometry.
Dict outputs declare their keys in a module constant: `mesh.shell.fields.CURVATURE_FIELD_FRAMES`
(`element_curvature`, `node_curvature`) and `NODE_FRAME_FIELD_FRAMES` (`node_frame`),
passed as `typed_field(out, "b", declared=CURVATURE_FIELD_FRAMES)`.

Each declaration also states the field's unit, `(frame, kind, unit)`, scalars
included: powers of the metre and the radian (`"m"`, `"m^4"`, `"1/m"`, `"rad"`,
`"1"`), `"index"` for ids, counts and flags, and `"mixed"` for patch-parameter
components whose entries differ in dimension. Typed values carry it
(`typed_field(t, "matrix").unit == "m^4"`), a frame change keeps it, `cross`
multiplies it, and `field_unit(output, name)` reads it for any field. The kernel's
geometry has no other dimensions: masses, forces and stiffnesses belong to the
packages that make them.

B, S and S′ are right-handed. The Cartesian order $(x, y, z)$ of cuts and meshes
(x towards the trailing edge, y towards the suction side, z towards the tip) is
right-handed too, so moving between them is a reflection: vectors swap their first
two components, moments and rotations also change sign ([decision 0025](../../decisions/0025-B-is-right-handed.md)).

Known and fixed defects: [bug log](../../d/D7_bug_log/frames.md). Detail of the section-level
frame handling: [section_frames](../../r/R1_frames/section_frames.md); programme inventory:
[FRAMES_INVENTORY](../../internal/FRAMES_INVENTORY.md).
