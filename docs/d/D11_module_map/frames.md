<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.frames`

Geometric coordinate frames R / B / S / S′ and the shell basis C, with point and tensor transforms.

17 modules, 2,976 lines, 76 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.frames`

Geometric coordinate frames R / B / S / S′ and the shell basis C, with point and tensor transforms. Package, 143 lines, [source](../../../src/implicit_geometry_kernel/frames/__init__.py).

## `implicit_geometry_kernel.frames.facade`

Thin `CoordinateFrameTransforms` facade over the span and tensor kernels. Module, 226 lines, [source](../../../src/implicit_geometry_kernel/frames/facade.py).

| Name | Kind | Summary |
|---|---|---|
| `CoordinateFrameTransforms` | class | Stable API facade: R↔B span maps plus S↔B tensor transforms. |
| `CoordinateFrameTransforms.transform_second_moments_S_to_B` | method | Second moments of area from S to B (forwards to `frames.tensors.transform_second_moments_S_to_B`). |
| `CoordinateFrameTransforms.transform_second_moments_B_to_S` | method | Second moments of area from B to S (forwards to `frames.tensors.transform_second_moments_B_to_S`). |
| `CoordinateFrameTransforms.transform_moments_B_to_S` | method | Bending moments from B to S (forwards to `frames.tensors.transform_moments_B_to_S`). |
| `CoordinateFrameTransforms.transform_moments_S_to_B` | method | Bending moments from S to B (forwards to `frames.tensors.transform_moments_S_to_B`). |
| `CoordinateFrameTransforms.transform_thickness_B_to_Sprime` | method | A thickness from B to S' (forwards to `frames.tensors.transform_thickness_B_to_Sprime`). |
| `CoordinateFrameTransforms.transform_thickness_Sprime_to_B` | method | A thickness from S' to B (forwards to `frames.tensors.transform_thickness_Sprime_to_B`). |
| `CoordinateFrameTransforms.transform_forces_B_to_S` | method | Shear forces from B to S (forwards to `frames.tensors.transform_forces_B_to_S`). |
| `CoordinateFrameTransforms.transform_forces_S_to_B` | method | Shear forces from S to B (forwards to `frames.tensors.transform_forces_S_to_B`). |

## `implicit_geometry_kernel.frames.ids`

Frame names: the integer ids and the short tags of the frames R, B, S, S', C, D, E, M. Package, 40 lines, [source](../../../src/implicit_geometry_kernel/frames/ids/__init__.py).

## `implicit_geometry_kernel.frames.ids.frame_ids`

Locked structural frame identifiers (S / S′ / B / D / xyz). Module, 49 lines, [source](../../../src/implicit_geometry_kernel/frames/ids/frame_ids.py).

## `implicit_geometry_kernel.frames.ids.frame_tags`

Canonical short frame tags for structural containers across `src`. Module, 102 lines, [source](../../../src/implicit_geometry_kernel/frames/ids/frame_tags.py).

| Name | Kind | Summary |
|---|---|---|
| `require_frame_tag` | function | Require an exact canonical `FrameTag` (no alias rewriting). |

## `implicit_geometry_kernel.frames.tensors`

Pure S <-> B tensor and vector maps: second moments (inertia), moments, forces and thickness, and the typed vectors and tensors that carry their frame, kind and Voigt order. Package, 68 lines, [source](../../../src/implicit_geometry_kernel/frames/tensors/__init__.py).

## `implicit_geometry_kernel.frames.tensors.forces`

Force vectors between the S and B frames. Module, 92 lines, [source](../../../src/implicit_geometry_kernel/frames/tensors/forces.py).

| Name | Kind | Summary |
|---|---|---|
| `transform_forces_B_to_S` | function | Transform force/shear vectors from Blade frame (B) to Station frame (S). |
| `transform_forces_S_to_B` | function | Transform force/shear vectors from Station frame (S) to Blade frame (B). |

## `implicit_geometry_kernel.frames.tensors.inertia`

Second moments of area between the S and B frames, and the structural product moment. Module, 356 lines, [source](../../../src/implicit_geometry_kernel/frames/tensors/inertia.py).

| Name | Kind | Summary |
|---|---|---|
| `structural_product_moment` | function | Structural `Ixy_B` implied by two independently stated stiffnesses. |
| `transform_second_moments_S_to_B` | function | Transform second moments of area from Station frame (S) to Blade frame (B). |
| `transform_second_moments_B_to_S` | function | Transform second moments of area from Blade frame (B) to Station frame (S). |

## `implicit_geometry_kernel.frames.tensors.moments`

Bending and torsion moment vectors between the S and B frames. Module, 189 lines, [source](../../../src/implicit_geometry_kernel/frames/tensors/moments.py).

| Name | Kind | Summary |
|---|---|---|
| `transform_moments_B_to_S` | function | Transform bending moments from Blade frame (B) to Station frame (S). |
| `transform_moments_S_to_B` | function | Transform bending moments from Station frame (S) to Blade frame (B). |

## `implicit_geometry_kernel.frames.tensors.thickness`

Wall thickness between the S' and B frames. Module, 48 lines, [source](../../../src/implicit_geometry_kernel/frames/tensors/thickness.py).

| Name | Kind | Summary |
|---|---|---|
| `transform_thickness_B_to_Sprime` | function | Transform a scalar section depth from B frame to S' frame. |
| `transform_thickness_Sprime_to_B` | function | Transform a scalar section depth from S' frame to B frame. |

## `implicit_geometry_kernel.frames.tensors.typed`

Typed vectors and symmetric tensors: components that carry their frame (plan CR14). Module, 737 lines, [source](../../../src/implicit_geometry_kernel/frames/tensors/typed.py).

| Name | Kind | Summary |
|---|---|---|
| `parse_unit` | function | The exponents of the metre and the radian in `unit`; `None` for a label. |
| `FrameAtlas` | class | What the station and per-point frames need: the twist and the bases. |
| `FrameAtlas.merged` | method | This atlas with every entry `other` sets taken from `other`. |
| `FrameAtlas.basis` | method | `Q_F`, `(3, 3)` or `(n, 3, 3)`: components in `tag` are `Q_F v_xyz`. |
| `FrameAtlas.from_axis_frames` | method | The `D` bases of an `AxisFrames`. |
| `TypedVectors` | class | Vector components with their frame and kind. |
| `TypedVectors.to` | method | The same vectors in `frame`; `atlas` adds or overrides what the frames need. |
| `TypedVectors.cross` | method | `self x other` in this frame's own components; a pseudo-vector if both are vectors. |
| `TypedTensors` | class | Symmetric 2-tensor components with their frame. |
| `TypedTensors.dim` | property |  |
| `TypedTensors.to` | method | The same tensors in `frame`: `M T M^T` with `M` the map between the frames. |
| `TypedTensors.voigt` | method | The tensors as columns in `order` with `shear` times each off-diagonal entry. |
| `VoigtVectors` | class | A symmetric tensor as a column, with the order and shear factor that read it back. |
| `VoigtVectors.tensor` | method | The full symmetric tensor. |
| `VoigtVectors.to` | method | The column in `frame`, same order and shear factor. |
| `typed_field` | function | A declared array field of a kernel output, typed. |
| `field_unit` | function | The unit a kernel output declares for its field `name`, scalars included. |
| `check_field_frames` | function | Problems with `cls`'s `FIELD_FRAMES` and `FIELD_ATLAS` declarations (empty when sound). |

## `implicit_geometry_kernel.frames.transforms`

Maps between frames: NACA to S, the twist S to B, the span map R to B, the swapped order, and rotations (SO(3), screws). Package, 72 lines, [source](../../../src/implicit_geometry_kernel/frames/transforms/__init__.py).

## `implicit_geometry_kernel.frames.transforms.geometry`

NACA ↔ zero-twist pitch-axis station ↔ twisted pitch-axis blade transforms. Module, 172 lines, [source](../../../src/implicit_geometry_kernel/frames/transforms/geometry.py).

| Name | Kind | Summary |
|---|---|---|
| `naca_to_zero_twist_pitch_axis_station_frame` | function | Raw NACA `(x_chord, y_thickness)` → canonical S `(X_S, Y_S)`. |
| `zero_twist_pitch_axis_station_frame_to_naca` | function | Inverse of `naca_to_S`. |
| `rotate_zero_twist_pitch_axis_station_frame_to_twisted_pitch_axis_blade_frame` | function | Rotate canonical S points by twist → B (twisted pitch-axis blade frame). |
| `rotate_zero_twist_pitch_axis_station_frame_to_twisted_pitch_axis_blade_frame_swapped_order` | function | S → B for a legacy **swapped** `(Y, X)` section-plane array. |
| `rotate_twisted_pitch_axis_blade_frame_to_zero_twist_pitch_axis_station_frame` | function | Inverse of S→B rotation (rotation by `-twist_rad`). |
| `naca_to_twisted_pitch_axis_blade_frame` | function | Raw NACA `(x_chord, y_thickness)` → canonical B `(X_B, Y_B)`. |
| `twisted_pitch_axis_blade_frame_to_naca` | function | Inverse of `chord_to_blade`. |

## `implicit_geometry_kernel.frames.transforms.point_transforms`

2-D point transforms for S/B outlines and S-prime centroid shifts. Module, 220 lines, [source](../../../src/implicit_geometry_kernel/frames/transforms/point_transforms.py).

| Name | Kind | Summary |
|---|---|---|
| `rotate_points_2d` | function | Rotate 2-D points counter-clockwise about the origin. |
| `transform_points_S_to_B` | function | Station (S) to Blade (B) via inverse twist rotation. |
| `transform_points_B_to_S` | function | Blade (B) to Station (S) via forward twist rotation. |
| `transform_points_S_to_Sprime` | function | S to S-prime by translating the origin onto the section centroid. |
| `transform_points_Sprime_to_S` | function | S-prime to S (inverse of transform_points_S_to_Sprime). |
| `transform_points_aerofoil_to_S` | function | Chord-scaled aerofoil (x, y) to Station frame via axis swap + pivot. |
| `r_over_R_from_z_over_L` | function | Convert B-frame z/L to R-frame r/R from scalars alone. |

## `implicit_geometry_kernel.frames.transforms.rotations`

Rotations and rigid placements on SO(3) and SE(3) (plan CR10, decision 0035). Module, 123 lines, [source](../../../src/implicit_geometry_kernel/frames/transforms/rotations.py).

| Name | Kind | Summary |
|---|---|---|
| `so3_exp` | function | The rotation matrix of rotation vector `w` (axis times angle, radians), Rodrigues. |
| `so3_log` | function | The rotation vector of rotation matrix `R` (angle in [0, pi]). |
| `interpolate_frames` | function | The frame a fraction `w` of the way from frame `F0` to `F1` on SO(3). |
| `Screw` | class | The rate of a rigid placement along the axis: angular velocity and velocity, in G (R12.5). |
| `Screw.in_frame` | method |  |
| `Screw.point_velocity` | method | Velocity of points carried rigidly with the placement: `v + omega × (p - origin)`. |
| `screw_between` | function | The constant screw that carries placement `(F0, r0)` to `(F1, r1)` over `ds`. |

## `implicit_geometry_kernel.frames.transforms.span`

R↔B span grid converters and locii. Module, 239 lines, [source](../../../src/implicit_geometry_kernel/frames/transforms/span.py).

| Name | Kind | Summary |
|---|---|---|
| `SpanFrameTransforms` | class | Transforms between Radial (R), Blade (B), Station (S), and S′ frames. |
| `SpanFrameTransforms.r_root_R` | property | Normalized radial position of blade root (smallest r/R value). |
| `SpanFrameTransforms.L` | property | Blade length [m], computed from r_root_R as L = R * (1 - r_root_R). |
| `SpanFrameTransforms.R_hub` | property | Distance from rotor origin to blade root [m]. |
| `SpanFrameTransforms.r_from_rR` | method | Convert r/R to r [m]. |
| `SpanFrameTransforms.r_from_z` | method | Convert z [m] to r [m]. |
| `SpanFrameTransforms.r_from_zL` | method | Convert z/L to r [m]. |
| `SpanFrameTransforms.z_from_r` | method | Convert r [m] to z [m]. |
| `SpanFrameTransforms.z_from_rR` | method | Convert r/R to z [m]. |
| `SpanFrameTransforms.z_from_zL` | method | Convert z/L to z [m]. |
| `SpanFrameTransforms.rR_from_r` | method | Convert r [m] to r/R. |
| `SpanFrameTransforms.rR_from_z` | method | Convert z [m] to r/R. |
| `SpanFrameTransforms.rR_from_zL` | method | Convert z/L to r/R. |
| `SpanFrameTransforms.zL_from_r` | method | Convert r [m] to z/L. |
| `SpanFrameTransforms.zL_from_rR` | method | Convert r/R to z/L. |
| `SpanFrameTransforms.zL_from_z` | method | Convert z [m] to z/L. |

## `implicit_geometry_kernel.frames.transforms.swapped`

Three-dimensional vectors between the swapped order and the blade frame B. Module, 100 lines, [source](../../../src/implicit_geometry_kernel/frames/transforms/swapped.py).

| Name | Kind | Summary |
|---|---|---|
| `transform_vectors_swapped_to_B` | function | Components `(..., 3)` in the swapped order `(x, y, z)` read in B `(X, Y, Z)`. |
| `transform_vectors_B_to_swapped` | function | Components `(..., 3)` in B read in the swapped order; the inverse of `transform_vectors_swapped_to_B` (the map is its own inverse). |
