# Naming

How public names in the kernel are spelled. New names follow these rules; an
existing name that breaks one is renamed through a deprecation
([API stability](../../u/U5_stability.md)), not in place.

## Words

- **Airfoil.** Identifiers say `airfoil` (`Airfoil`, `airfoil=`). Prose in the
  manuals may say aerofoil.
- **Surface sides.** Public names and values use the full words `pressure` and
  `suction` (`side="pressure"`, `spar_cap_suction_surface`). The short forms
  `su`, `pr`, `ss`, `ps` are internal only. The ruled-strip mesher's short region
  names (`cap_su`, `te_su`, ...) leave with it in 0.9.9.
- **Leading and trailing edge.** `le` and `te` are allowed in names
  (`te_is_blunt`, `le_web_offsets_m`); they are in the [glossary](../../u/U9_glossary.md).
- **Pitch axis.** The chord fraction about which a station twists is
  `pitch_axis` everywhere, as on `Station` (maintainer, 2026-12-03). The older
  argument names `BladeGeometry(pivot_fraction=)` and
  `apply_spar_cap_runout(pitch_fraction=)` were deprecated in 0.9.7 and removed
  in 0.9.8. The rest were renamed in 0.9.8, warned for one release and were
  removed in 0.9.9: `SectionSpec.pivot_fraction`,
  `SectionSample.pivot_fraction`, the `pivot_fraction` arguments in
  `frames.transforms.geometry`, `section.midlines.export` and `plotting`,
  `frames.PIVOT_FRACTION_DEFAULT` (now `PITCH_AXIS_DEFAULT`) and
  `pitch_fraction_of_chord_from_le` on `MultiCellSection`.
- **Shell mesh regions** are named after the partitions of the cut
  (`shear_web_0`, `skin_pressure_surface:leading_edge`, `rib_1:cell_0`;
  [decision 0020](../../decisions/0020-one-region-naming-scheme.md)).

## Units

- A length is in metres and carries no suffix (`chord`, `thickness`, `h`).
- A new angle argument says its unit with `_deg` or `_rad` (`twist_deg`). Older
  bare angles such as `Station.twist` (degrees) state the unit in the docstring.
- A chord fraction is documented as one. Where one object takes the same
  quantity both as a fraction and as a length, the length ends in `_m`
  (`Stringer.position` and `Stringer.position_m`).

## Kinds of name

- Classes are nouns in CapWords (`BladeGeometry`, `ShellMesh`).
- Functions are verbs or verb phrases: `build_*` makes a new object,
  `transform_*` changes frame, `check_*` returns findings, `assert_*` raises on
  them, `read_*` and `write_*` touch files. A function that returns a named
  thing may be named for it (`shell_mesh`, `section_at`).
- A function that evaluates many points at once ends in `_many`
  (`surface_many`, `derivatives_many`).
- Module constants are UPPER_CASE.
- A name starting with `_` is private and never appears in an `__all__`.

## Frame notation

Frame maps keep the frame letters of the [frames manual](../../u/U7_packages/frames.md)
in upper case, because the letters carry meaning: `transform_moments_B_to_S`,
`transform_thickness_B_to_Sprime`, `FRAME_B`. Span coordinates keep their
symbols (`zL` for z/L, `rR` for r/R: `SpanFrameTransforms.zL_from_z`). These are the only
mixed-case function and argument names.

## One concept, one class per layer

Some concepts appear at several layers, with one class per layer. They are not
duplicates:

| Layer | Web | Example use |
|---|---|---|
| Blade input (`blade`) | `ShearWeb` | a web on a `Station` or `BladeConcept` |
| Section walls (`section.walls`) | `WebWall`, `StiffenerWall` | a wall type in a section layout |
| Signed distance (`section.walls`) | `ShearWebComponent` | the web's field in a section build |
| Topology (`blade.topology`) | `WebMember`, `WebBranch` | a web in the shell graph and its template |
| Results (`section.spec`) | `DroppedWeb` | a web the layout dropped, with the reason |
