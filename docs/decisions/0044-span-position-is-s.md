# 0044. Past the door the span position is s; z is an input format

*Accepted 2026-12-12 (plan gap G3).*

*Note, 2026-12-15 (0.9.14, plan CR17):* the public `section_normal_at` (function and
`BladeGeometry` method) is removed; the normal section is
`blade.probe(field, s, plane="normal")` ([decision 0041](0041-a-section-is-a-probe-of-one-blade-field.md)).
The builder's normal cut stays private as the independent measure of the section twist.

*Note, 2026-12-18 (#438):* the first consequence has landed. `element_axes` and
`reference_frames` project the axis tangent `d3` at each point's `z` by default, ribs
and the tip closure keep the section chord, and the fibre-rule angles of
[decision 0051](0051-fibre-rules-are-geometry.md) are measured from that `e1`. The
bent-axis closure check passes without `xfail`. Golden numbers are unchanged (no
golden blade has a bent axis). Stations by index and transverse members at `s` are
still open.

**Decision.** Decision [0035](0035-one-twist-and-one-exchange-frame.md) measures the
frame and its rates per metre of the reference axis's arc length `s`. Past the door
every span quantity uses the same coordinate: span laws, thickness fields, layer
extents' windows, stations and their identity, and sections. `z` laws are converted
once at the door. Two consequences follow on a bent axis:

- the laminate frame E takes `e1` as the axis tangent `d3` projected onto the
  element, not the global `+z` (on a straight axis they are the same);
- transverse members (ribs, the tip closure) are placed at `s` with an explicit plane
  rule: normal to the axis, or of constant `z` as an option.

**Why.** On a straight axis `s` and `z` differ by a constant, and nothing changes. On
a prebent or swept blade, three objects that should be one come apart today: E's
`e1` is `+z` projected (`mesh/shell/frames.py`), ribs and the tip closure lie in
planes of constant `z`, and `section_normal_at` re-resolves the walls from the chord
fractions authored at `z` rather than reading the 3D walls (decision 0041). Stations
are looked up by `round(z, 9)` in 46 places in 16 files.

**Follows.**
- Closure checks in `tests/canonical/test_span_position.py`: on a straight axis E's
  `e1` is the projected tangent (passes); on a flapwise-bent axis it is too (strict
  `xfail`).
- With the code: a normal-plane probe's wall points lie on the 3D field to round-off;
  stations are identified by index ([0038](0038-mesh-nodes-carry-their-parameters.md)).
- Ply angles about E's `e1` move on bent blades when this lands: a golden-number and
  MIGRATING note, and a consumer notice for shell-fem and plybook.
