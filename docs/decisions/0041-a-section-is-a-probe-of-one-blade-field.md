# 0041. A section is a probe of one blade field; it returns a section jet

*Accepted 2026-12-12 (plan rows CR7 to CR11). The truth between stations, option B
below, was chosen by the maintainer on 2026-12-12.*

*Note, 2026-12-15 (0.9.14, plan CR17):* the public `section_normal_at` (function and
`BladeGeometry` method) and `cut_layer_assignment` are removed (deprecated in 0.9.13, #314); the normal section is
`blade.probe(field, s, plane="normal")`.
`SectionJet.layer_assignment` reports a section's layers. `section_at` stays the builder cut the field is built through, not a wrapper (the maintainer's choice, #314). The builder's normal cut stays private as the independent measure of the section twist.

**Decision.** The blade has one 3D description, the **blade field**
X(s, a, n) of decisions [0035](0035-one-twist-and-one-exchange-frame.md) to
[0037](0037-position-around-the-wall.md). Every section, every mesh and every region
is read from it.

- **Truth between stations (option B).** The 2D section builder runs at stations.
  Patches join the stations within each interval of constant topology
  ([0039](0039-topology-signature-along-the-span.md)). Stations are added until every
  structural line (the skin, web feet, cap edges and band edges, not only the leading
  and trailing edges) is within a stated `eps` of the builder at mid-bay. A station
  cap stops refinement and is reported when it is hit.
- **A section is a probe.** `probe(s, plane)` intersects the field with a plane at
  `s`, either normal to the reference axis ([0024](0024-sections-normal-to-a-curved-axis.md))
  or of constant `z`. It returns a **section jet**:
  1. placement: the axis point, the frame `d1, d2, d3` in B with the measured twist,
     the Darboux vector `k` per metre of arc, and `ds/dz`;
  2. walls: each run as a curve `xi(a)` in the plane, with tangent, curvature
     ([0029](0029-curvature-contract-for-shell-elements.md)) and the junctions;
  3. through the wall: each point's layer intervals `[n0, n1]` with their keys
     ([0036](0036-position-through-the-wall.md));
  4. regions, cells and properties: the regions that tile the section (decision 0042),
     the closed cell wall loops as faces of the labelled wall graph, and the geometric
     section properties per region and in total, with their sensitivities;
  5. rates: the normal velocity `v_n` of each wall point and the velocities of each
     partition's ends, measured in the moving frame (shape rate = total rate minus
     `k x xi`), and the rates of the layer intervals;
  6. topology context: the signature at `s`, the nearest events, and two one-sided
     jets where an event or a linear knot sits at `s`;
  7. provenance: the source (builder, field or mesh), the bound on the gap to the
     builder, and the stations used.
- **A probe of the mesh.** `probe(mesh, s, plane)` returns the same object from the
  shell mesh: each element the plane crosses gives a segment with its element id,
  interpolation weights and point record ([0038](0038-mesh-nodes-carry-their-parameters.md)).
  It is exact at a mesh station and within the mesh's own error elsewhere.
- **Consumers.** `section_at` becomes `probe(s, "z")` and `section_normal_at` becomes
  `probe(s, "normal")`, keeping their return types through a deprecation cycle, with
  `source="builder"` kept for one release. The jet's protocol is versioned in
  `contract/`, so a consumer that may not import the kernel reads it by duck typing.

**Why.** "The section at z" means two different objects today. `section_at(z)`
interpolates the inputs to `z` and runs the 2D builder afresh; `PartitionPatch`, and
so the shell mesh, interpolates the station cuts' results. They agree only at the
stations: on a 6 m test blade (chord 2.0 to 0.8 m, NACA 0030 to 2412, twist 20 to
0 deg) the largest wall offset between stations is 14 mm with 4 stations, 3 mm with 7
and 0.17 mm with 25. The mesher picks stations by the sagitta of the leading and
trailing edges only, so web feet and cap edges are not held to that budget. There is
no public way to slice a `ShellMesh`, so a section model reads `section_at` while a
shell model reads the mesh, and between mesh stations they describe different
material. Taper rates are differenced from two cuts in a consumer (plan G33). With
one field, the builder stays exact at stations, every image reads the same surface,
and rates are analytic (decision [0017](0017-analytic-surface-derivatives.md)).

Rates are given as `v_n` and end velocities, not as `d xi / ds` at fixed `t`, because
a partition's normalised `t` slides when a cap edge or web foot moves: a rate at fixed
`t` carries a tangential part no material point has. They are measured in the moving
frame so prebend, sweep and twist are counted once, in `k` (the fault BG-100 was).

**Follows.**
- Closure checks in `tests/canonical/test_section_probe.py`: at a station the field
  is the builder's cut to round-off (strict `xfail`: `PartitionPatch` resamples each
  run at 33 values of `t` and leaves the builder's points by up to about 0.05 mm);
  between stations it is within `eps` = 1 mm (strict `xfail`: 12 to 14 mm on the
  4-station test blade); a probe of the mesh equals the section at a mesh station
  (strict `xfail`: no mesh probe yet).
- Checks added with the code: the jet's rates equal centred differences of probes to
  `O(h^2)`; a prismatic section on a bent axis has zero shape rate; on a straight axis
  the normal and `z` probes are the same object; cell areas add to the enclosed area.
- Plan rows CR7 (field), CR8 (point record), CR9 (probe), CR10 (rates; closes G33,
  #244), CR11 (mesh probe and `solid_regions()`).
- Refinement only converges once the builder has no jumps of its own: the morph switch
  at t/c 0.6, the silent cap clamp and `te_blunt_eps` are fixed first (rules 5 and 7
  of [0033](0033-one-blade-two-doors.md)).
