# Decision records

Short records of choices the maintainer has made, so they are not reopened by
accident. Each says what was decided, why, and what follows. To change one, add a
new record that supersedes it; do not edit history.

| No. | Decision | Date |
|-----|----------|------|
| [0001](0001-geometry-only.md) | The kernel is geometry only | 2026-11-04 |
| [0002](0002-sdf-self-contained.md) | `sdf/` stays self-contained | 2026-11-04 |
| [0003](0003-layout-catalogue-front-door.md) | The layout catalogue is the front door; ribs are a spanwise axis | 2026-11-06 |
| [0004](0004-cap-on-skin-mid-surface.md) | Cap and skin share the skin mid-surface; eccentricity is applied downstream | 2026-11-10 |
| [0005](0005-kernel-shell-mesh.md) | The kernel ships the analysis shell mesh; consumers do not remesh | 2026-11-10 |
| [0006](0006-tip-closure-not-a-rib.md) | The tip closure is part of the skin shell, not a rib | 2026-11-10 |
| [0007](0007-rib-cells-as-triangles.md) | Rib and tip-closure cells are triangles | 2026-11-21 |
| [0008](0008-versioning.md) | Releases stay on 0.9.x; tags are the maintainer's | 2026-11-11 |
| [0009](0009-consumer-gaps-are-kernel-work.md) | Geometry a consumer computes on top of the kernel is kernel work | 2026-11-12 |
| [0010](0010-no-private-data.md) | No confidential blade data in this repository | 2026-11-05 |
| [0011](0011-tags.md) | Tags name releases only and are permanent | 2026-11-21 |
| [0012](0012-conventional-commits.md) | Commits follow Conventional Commits | 2026-11-21 |
| [0013](0013-release-workflow-tags.md) | The release workflow makes tags; supersedes "maintainer only" in 0008 and 0011 | 2026-11-22 |
| [0014](0014-smooth-authored-span-laws.md) | Authored span laws may be smooth (PCHIP) with a station-density check; tables stay linear; thickness is t = f(s, z) | 2026-11-22 |
| [0015](0015-partition-mesher.md) | The shell mesh is built per partition on a (t, z) patch from a shared skeleton | 2026-11-22 |
| [0016](0016-property-only-sub-partitions.md) | Sub-partitions step properties, never geometry | 2026-11-22 |
| [0017](0017-analytic-surface-derivatives.md) | Surface derivatives and curvature are analytic, not finite differences | 2026-11-22 |
| [0018](0018-terminations-on-persistent-mesh-lines.md) | Terminations ride persistent mesh lines; count-changing bands are an opt-in later step | 2026-11-25 |
| [0019](0019-gmsh-benchmark-wrapper.md) | The kernel keeps an optional Gmsh wrapper to benchmark its own mesher; supersedes "no Gmsh driver" in 0005 | 2026-12-01 |
| [0020](0020-one-region-naming-scheme.md) | Shell mesh regions keep one naming scheme: the partition names; consumers move off the ruled short names | 2026-12-01 |
| [0021](0021-curved-second-order-shell-mesh.md) | The curved second-order shell mesh is an optional layer on the linear mesh | 2026-12-01 |
| [0022](0022-frame-maps-of-vectors-are-geometry.md) | Frame maps of force and moment vectors are geometry; the kernel still computes no loads | 2026-12-03 |
| [0025](0025-B-is-right-handed.md) | B, S and S′ are right-handed; cuts and meshes are B in swapped order, a reflection (pseudo-vectors change sign) | 2026-12-03 |
| [0026](0026-transverse-members-take-the-twisted-chord.md) | Ribs and the tip closure take the section's twisted chord as the reference-frame fallback | 2026-12-03 |
| [0023](0023-green-theorem-property-backend.md) | Green's theorem on tagged label boundaries is a second property-integration path (backend `"green"`) beside the quadtree; `"hybrid"` stays the default | 2026-12-03 |
| [0024](0024-sections-normal-to-a-curved-axis.md) | Sections may also be cut normal to a curved reference axis (opt in; the `z` plane stays the authored and default plane); frames are rotation-minimising plus the twist law | 2026-12-03 |
| [0027](0027-windio-reader-in-the-library.md) | The windIO 2.x blade reader (outer shape and structure) is in the library: `read_windio_outer_shape`, `BladeGeometry.from_windio`; windIO twist is the kernel's theta | 2026-12-04 |
| [0028](0028-layer-extents.md) | Layer extents: named layers that stack on bands, placed by the kernel; the caller owns plies and drop rules; amends 0016 | 2026-12-04 |
| [0029](0029-curvature-contract-for-shell-elements.md) | Curvature for shell elements: k1, k2 signed against the reported normal (patch or element), d1, d2 as 3D unit vectors, and the curvature tensor b; additive | 2026-12-05 |
| [0030](0030-trailing-edge-treatment.md) | Trailing edge from root cylinder to sharp tip: a medial bond behind the point where the stacks meet, a named closure on aft-facing faces, continuous measures and one changeover bay per crossing; the exact solid is the reference. Amendment 1: shapes cylindrical, blunt (round), truncated; no structure thinner than two plies | 2026-12-05, amended 2026-12-08 |
| [0031](0031-metric-layer-edges-and-partial-layers.md) | Layer extents may have metric edges (`Inset`) resolved through the host width; `mesh_lines="span"` carries a partial layer at its covered share; amends 0028 | 2026-12-05 |
| [0032](0032-solid-geometry-for-benchmarks.md) | Solid geometry is exported for benchmarks and meshed by Gmsh; the shell mesh stays the product; extends 0019; amended by 0049 | 2026-12-08 |
| [0033](0033-one-blade-two-doors.md) | One blade, two doors: reference blades and new designs share every step after input; eight rules (conventions converted at the door and reported, metres on the surface, no thresholds, margins not folds, two verification ladders) | 2026-12-09 |
| [0034](0034-reference-axis-offsets-are-c2.md) | Reference-axis offsets are a C2 cubic spline (`CubicSplineLaw`) where they would be PCHIP, so the axis curvature is continuous; PCHIP stays for chord, twist, pitch and thickness | 2026-12-06 |
| [0035](0035-one-twist-and-one-exchange-frame.md) | one twist (the chord angle in the plane normal to the axis) and one exchange frame; the frame's Darboux vector carries prebend, presweep and pretwist, so taper rates carry none | 2026-12-12 |
| [0036](0036-position-through-the-wall.md) | a wall point is X(s, t, n); layers are intervals of n; every eccentricity is derived from the stack | 2026-12-12 |
| [0037](0037-position-around-the-wall.md) | one arc length in metres around the section; partition t, insets and windIO arcs are derived from it | 2026-12-12 |
| [0038](0038-mesh-nodes-carry-their-parameters.md) | shell mesh nodes are images of (partition, station, arc position) and carry them | 2026-12-12 |
| [0039](0039-topology-signature-along-the-span.md) | topology is a step function of span; events are its jumps, with their positions | 2026-12-12 |
| [0040](0040-trailing-edge-regions-tile.md) | the trailing-edge treatment and its joints are one set of regions that tile their zone | 2026-12-12 |
| [0041](0041-a-section-is-a-probe-of-one-blade-field.md) | a section is a probe of one blade field X(s, a, n), refined between stations; it returns a section jet (placement, walls, layers, regions and properties, rates, topology, provenance); the mesh is probed the same way | 2026-12-12 |
| [0042](0042-section-regions-tile-the-section.md) | section regions tile the section; the two property methods (Green's theorem on boundaries, area integration on the SDF) read the same regions and agree | 2026-12-12 |
| [0043](0043-members-are-records.md) | members are records in (s, a); both doors compile to them, and layout family letters only name presets | 2026-12-12 |
| [0044](0044-span-position-is-s.md) | past the door the span position is the axis arc length s; z is an input format | 2026-12-12 |
| [0045](0045-design-derivatives-of-the-field.md) | design derivatives are derivatives of the one blade field | 2026-12-12 |
| [0046](0046-ply-angle-reference-field.md) | ply angles are measured from one reference field, the projected axis tangent | 2026-12-12 |
| [0047](0047-provenance-and-archive.md) | every result carries one provenance record (versions, git, dependencies, tolerances, environment, inputs digest, events), in every file format; results round-trip through one versioned archive | 2026-12-15 |
| [0048](0048-exact-decisions-accurate-constructions-no-masking.md) | Exact decisions, accurate constructions, no masking: robust predicates for every combinatorial decision, a stated error order for every construction, SDF nodes say exact distance or Lipschitz bound, no epsilon guards or silent repairs | 2026-12-15 |
| [0049](0049-kernel-ships-the-solid-mesh.md) | the kernel ships a partition-conformal solid mesh beside the shell mesh: the section-plane mesh of a section and the layered blade solid, with keys, frames, node parameters and derivatives; amends 0032 | 2026-12-15 |
| [0050](0050-solids-follow-the-generalisation-rules.md) | solids and solid meshes follow the generalisation rules: read the field, one region set, position through the wall, one arc length, member records, typed frames, topology bays, no thresholds, exact predicates, field derivatives, provenance, one set of invariants; extends 0049 | 2026-12-16 |
| [0051](0051-fibre-rules-are-geometry.md) | fibre rules are geometry the kernel evaluates: a ply book hands a rule with a layer extent, the kernel reports each layer's angle per element about E's e1; the angle is never the kernel's choice; amends SCOPE.md | 2026-12-18 |
| [0052](0052-shell-mesh-sizing-contract.md) | the shell mesh meets one sizing contract on every concept, in multiples of `h`: mesh lines closer than `e h` are one line, column counts follow bay width with all-quad transitions, every topology event is a row, span pitch graded 2 to 1; amends 0018 | 2026-12-22 |
| [0053](0053-a-door-at-every-directory-level.md) | every directory of the library has a door (`__all__`) and code enters it there; underscore names stay in their directory; siblings have one order; checked by `scripts/check_doors.py` against a baseline that only shrinks | 2026-12-22 |
| [0054](0054-a-blade-is-built-from-one-definition-record.md) | a blade is built from one frozen `BladeDefinition` record: every door (windIO, planform CSV, concept, keyword authoring) returns it, `BladeGeometry(definition)` builds from it, a writer is its reader's inverse, and the archive and digests store it | 2026-12-22 |
| [0055](0055-a-mesh-node-moves-with-the-surfaces-it-lies-on.md) | a mesh node's design velocity is the least motion that keeps it on every surface and moving partition line it lies on (`N⁺V`, rank read from the skeleton), plus a named tangential gauge; conditioning is reported per node, not thresholded | 2026-12-25 |
| [0056](0056-a-field-says-how-settled-its-labels-are-and-what-its-zero-set-is.md) | every field sample carries a label margin (one rule per combinator) and every distance record says whether its zero set is the boundary or a superset; eroding a superset is refused | 2026-12-25 |
| [0061](0061-a-layer-counts-from-its-start-up-to-its-end.md) | a layer extent is in a section cut from its start up to, and not at, its end, except where its own wall ends there (the tip, or the end of a web, a cap or a bay of the skin); clarifies 0036 | 2026-12-30 |
