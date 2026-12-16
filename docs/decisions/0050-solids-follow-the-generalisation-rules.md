# 0050. Solids and solid meshes follow the generalisation rules

*Asked for by the maintainer on 2026-12-16: "extend these generalisation rules to the 3D
solid / 3D meshing domain too". Proposed in this record; accepted when its pull request
merges. Extends [0049](0049-kernel-ships-the-solid-mesh.md); applies
[0033](0033-one-blade-two-doors.md) and 0035 to 0048 to the solid regions, the
section-plane solid mesh and the layered blade solid. Plan rows SR1 to SR12.*

**Decision.** A solid product of the kernel is one more image of the one blade field
([0041](0041-a-section-is-a-probe-of-one-blade-field.md)), held to the same rules as the
shell mesh and the section jet. No solid product may carry a second description of the
geometry, a coordinate of its own, a threshold, or a frame without its tag. Twelve
rules, each the solid form of a decision already taken:

1. **Read the field (0041, 0044).** The section-plane solid mesh is the mesh of a
   section jet, `probe(field, s, plane)`. On the normal plane it reads the field's runs,
   never a `z` cut projected onto the plane. The layered blade solid places every node
   at `X(s, a, n)` of the field. Past the door the span coordinate is `s`. A builder
   cut is accepted only where the field itself is built from it (its stations).
2. **One region set (0042, 0040, 0030).** The mesh meshes the regions of
   `SectionJet.regions()`, and nothing else. The solid mesher reads no constructive
   polygon, label prefix or shell-graph run that the regions do not already carry.
   Where the mesher needs a split the regions lack (the medial split of the
   trailing-edge wedge, a cap's end face), the split is added to the region set, so
   the regions, the Green's-theorem properties and the mesh describe the same
   material. Per-region mesh areas converge to the region areas, with no region that
   "differs by design".
3. **Position through the wall (0036, 0038).** Every layer interface `n_k` is a mesh
   line in the section and a mesh surface in the blade solid. Each node carries its
   parameters: run or partition, `s` (and the station it was built at), arc position
   `a` in metres, and `n`. Each element carries keys, never a stack or a laminate:
   region, partition, sub-partition, layer key, stack position and row within the
   layer.
4. **One arc length (0037).** The solid mesh measures `a` with the shell mesh's arc
   coordinate (`ShellGraph.arc_intervals`). A gap or overlap in that coordinate is a
   kernel defect, fixed where it arises (BG-107), not absorbed by the mesher.
5. **Members are records (0043).** The mesher branches on member records and region
   kinds, never on layout family letters or label prefixes such as `skin_` or
   `spar_cap_`.
6. **One frame set, typed (0035, 0046, typed tensors).** Each element's wall frame
   is the exchange frame E: `e1` the projected axis tangent, `e3` the wall normal,
   tilt included. Its fibre reference is `BladeField.reference_frame`. Both are 3D
   and carry their frame tags (D, `xyz`) on the section plane too. A 2D tangent and
   normal may be derived from them; they are not stored instead of them.
7. **Topology is a step function of span (0039, 0018, 0016, 0028, 0031).** The
   layered blade solid is swept bay by bay between the shell mesh's stations, each
   bay of one topology signature. Topology events, layer-extent ends (drop stations)
   and sub-partition windows are stations. The shell skeleton's persistent lines
   become surfaces through the thickness, so a solid node row lies under every shell
   node row, and the solid shares the shell's node ids where a solid node lies on the
   shell's node surface. Inside the solid a sub-partition's stepped thickness is real
   geometry: its layer rows end at the step.
8. **No thresholds; margins, not folds (0033 rules 5 and 7, 0047).** A snap distance,
   a "close enough" merge or a clamp in the mesher is a continuous measure in metres
   from the tolerance set (`Tolerances`), never a bare literal. A case the mesher
   cannot mesh is refused with a signed margin and a named reason. A clamp the
   mesher applies is recorded as an event in the result's provenance.
9. **Exact decisions, accurate constructions (0048).** Every combinatorial choice in
   the mesher (side of a line, point in a region, ray crossing, element orientation)
   uses the kernel's exact predicates. Every constructed point (a mitre, a medial
   point, a mid-side node on a true curve) has a stated error order in its R section
   and a V check.
10. **Derivatives from the field (0045, BG-105).** Node velocities per layer thickness
    and per design parameter, and span rates of first and second order, come from the
    field's derivatives at fixed `(a, n)` and fixed mesh topology, not from
    differencing two meshes. They are checked against central differences.
11. **Provenance and one naming scheme (0047, 0020).** Every solid mesh and every
    export carries the provenance record and the geometry digest. Region names are
    the partition names the shell mesh uses, and layer keys are the ply book's, both
    unchanged.
12. **One set of invariants, two ladders (0033 rule 8, 0032, 0049).** The checks are
    those of 0049, plus closure with the shell mesh: the solid wall's node surface at
    `(s, a)` is the shell node at `(s, a)`. They run on reference blades and on new
    designs alike. Independent references are the Gmsh solid mesh of the same regions
    (benchmark, plan L10) and the OpenCascade volumes of the regions (plan RR7).

**Plies stay outside (0001, plybook decision 0005).** How many plies a layer has and
where each ends is the ply book's. The kernel meshes the layer extents it is given.
Rows per layer are a mesh parameter (a count or a target size through the wall), not
ply knowledge. Whole-ply extents come from plybook (plan P11, `whole_ply_extents`).

**Why.** The generalisation decisions 0035 to 0048 were taken on the shell mesh and
the section jet. The solid mesh is a third image of the same blade, and each rule it
skips is a place where two images disagree. The first section-plane mesher found this:
it reads constructive polygons beside the regions, its trailing-edge regions differ
from the jet's by up to 8 % by design, it works around a gap in the arc coordinate
(BG-107), and it decides with bare tolerances. Writing the rules before the code
merges keeps the solid on the path the shell took.

**Follows.**
- Plan rows SR1 to SR12 carry the rules into code, with checks. The section-plane
  mesher (G35, #357) is reviewed against them before it merges. The table in the plan
  says where the work in progress already holds and what is left.
- BG-107 is fixed in `ShellGraph.arc_intervals` before the solid mesher relies on it.
- The trailing-edge medial split moves into `solid_regions()` (amending the 0040
  regions), so `SectionJet.regions()` and the mesh share it.
- The layered blade solid (0049, form 2) is built to rules 1, 3, 7 and 10 from the
  start.
