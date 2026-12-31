# 0061. A layer counts from its start up to, and not at, its end

*Accepted by the maintainer on 2026-12-30, for 0.9.20 (issue #766). Clarifies
[0036](0036-position-through-the-wall.md) and applies the row rule of
[0052](0052-shell-mesh-sizing-contract.md) to section cuts.*

**Decision.** A layer extent with the span window `[z0, z1]` is in the section cut at `z`
where `z0 <= z < z1`, to the coincidence tolerance. It is also in the cut at `z = z1` where
its own wall ends there:

1. at the tip of the blade;
2. at the end of a web, a cap or a bay of the skin, read as a partition that the section
   just outboard does not have. If a layer given to the whole region begins over that part
   of the wall, the beginning layer counts instead.

A cut on a layer's end therefore has the layers just outboard of it, whether another
layer begins there or none does.

**Why.** With both ends in the window, two ply groups that meet at a position were both in
the cut there, and the wall was too thick with no error (BG-336). A cut on a step already
has the blade's own wall just outboard of it (BG-245), and the shell elements that start on
a layer's end have the layers past it, so a cut that kept the ending layer disagreed with both. A rule
that keeps the end at the tip only would leave a web with no layers in the cut where the web
ends.

**Where it holds.** `SectionJet.layer_assignment` and `point_layers`,
`section_solid_mesh(extents=)`, and `assign_layer_extents` for an element whose middle is on
a layer's end. Meshes that are given the extents have a row there and do not change.

**Follows.**

- A cut where every layer of a wall that goes on ends has no layers there, as the section
  just outboard. The wall keeps its own thickness.
- `LayerExtent.contains` still includes both ends. It says whether a point is in the band,
  not which layers a wall has.
- A consumer that stacks plies by span position uses the same rule.
