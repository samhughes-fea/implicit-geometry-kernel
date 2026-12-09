# 0031. Metric layer edges, host widths and layers carried in part; amends 0028

*Proposed for the maintainer's review on 2026-12-05 (plan G32).*

**Decision.** Three additions to the layer extents of
[0028](0028-layer-extents.md), so a caller can stagger plies across a wall
without computing geometry the kernel already has:

- **Metric edges.** Either end of a band's or layer extent's `t_range` may be
  a `structure.Inset(edge, metres)`: `metres` (a number or a span law) in from
  the host's `"start"` or `"end"`, or from a reference `t` (a number or a span
  law, signed towards increasing `t`). The kernel resolves it through the
  host's width at the mesh's stations (`blade.resolve_insets`), linear between
  stations as the mesh is. The partition mesher and `assign_layer_extents` /
  `assign_sub_partitions` resolve it themselves; `t_window` of an unresolved
  inset raises.
- **Host width.** `blade.host_width(geo, host, z)` is the arc length in metres
  of a loop partition, web or stringer at `z` (NaN where absent), measured on
  the same mid-line as `t`. A caller reads it to tighten a stagger where the
  wall narrows or to end a ply that would fall below a minimum width.
- **Layers carried in part.** `LayerExtent(mesh_lines="span")` keeps the
  extent's span ends as mesh stations but puts no mesh line on its `t` edges.
  An element a `t` edge crosses carries the layer at the share of its width the
  extent covers (thickness times share, averaged over its two station rows);
  `LayerAssignment.layer_shares` reports each share. `mesh_lines="all"`, the
  default, is 0028 unchanged.

**Why.** A ply drop ramps over a stagger: in a cap of tens of plies, each ply
stops a few ramp lengths (ramp ratio times ply thickness) inside the one
outside it. Given in `t`, such an edge moves in metres as the cap narrows,
so a caller had to rebuild the host's arc length to keep it fixed; the kernel
owns that length. And a mesh line on every ply edge of such a stagger would
put tens of lines across a cap a few elements wide. Spreading a partial ply
over the element its edge crosses keeps the element's areal mass and membrane
stiffness and the plies' total volume (to 0.03 % on the test cap) with a
fraction of the elements; span ends stay stations, since a drop that falls
inside an element along the span is what spoiled the frequencies' order in a
consumer's convergence study.

**Follows.** 0028 stands; its extents gain an optional metric end and an
option to leave out their `t` lines. Which plies are staggered, by what ramp
ratio, and where a ply is ended for being too narrow stay with the caller
(decision [0001](0001-geometry-only.md)): the kernel only places what it is
given and reports widths.
