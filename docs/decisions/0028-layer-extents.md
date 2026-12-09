# 0028. Layer extents: named layers that stack on bands; amends 0016

*Decided by the maintainer on 2026-12-04.*

**Decision.** Where each ply of a blade lies is kernel geometry. A caller hands
the kernel named layer extents (`structure.LayerExtent`: host partition, `t`
window, span window, thickness, stack position, layer key). Unlike the bands of
[0016](0016-property-only-sub-partitions.md), extents on one host may overlap:
where several cover a point they stack, innermost first by position. The
partition mesher puts a mesh line on every extent edge and a station at every
span end (`drop_stations`), and `mesh.apply_layer_extents` gives each covered
element its ordered layer keys and thicknesses. Which ply or material a key
names, and the drop and stagger rules that decided the extents, stay with the
caller (decision [0001](0001-geometry-only.md)).

**Why.** The ply book was being split between a consumer's own geometry and its
laminates. Placing a band on a section is geometry the kernel already does for
sub-partitions; keeping ply placement here avoids a second geometry model, and
reporting keys, not stacks, keeps the kernel free of materials.

**Follows.** 0016 stands for non-overlapping property bands and is amended:
layer extents are a second kind of band that may overlap and stack. The extents
that cover an element are its whole laminate, so a layer that runs on through a
cap is given on the cap host too. Eccentricity is unchanged by extents. Next:
section walls carrying their extents' layers, and the windIO reader placing the
arc and thickness half of each layer as an extent under the layer's name.

*Amended by [0031](0031-metric-layer-edges-and-partial-layers.md): metric edges, host widths and layers carried in part.*
