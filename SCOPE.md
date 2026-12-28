# Scope

**Type: tool** ([repository types](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/repo-types.md)),
layer 1 of the suite: it imports no other tool.

## What the kernel is

The geometry and discretisation source of truth for blades and wings: from
parameters to verified shell and solid meshes, with their errors and derivatives
stated. It owns the **geometry** of blade and wing sections and their span lofts, and
the analysis shell and solid meshes built on them. Downstream tools read this geometry and must
not keep a parallel aerofoil, planform or layout model.

It is not a general CAD kernel, not a general signed-distance library (`sdf/`
stays self-contained so it could become one, [decision 0002](docs/decisions/0002-sdf-self-contained.md)),
and not a design tool that chooses shapes.

## What it owns

- Aerofoils: coordinates, NACA and CST families, flatbacks, root blends.
- Planform: stations, chord, twist, pitch axis, offsets, span laws.
- The layout catalogue (`WX-Y-Z-NR`) and parametric layouts: skins, spar caps,
  shear webs, cores and inserts, with gauges in metres.
- Spanwise members: webs, ribs, stringers, bulkheads, the tip closure.
- Section cuts, the shell graph (mid-surface runs and their partitions), section
  geometric properties.
- The conforming analysis shell mesh: quads on skin and webs, triangles on ribs
  and the tip closure, with partition and thickness data on each element.
- The conforming solid mesh ([decision 0049](docs/decisions/0049-kernel-ships-the-solid-mesh.md)):
  the section-plane mesh of a section, on the regions that tile it with every layer
  interface a mesh line, and the layered blade solid swept between the shell mesh's
  stations; keys, wall and fibre reference frames per element, node parameters, and
  the nodes' layer-thickness velocities and span rates.
- Where each ply lies, in metres: the named layer extents a ply book hands in
  (span window, arc window, thickness, stack position) placed on sections and the
  mesh, reported as the ordered layer keys and thicknesses of every element and
  wall ([decision 0028](docs/decisions/0028-layer-extents.md)). The names are
  opaque keys.
- Signed distance fields and CSG (`sdf/`), coordinate frames, integration, and
  readers that turn published formats (windIO, CSV, Selig) into geometry.

## What it never owns

- Materials, ply definitions, the choice of angles, drop design rules, laminate
  stiffness (ABD), section stiffness: a layer is a key and a thickness here. A fibre
  rule a ply book hands with a layer extent is geometry the kernel evaluates into an
  angle per element and wall segment about E's `e1` ([decision 0051](docs/decisions/0051-fibre-rules-are-geometry.md));
  which angle a ply takes is never the kernel's choice.
- Loads, solvers, element formulations, PCOMP cards or solver input decks.
- A production mesh from any mesher but its own shell and solid meshers. Gmsh
  appears only as the optional `[mesh]` benchmark wrapper `mesh.gmsh`, which meshes
  the same blade so the native meshers can be measured against it
  ([decision 0019](docs/decisions/0019-gmsh-benchmark-wrapper.md),
  [decision 0032](docs/decisions/0032-solid-geometry-for-benchmarks.md), amended by
  [0049](docs/decisions/0049-kernel-ships-the-solid-mesh.md)).
- Data for specific confidential blades.

## Where it sits

Imports point down only. The kernel is in layer 1 and imports no other tool.
Every tool that needs blade geometry takes it from here, and none keeps a copy.
An arrow means "imports".

```
plybook (layer 3)                    ply book        -> kernel, laminate-constitutive-model
shell-fem (layer 4)                  shell FE        -> kernel, laminate-constitutive-model
anisotropic-section-model (layer 5)  sections        -> laminate-constitutive-model; reads
                                                        kernel cuts by duck typing, no import
1d-fem (layer 6)                     beams           -> kernel (optional), section model,
                                                        laminate-constitutive-model
laminate-constitutive-model (2)      materials       -> nothing
bem (layer 1)                        aerodynamics    -> nothing: takes aerofoil coordinates
                                                        as input, in the kernel's frames
```

The layers are set in the suite's shared standard
([repository-guidelines `repos.yml`](https://github.com/samhughes-fea/repository-guidelines/blob/main/repos.yml)).

## Boundary rules

- **Keys, not stacks.** The kernel names what an element is (its partition,
  sub-partition and the station that owns it, `ShellMesh.owner_z`); consumers own
  what it is made of.
- **Derivatives cross the boundary as geometry.** Node Jacobians, Hadamard
  derivatives, frame derivatives and tolerance covariances of geometric
  quantities are kernel products; stiffness sensitivities are the consumer's chain
  rule on top.
- **Public names only.** A consumer that needs a name outside the public
  `__all__` lists has found a kernel gap: promote the name or add it to the gaps
  table.

## Deciding whether something belongs here

Ask in order:

1. Is it a property of shape, position or topology, measurable in metres or
   radians without knowing a material? If no, it goes downstream.
2. Would two different downstream tools both need it, and compute it the same
   way? If yes, it belongs here, so they share one answer.
3. Is a downstream adapter computing, converting or refusing geometry on top of
   the kernel today? Then it is a kernel gap; add it to the adapter gaps table in
   [the plan doc](docs/internal/REFACTOR_PLAN.md).
4. Does it make `src/` aware of one particular consumer? Then find the generic
   form or leave it downstream.

Data a consumer applies to geometry (for example a cap eccentricity used in a
constitutive law) is produced here as geometry and applied downstream.

## Related work

**BladeSDF** ([arXiv:2601.13445](https://arxiv.org/abs/2601.13445), January 2026) is a
generative deep-learning framework for turbine blade geometry built on signed distance
functions. By its abstract it learns a continuous signed-distance representation of
outer blade shapes and maps engineering descriptors to latent codes. The abstract
describes outer geometry only, with no mention of internal structure, layups or shell
meshes. This kernel differs in kind: it is a parametric, non-learned, geometry-only
kernel for composite rotor-blade sections and lofts, with an explicit structural layout
catalogue (skins, caps, webs, ribs), and it hands section properties, a conforming shell
mesh and cell-wall loops to downstream tools. Both use signed distance functions as the
underlying representation.
