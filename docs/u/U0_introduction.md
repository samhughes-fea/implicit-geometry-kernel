# U0 · Introduction

## What the kernel is

implicit-geometry-kernel computes the geometry of blade and wing cross-sections
and of the span lofts built from them. From aerofoils, a planform and a structural
layout it produces:

- **Sections**: the skin, spar caps, shear webs and cores of one station, as
  signed distance fields and polygons, with their mid-lines, cells and geometric
  properties (area, centroid, second moments).
- **A loft**: the blade between stations, with spanwise members (webs that start
  and stop, ribs, stringers, ply drops, the tip closure) and a section at any span.
- **A shell mesh**: one conforming mesh of the skin, web and stringer mid-surfaces
  in quads, with rib and tip-closure faces in triangles, each element carrying its
  partition, thickness and cap eccentricity.

Everything is geometry: lengths in metres, angles in degrees or radians. The
mathematics is derived in the [R manual](../r/index.md) and checked in the
[V manual](../v/index.md).

## What it does not do

The kernel owns no materials, plies, laminate or section stiffness, loads, solvers
or solver input decks, and drives no external mesher
([scope](U0_introduction/scope.md), [decision 0001](../decisions/0001-geometry-only.md)).
Those belong to packages built on it:

| Package | Adds |
|---|---|
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | Materials and laminates |
| [shell-fem](https://github.com/samhughes-fea/shell-fem) | Shell finite elements on the kernel's mesh |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | Section stiffness |
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | Beam solver |

Imports point down that list only; the kernel imports none of them.

## Who it is for

- **Callers** who need blade geometry: read [U2](U2_tutorial.md) and the how-to
  guides of U3, then look names up in U4.
- **Developers of a package built on it**: also read the
  [data contract](U8_data_contract.md) and [API stability](U5_stability.md).
- **Contributors**: the [D manual](../d/index.md).

## How to cite

The repository carries a [CITATION.cff](../../CITATION.cff); GitHub's "Cite this
repository" button formats it. Cite the release you used, for example:

> Hughes, S. *implicit-geometry-kernel: signed-distance geometry for blade and
> wing sections*, version 0.9.14, 2026.
> <https://github.com/samhughes-fea/implicit-geometry-kernel>

Cite R and V documents by key and equations by number, for example "[R9],
(R9.4)", with the version.

For a thesis or paper, three things make the citation reproducible:

- **The release's DOI.** Each release is archived on Zenodo, which gives it a DOI
  of its own, and one concept DOI covers every version. Cite the version DOI of
  the release you ran; the project's Zenodo page lists them all.
- **The manual of that release.** The site on GitHub Pages follows `main`. Every
  release carries its own built manual, `implicit-geometry-kernel-docs-v0.9.N.zip`,
  on its [GitHub release](https://github.com/samhughes-fea/implicit-geometry-kernel/releases);
  cite that copy, which never changes.
- **The dependency set.** Install with the release's constraints file and record
  the GEOS version ([U1](U1_installation.md)).

## Licence

MIT ([LICENSE](../../LICENSE)).
