# implicit-geometry-kernel

[![tests](https://github.com/samhughes-fea/implicit-geometry-kernel/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/implicit-geometry-kernel/actions/workflows/tests.yml)
[![CodeQL](https://github.com/samhughes-fea/implicit-geometry-kernel/actions/workflows/codeql.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/implicit-geometry-kernel/actions/workflows/codeql.yml)
[![docs](https://github.com/samhughes-fea/implicit-geometry-kernel/actions/workflows/docs.yml/badge.svg?branch=main)](https://samhughes-fea.github.io/implicit-geometry-kernel/)
[![docs audit](https://github.com/samhughes-fea/implicit-geometry-kernel/actions/workflows/doc-audit.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/implicit-geometry-kernel/actions/workflows/doc-audit.yml)
[![release](https://img.shields.io/github/v/tag/samhughes-fea/implicit-geometry-kernel?label=release&sort=semver)](https://github.com/samhughes-fea/implicit-geometry-kernel/releases)
[![python](https://img.shields.io/python/required-version-toml?tomlFilePath=https://raw.githubusercontent.com/samhughes-fea/implicit-geometry-kernel/main/pyproject.toml)](pyproject.toml)
[![licence](https://img.shields.io/github/license/samhughes-fea/implicit-geometry-kernel?label=licence)](LICENSE)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

The geometry and discretisation source of truth for blades and wings: from
parameters to a verified shell mesh, with its errors and derivatives stated.

![A two-web blade concept, true-scale close-ups (root → tip)](examples/blade/09_blade_concepts/figures/2D-F-LC-10R/full_blade/closeups.png)

This kernel is the source of truth for aerofoils, planform, the layout
catalogue, gauges in metres, members, and span topology. Consuming tools read
this geometry; they must not keep a parallel aerofoil, planform, or layout
model. It ships the analysis shell mesh (linear and curved) with partition,
thickness and owning-station data on every element. It does not own
constitutive plies, stiffness, loads or solvers ([scope](SCOPE.md)).

[Docs site](https://samhughes-fea.github.io/implicit-geometry-kernel/) (manual and API reference) · [Manual](docs/README.md) · [examples](examples/README.md) · [glossary](docs/u/U9_glossary.md) · [frames](docs/u/U7_packages/frames.md#which-array) · [catalogue WX-Y-Z-NR](docs/u/U10_blade_concepts/taxonomy.md)

## Install

```bash
# a release (recommended: pin the tag)
pip install "implicit-geometry-kernel @ git+https://github.com/samhughes-fea/implicit-geometry-kernel@v0.9.14"
# with plotting and spline extras
pip install "implicit-geometry-kernel[plots] @ git+https://github.com/samhughes-fea/implicit-geometry-kernel@v0.9.14"
# development, from a clone
pip install -e ".[dev]"
# the docs site locally (manual plus API reference)
pip install -e ".[docs]"
sphinx-build -W -b html docs docs/_build/html
```

The kernel is not on PyPI yet. As a git submodule, pin a release tag, not a
branch.

<<<<<<< HEAD
## Cite

Cite the release you used: [CITATION.cff](CITATION.cff) (GitHub's "Cite this
repository"), the release's Zenodo DOI, and the manual archived on that release
([how to cite](docs/u/U0_introduction.md#how-to-cite)).

Python 3.11 or newer. NumPy and Numba are required: the signed-distance kernels
are compiled with Numba. Polygon offset and overlay need GEOS (`libgeos_c`;
=======
Python 3.11 or newer. NumPy, Numba and SciPy are required: the signed-distance
kernels are compiled with Numba, and SciPy fits the aerofoil splines and the
Delaunay and Voronoi fills. Polygon offset and overlay need GEOS (`libgeos_c`;
>>>>>>> origin/main
install `libgeos-dev` or conda-forge `geos`, or set `GEOS_LIBRARY_PATH`).
Matplotlib (`[plots]`) is used for `implicit_geometry_kernel.plotting`.

### GEOS

- Ubuntu: `sudo apt-get install libgeos-dev`.
- From PyPI: the Shapely wheel ships `libgeos_c` in `shapely.libs/`; point
  `GEOS_LIBRARY_PATH` at it. CI does this, so it needs no apt mirror.
- Conda: `conda install -c conda-forge geos`, then `pip install`.
- Any OS: set `GEOS_LIBRARY_PATH` to `geos_c.dll` (Windows) or `libgeos_c.so`
  (Linux). The kernel does not vendor a DLL.

## Quick start

`BladeGeometry` **requires** `pitch_axis` (S-frame origin; no 0.333 fallback).

```python
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

stations = [Station(0.0, 2.0, Airfoil.naca4("0024"), twist=10.0, pitch_axis=0.3),
            Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3)]
geo = BladeGeometry(stations, "2D-F-LC-0R", skin_thickness=0.003, pitch_axis=0.3,
                    spar_cap_thickness=0.008, shear_web_thickness=0.002, web_positions=(0.18, 0.48))
cut = geo.section_at(4.0)   # SectionCut at z = 4 m (calls SectionGeometry)
cut.walls                   # SectionWall solids (caps listed)
cut.shell_graph()           # conformal skin-mid loop; offset_regions() for OFFSET
```

**One station**

```python
from implicit_geometry_kernel import Airfoil
from implicit_geometry_kernel.section import (
    SectionGeometry,
    SectionOptions,
    SectionSpec,
    resolve_system_type,
)

spec = SectionSpec.from_kwargs(
    resolve_system_type("2D-F-LC-0R"),
    Airfoil.naca4("2412").to_sdf(chord=1.0, spacing="uniform"),
    skin_thickness=0.004,
    spar_cap_thickness=0.012,
    shear_web_thickness=0.005,
    twist_rad=0.0,
)
result = SectionGeometry(
    spec,
    SectionOptions(outputs=("properties", "midlines", "cell_wall_loops")),
).execute().get_results()
```

Worked examples: [examples/README.md](examples/README.md). Capability map:
[docs/README.md](docs/README.md).

Blade frame: z along the span, x along the chord from the pitch axis towards the
trailing edge, y through the thickness (suction side positive). Positive twist is nose
up. Thicknesses are geometry only: skins grow inward from the outer mould line, caps sit
inside the skin, and webs end on the skin midline.

## What it can do

Two nested entry points share one geometry engine:

- **One station** — `SectionGeometry` (`implicit_geometry_kernel.section`): one aerofoil, one layout, wall gauges, and position. `execute()` returns the three products below.
- **Span loft** — `BladeGeometry`: a list of `Station`s. `interpolate(z)` blends chord, twist, pitch axis, offset and the aerofoil. `section_at(z)` then **calls `SectionGeometry`** and wraps the result as a `SectionCut` in the blade frame. Loft oracles (`oml_polyline`, `oml_sdf`, `wall_mid_sdf`, `wall_meta`) are extra fields, not a second geometry engine.

A token `[W][X]-[Y]-[Z]-[R]` names a **blade concept** (`BladeConcept` /
`resolve_system_type`), not only a 2-D layout: W is web count, X is cap family
A–D, Y is flapwise (`F`) or chord-normal (`CN`), Z is web freeze (`LC` / `LE` /
`PA`), and R is rib count. There are **40** station cores
(`SYSTEM_TYPE_LAYOUT_KEYS`, the `*-LC-0R` goldens) and **120** enumerated public
keys (`SYSTEM_TYPE_KEYS` = 40 cores × `{LC,LE,PA}` × `0R`). Other rib counts
(`4R`, `10R`, …) resolve but are not listed in the 120. Decode:
[taxonomy](docs/u/U10_blade_concepts/taxonomy.md). Example
[09](examples/blade/09_blade_concepts/) lofts **18** of those tokens on one
made-up planform, including the `5D-F-PA-10R` cutaway below (five flapwise webs,
box cap, pitch-axis freeze, ten ribs; suction skin omitted).

![5D-F-PA-10R cutaway — suction skin omitted (webs + ribs)](examples/blade/09_blade_concepts/figures/5D-F-PA-10R/full_blade/cutaway.png)

A 2.5-D feature field (`FieldSample.meta`, `LoftedPolygonSDF`, in-plane `GeometrySolver`) tags those walls without becoming a Euclidean `F(x,y,z)` or a mesh.

## Inputs

Two **tracks** into **one** assembler (`Airfoil` + `SectionLayout` + gauges + position). Catalogue keys only construct `SectionLayout`; they are not a second layout engine.

| Track | What you pass | Becomes |
| --- | --- | --- |
| Parametric | `Airfoil` (NACA or vertices); layout as `SectionLayout` **or** a catalogue key (`"2D-F-LC-0R"` / `SYSTEM_TYPE_KEYS`); **gauges** (skin / web / cap thicknesses); **position** (twist, pitch axis, offset, chord); loft: `Station` list | `Airfoil` + `SectionLayout` + gauges + position |
| Published reference | windIO structure (`blade.windio`) | the same four objects (aerofoil stations, web/cap windows, gauges, position) |

Station callers use `Airfoil.to_sdf()` (`AirfoilSDF` is the implicit adapter). Loft keeps `Airfoil` on each `Station`.

## Outputs

Three **products**. Loft wraps them in `SectionCut`; a station returns `SectionGeometryResult`. Gates are `"properties"`, `"midlines"`, `"cell_wall_loops"` (do not treat these as use-case modes).

| Product | Gate / API | What it is |
| --- | --- | --- |
| Integrated section properties | `"properties"` → `properties_map` | Area, first and second moments of the solids. Not stiffness. |
| Mesh | `"midlines"` → `ShellMidlineStrip`; loft also `shell_graph()` / `offset_regions()` | Conformal **skin-mid** loop + laminate OFFSET tags. Caps stay on `cut.walls` as solids. Not a 3-D mesh; not `quadtree_mesh`. |
| Cell wall loops | `"cell_wall_loops"` → `CellWallLoop` | Closed cell circuits for the beam/section model. Distinct from loft `CellPolygon` interiors on `SectionCut`. |
| Failures | `InfeasibleSectionGeometry` | Cavity too thin, empty offset, last web dropped, etc. |

Loft extras (oracles, not a fourth product): `oml_polyline` / `oml_sdf` / `wall_mid_sdf` / `wall_meta`.

Names that look similar but are different layers: [glossary](docs/u/U9_glossary.md#lookalikes)
(`ShearWeb` / `WebWall`; `CellPolygon` / `CellWallLoop`; `SectionCut` /
`SectionGeometryResult`; solids on `cut.walls` versus `shell_graph` partitions).

## Layout

```
src/implicit_geometry_kernel/
├── blade/          Airfoil, Station, SkinRegion, ShearWeb; BladeGeometry (loft); SectionCut; shell_graph
├── section/        one 2-D station: 40 layouts, walls, midlines, junctions,
│                   cell-wall loops, area and second moments
├── structure/      thin-wall member assembler (span laws, four contribution kinds)
├── sdf/            2-D signed-distance modelling: primitives, CSG, offsets, Numba kernels
├── frames/         geometric coordinate frames (R, B, S, S′, C) and point transforms
├── integration/    shared quadtree mesh (area/moments, CSG occupancy); shoelace
├── contract/       the hand-off types (ShellMidlineStrip, CellWallLoop)
├── geos/           ctypes libgeos_c, WKB, kernel Polygon
├── extract/        in-plane zero loops and feature curves (not a mesh)
├── mesh/           optional `[mesh]` polygonal fill / Gmsh convenience (not advertised)
├── plotting/       Matplotlib figures (needs the [plots] extra)
└── profiling.py    optional timers (SECTION_GEOMETRY_PROFILE=1)
tests/              one folder per subpackage, plus loft and import-rule tests
examples/           blade/ section/ structure/ sdf/ frames/; demos/ is the gallery
docs/               hub README, then one folder per subpackage
```

The kernel is geometry only. Consumers: kernel barrel for loft;
`implicit_geometry_kernel.section` for one station; `contract` for mesh/beam
hand-off; `extract` as a subpackage (off the kernel `__all__`). `sdf` imports
nothing from `section` or `blade`. Matplotlib lives in `implicit_geometry_kernel.plotting`.

`section`, `sdf`, `frames`, `integration` and `contract` started as a one-time fork;
see [docs/internal/FORK.md](docs/internal/FORK.md) for where each part came from and how it was renamed.

## Tests

```bash
pytest -q
```

See [ARCHITECTURE](ARCHITECTURE.md) for how the packages fit together,
[SCOPE](SCOPE.md) for what belongs in the kernel, [AGENTS](AGENTS.md) for
the repository rules, [decision records](docs/decisions/README.md) for past
choices, [CONTRIBUTING](CONTRIBUTING.md) for every check CI runs, and
[API stability](docs/u/U5_stability.md) for what counts as public.
To cite the kernel, use [CITATION.cff](CITATION.cff) (GitHub's "Cite this
repository" button).

## Limits

- One skin thickness per section (it may vary along the span). Sandwich panels whose
  core differs from region to region need a region-based model downstream.
- Web positions are authored LC fractions, LE offsets from the root chord, or PA
  blade-\(x\) (uniform root interiors; extra webs continue that lattice). A web
  that no longer intercepts a station is omitted; the cut lists the drop.

## Licence

MIT. See [LICENSE](LICENSE).
