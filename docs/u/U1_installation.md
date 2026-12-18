# U1 · Installation

## Requirements

| Requirement | Version | Why |
|---|---|---|
| Python | 3.11, 3.12 or 3.13 (all three in CI) | |
| NumPy | 1.22 or newer | Arrays |
| Numba | 0.59 or newer | The signed-distance kernels are compiled |
| SciPy | 1.8 or newer | Aerofoil splines, Delaunay and Voronoi fills (required since 0.9.15, BG-102) |
| GEOS (`libgeos_c`) | a system library, not a Python package | Polygon offset and overlay ([R6](../r/R6_midsurfaces_cells.md)) |

## Install a release

The kernel is not on PyPI. Install a release tag from GitHub and pin it:

```bash
pip install "implicit-geometry-kernel @ git+https://github.com/samhughes-fea/implicit-geometry-kernel@v0.9.15"
```

A package that depends on the kernel pins the same way in its `pyproject.toml`.
As a git submodule, pin a tag, not a branch. Releases stay on 0.9.x
([decision 0008](../decisions/0008-versioning.md)); every 0.9.x release keeps the
public API or deprecates for one release first ([U5](U5_stability.md)).

## Reproduce a release exactly

The version ranges above are wide so the kernel installs beside other packages.
To reproduce a result, install with the constraints file of its release: the exact
set its CI tested, and the Shapely wheel CI took GEOS from. The file's header records
that GEOS version ([D4](../d/D4_releases.md)).

```bash
pip install -c https://raw.githubusercontent.com/samhughes-fea/implicit-geometry-kernel/v0.9.15/requirements/releases/0.9.15.txt \
    "implicit-geometry-kernel @ git+https://github.com/samhughes-fea/implicit-geometry-kernel@v0.9.15"
python -c "from implicit_geometry_kernel.geos.lib import geos_version; print(geos_version())"
```

Overlay and offset results can differ in the last digits between GEOS builds
([V4](../v/V4_golden_numbers.md)), so record the GEOS version with any result you publish.

## Optional extras

| Extra | Adds | Needed for |
|---|---|---|
| `splines` | nothing since 0.9.15 | SciPy is now a runtime dependency (BG-102); the name stays so older install lines work |
| `plots` | Matplotlib | `implicit_geometry_kernel.plotting` and the examples' figures |
| `contours` | contourpy | Contour extraction helpers |
| `reference` | PyYAML | Reading windIO files (examples 08, 15, 22) |
| `cad` | CadQuery | `blade.cad`, STEP export of the mid-surface patches |
| `mesh` | Gmsh | `mesh.gmsh`, a wrapper for benchmarking the kernel's mesh against Gmsh ([decision 0019](../decisions/0019-gmsh-benchmark-wrapper.md)); the kernel's own mesh needs nothing |
| `docs` | Sphinx and extensions | Building this site |
| `dev` | SciPy, Matplotlib, pytest, Hypothesis, ruff, mypy, … | Contributing |

```bash
pip install "implicit-geometry-kernel[plots] @ git+https://github.com/samhughes-fea/implicit-geometry-kernel@v0.9.15"
```

## GEOS

The kernel binds `libgeos_c` directly through ctypes; it does not use Shapely and
ships no library. It looks for the library on the system path, or at
`GEOS_LIBRARY_PATH`:

| Platform | Install |
|---|---|
| Ubuntu, Debian | `sudo apt-get install libgeos-dev` |
| macOS | `brew install geos` |
| Conda (any OS) | `conda install -c conda-forge geos` |
| Any OS, from PyPI | `pip install shapely`, then point `GEOS_LIBRARY_PATH` at the `libgeos_c` file in `shapely.libs/` (this is what CI does) |
| Windows | set `GEOS_LIBRARY_PATH` to `geos_c.dll` |

The last PyPI route, as CI runs it:

```bash
pip install "shapely==2.2.0"
export GEOS_LIBRARY_PATH=$(python -c "import glob, os, shapely; d = os.path.join(os.path.dirname(shapely.__file__), os.pardir, 'shapely.libs'); print(os.path.abspath(sorted(glob.glob(os.path.join(d, 'libgeos_c*')))[0]))")
```

## Check the install

```bash
python -c "import implicit_geometry_kernel as k; print(k.__version__)"
python examples/blade/01_loft_and_cut/loft_and_cut.py   # from a clone
```

The first call that uses a signed-distance kernel compiles it with Numba and
caches it on disk, so only the first process pays the few seconds; set
`NUMBA_CACHE_DIR` where the install is read-only or in CI
([U6](U6_limitations_performance.md)).

## Published blades

Examples and tests that use published blades read the blade files from a private
data checkout outside version control: set `PRIVATE_DATA_DIR`, or place it in a git-ignored
`private_data/` folder. Without it those examples print a notice and exit, and
those tests skip ([decision 0010](../decisions/0010-no-private-data.md)).

## From a clone

```bash
git clone https://github.com/samhughes-fea/implicit-geometry-kernel
cd implicit-geometry-kernel
pip install -e ".[dev]"
```

Then the checks of [D3](../d/index.md) apply.
