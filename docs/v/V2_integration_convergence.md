# V2 · Integration convergence

## 1. Purpose

[R7](../r/R7_section_properties.md) derives two ways to integrate the properties of
a wall solid: the shoelace rule on its polygon, exact for that polygon, and
quadrature on an adaptive quadtree of its field, whose error falls as the square of
the smallest leaf $h$ (R7.13). [V1](V1_analytic_checks.md) checks both on circles,
rectangles and triangles. This document checks that the two agree, and that the
quadtree converges at the derived order, on the walls of a real section, and states
the leaf size and probe setting at which the agreement holds.

## 2. Cases

| Case | Geometry | Reference | Example |
|---|---|---|---|
| A | Disk, $R = 0.3$ | $\pi R^2$, $\pi R^4/4$ | [integration 01](../../examples/integration/01_quadtree_vs_shoelace/README.md), [integration 02](../../examples/integration/02_property_quadrature/README.md), check 7 |
| B | `2D-F-LC-0R` on a NACA 2418, 2 m chord, skin 8 mm, caps 30 mm, webs 15 mm, no twist: nine walls (two skins, two caps, two webs, three cores) | hybrid backend (shoelace on each wall polygon, R7.14) | [integration 03](../../examples/integration/03_section_convergence/README.md) |

Case B's reference is exact for the wall polygons, whose own error is the
polygonisation (R7.8) of the aerofoil and of the offset joins. The quadtree
integrates the walls' fields, whose zero sets are those polygons' boundaries, so the
difference between the two is the quadtree's error (R7.13).

## 3. Results

### 3.1 The disk

The shoelace on an inscribed $N$-gon and the quadtree both converge to $\pi R^2$ at
second order:

| Method | Resolution | Relative area error |
|---|---|---|
| Shoelace | $N$ = 16, 32, 64, 128 | $2.55\times10^{-2}$, $6.41\times10^{-3}$, $1.61\times10^{-3}$, $4.02\times10^{-4}$ |
| Quadtree | $h$ = 0.08, 0.04, 0.02 m | $5.62\times10^{-3}$, $1.47\times10^{-3}$, $3.59\times10^{-4}$ |
| Quadtree | $h$ = 0.02 to 0.0025 m | slope 2.02 for area and $I_{xx}$ |

On the $N$-gon the deficit falls by 16.00 for each fourfold increase of $N$ (R7.8).

### 3.2 A 2D-F section

Worst relative error over the nine walls, quadtree against hybrid, with full
probes and the default refine band ($0.012c$):

| Leaf $h$ (mm) | Area | $I_{xx}$ | Time (s) |
|---|---|---|---|
| 8 | $6.6\times10^{-2}$ | $7.7\times10^{-2}$ | 0.2 |
| 4 | $1.9\times10^{-3}$ | $5.6\times10^{-3}$ | 0.6 |
| 2 | $5.7\times10^{-4}$ | $1.7\times10^{-3}$ | 1.4 |
| 1 | $1.8\times10^{-4}$ | $5.3\times10^{-4}$ | 3.7 |
| 0.5 | $3.5\times10^{-5}$ | $1.0\times10^{-4}$ | 8.1 |

Observed order over the three finest leaves:

| Walls | Area | $I_{xx}$ |
|---|---|---|
| Skins | 1.96 | 1.98 |
| Caps | 2.38 | 1.82 |
| Webs | 2.02 | 2.02 |
| Cores | 2.08 | 2.12 |

At $h = 8$ mm the leaf equals the skin thickness and the skins are resolved by
only one or two leaves across; the error there is not yet in the asymptotic range.
From 4 mm down every wall converges at second order, as (R7.13) predicts. Times are
for one section on one core and roughly double with each halving of $h$, with
the number of cut leaves.

```{figure} ../../examples/integration/03_section_convergence/figures/section_convergence.png
:alt: Left and centre, worst relative error of area and second moment against leaf size for skins, caps, webs and cores, with a slope-two line; right, skin area error with corner-only probes stalling while full probes converge
:width: 100%

**Figure V2.1.** Left and centre: quadtree against shoelace on the walls of a 2D-F
section as the smallest leaf falls. Right: the skin's area error with a refine band
of $4h$, corner-only against full probes. Drawn by
`examples/integration/03_section_convergence/section_convergence.py`.
```

### 3.3 The default leaf

The default quadtree spec (`quadtree_spec_for_airfoil`) asks for a leaf of
$0.0015c$, 3 mm here; leaves are the root cell halved, so the realised leaf is the
first halving at or below that. Against the hybrid backend:

| Quantity | Worst relative error | Asserted |
|---|---|---|
| Area | $1.9\times10^{-3}$ | $2.5\times10^{-3}$ |
| $I_{xx}$, $I_{yy}$ | $5.6\times10^{-3}$ | $10^{-2}$ |

R7, Section 3.9, quotes "about $10^{-3}$ in area" for the default; the worst wall,
a shear web, is $1.9\times10^{-3}$. The hybrid backend is the default for wall
solids, so this is the error only of regions integrated on the quadtree: the
leading- and trailing-edge inserts (R7.14).

### 3.4 Probes and the refine band

Refinement by (R7.12) relies on sign changes between probes when a cell is larger
than $4b_{\max}$ (R7, Limit 3). With a refine band of $4h$ and the corner probes of
`refine_probes="minimal"`, the skin's area error stops falling once $4h$ is no wider
than the 8 mm skin:

| Leaf $h$ (mm) | Corner probes | Full probes |
|---|---|---|
| 4 | $1.1\times10^{-3}$ | $1.1\times10^{-3}$ |
| 2 | $3.0\times10^{-3}$ | $2.5\times10^{-4}$ |
| 1 | $3.1\times10^{-3}$ | $6.3\times10^{-5}$ |

The default band, $0.012c$ (24 mm here, three skins), stays clear of this. A caller
who narrows `refine_band` below the thickest wall should also pass
`refine_probes="full"`.

### 3.5 The green backend against the polygon

Case B again, now with the aerofoil sampled at 161, 321 and 641 points per side, and
the reference the hybrid backend at 4001 points. Worst relative error over the nine
walls (R7, Section 3.12):

| Points per side | Area, green | Area, hybrid | $I_{xx}$, green | $I_{xx}$, hybrid | $I_{yy}$, green | $I_{yy}$, hybrid |
|---|---|---|---|---|---|---|
| 161 | $2.1\times10^{-4}$ | $8.3\times10^{-4}$ | $1.2\times10^{-3}$ | $1.3\times10^{-3}$ | $6.6\times10^{-4}$ | $2.9\times10^{-3}$ |
| 321 | $5.7\times10^{-5}$ | $2.9\times10^{-4}$ | $2.4\times10^{-4}$ | $3.6\times10^{-4}$ | $1.9\times10^{-4}$ | $1.0\times10^{-3}$ |
| 641 | $2.1\times10^{-5}$ | $9.7\times10^{-5}$ | $8.3\times10^{-5}$ | $1.0\times10^{-4}$ | $7.1\times10^{-5}$ | $3.6\times10^{-4}$ |

The worst label is a skin at every size: its leading edge, sampled uniformly in
$x$, is under-resolved for the spline and the polygon alike. On the cores the green
error at 161 points is $2.3\times10^{-6}$ in area against $8.3\times10^{-4}$. Over the
2D-CN, 2C-CN and twisted 2D-F layouts at 161 points, summed over every wall and
second moment, the green error is under half the hybrid's
(`tests/section/test_green_backend.py`).

## 4. Conclusions

1. The quadtree converges to the shoelace values on every wall of a real section at
   second order, as (R7.13) predicts.
2. At the default leaf the two agree to $2\times10^{-3}$ in area and
   $6\times10^{-3}$ in second moment.
3. R7, Limit 3 is real and measurable: a refine band no wider than a wall, with
   corner-only probes, stalls at about $3\times10^{-3}$.
4. The green backend is 2 to 5 times closer than the polygon to the dense reference
   at the same sampling, at 3 to 6 times the time; the uniform-$x$ leading edge
   limits it on the skins.

## 5. Checks in CI

| Check | Asserted | Where |
|---|---|---|
| Observed order on every wall group | between 1.5 and 3 | integration 03, check 1 |
| Worst error at $h = 0.5$ mm | below $2\times10^{-4}$ | integration 03, check 1 |
| Default spec against hybrid | area $2.5\times10^{-3}$, moments $10^{-2}$ | integration 03, check 2 |
| Corner probes stall, full probes converge | above $10^{-3}$; below $10^{-4}$ | integration 03, check 3 |
| Disk, $h^2$ | slope above 1.8 | integration 02, check 7 |
| Green against a 4001-point reference | worst area and $I_{yy}$ under half the hybrid's, $I_{xx}$ below it; area below $4\times10^{-4}$ (161) and $10^{-4}$ (321) | `tests/section/test_green_backend.py` |
