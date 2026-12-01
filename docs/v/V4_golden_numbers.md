# V4 · Golden numbers

## 1. Purpose

[V1](V1_analytic_checks.md) to [V3](V3_mesh_convergence.md) check results against
what they should be. The golden numbers check results against what they were: a
recorded fingerprint of the kernel's geometry that every pull request must
reproduce. They catch a change that moves geometry without anyone meaning it to,
including one too small for an analytic tolerance to see. This document says what
they pin, how closely, and when they may move.

## 2. What is pinned

`python scripts/snapshots.py` computes three files under
[tests/golden/](../../tests/golden/) and compares them with the committed copies;
`tests/test_snapshots.py` runs the same comparison in the `pytest` job.

| File | Cases | What each case records |
|---|---|---|
| `sections.json` | 120: each of the 40 catalogue layouts on a NACA 2412, 1 m chord, at 0°, 15° and 35° twist; skin 4 mm, caps 12 mm, webs 5 mm | Area, centroid and second moments of every wall; a fingerprint of every mid-line strip and every cell loop |
| `blade.json` | 5 cuts, $z$ = 0, 0.5, 2, 4.5, 6 m, of a three-station 2D-F blade (NACA 0024 to 2418 to 2412, chord 1 m to 0.5 m, twist 12° to −2°) | Fingerprints of the outer mould line, every wall and every cell |
| `api.json` | 79 public names: the top-level `__all__`, `contract` and `structure` | Kind, call signature and, for classes, the public members and their signatures |

A fingerprint of a polyline is its point count, first and last points, the sums of
its coordinates and of their squares, and its length. It changes if any point
moves, is added or is removed, or if the order changes.

## 3. Tolerance

Numbers are compared with `math.isclose(rel_tol=1e-9, abs_tol=1e-12)`. Floating-point
results differ slightly between platforms and between versions of NumPy and GEOS;
these bounds absorb that and nothing larger. Strings, counts and labels must match
exactly. In `api.json` a new name is allowed; a removed name or a changed
signature fails, and needs a deprecation first
([API stability](../conventions/api/STABILITY.md)).

The shell mesh is not in the golden files: it is pinned by its invariants and
quality ([V3](V3_mesh_convergence.md)), which tolerate a node moving along the
mid-surface but not off it.

## 4. When they move

A pull request that changes geometry on purpose runs
`python scripts/snapshots.py --update`, carries the `golden-change` label, and says
in the changelog what moved and why (AGENTS.md, rules 7 and 17). Every other pull
request leaves them unchanged. The changelog records each move:

| Version | Change | What moved |
|---|---|---|
| 0.7.0 | Shapely replaced by the kernel's own GEOS binding | Section goldens follow the kernel's WKB polygons; the previous file was slightly off |
| 0.9.1 | Loft morph blends the parent surfaces directly | Blade cuts at interior stations only: two thirds by under $10^{-4}$ relative, the largest by 0.5 % (a web end, 0.27 mm) |
| 0.9.3 | A station aerofoil passes through its given points (BG-042) | At most $4\times10^{-8}$ (sections), $4\times10^{-7}$ (blade) |

Many larger changes left them unchanged, and the changelog says so each time: the
assembly restructure, the stacked caps, PCHIP span laws (the golden blade's chord
is too sparse for PCHIP, so `auto` keeps it linear), the partition mesher as
default, sub-partitions, the defect fixes of #118, #122 and #124.

## 5. What they do not cover

- **Correctness.** A golden number that was wrong when recorded stays wrong. The
  analytic checks of V1 are what say a number is right.
- **Paths not exercised.** Only `SectionGeometry` on the catalogue and one loft are
  pinned. Spanwise members, windIO input, sub-partitions and the mesh are covered
  by tests and by V3 and [V5](V5_reference_blades.md), not by golden numbers.
- **Default switches.** A change of default that the golden cases do not reach
  (for example `span_interp="auto"` on a blade whose stations are too sparse for
  PCHIP) leaves them unchanged while changing results for other inputs.
