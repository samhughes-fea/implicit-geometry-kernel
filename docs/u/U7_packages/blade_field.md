# Blade field and section probe

↑ [docs](../../README.md) · [src](../../../src/implicit_geometry_kernel/blade/README.md) ·
[tests](../../../tests/blade/README.md) · theory [R11](../../r/R11_blade_field.md),
[R12](../../r/R12_frames_rates.md), [R13](../../r/R13_sensitivities.md) · contract
[U8](../U8_data_contract.md#the-section-jet)

`BladeField` is the blade as one three-dimensional description between stations
([decision 0041](../../decisions/0041-a-section-is-a-probe-of-one-blade-field.md)):
every run of the shell graph (a skin partition, a web or a stringer) is a surface through the
builder's own run at each station, and stations are added until the field is within
`Tolerances.fidelity` of the builder everywhere between them. `probe` reads a
section of it, a `SectionJet`, at arc length $s$ along the reference axis. Section
models read the jet; the shell mesh reads the same blade.

**Import:** `from implicit_geometry_kernel.blade import BladeField, probe`

## Contents

1. [Build a field](#build-a-field)
2. [Probe a section](#probe-a-section)
3. [What a jet gives](#what-a-jet-gives)
4. [Points in space: locate, distance, ply reference](#points-in-space-locate-distance-ply-reference)
5. [Design derivatives and covariance](#design-derivatives-and-covariance)
6. [Accuracy and cost](#accuracy-and-cost)
7. [See also](#see-also)

---

## Build a field

```python
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe

stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
            Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.012,
                    shear_web_thickness=0.006, pitch_axis=0.3, trailing_edge="pinch")
field = BladeField(geo)          # refines to Tolerances.fidelity (1 mm)
field.report.max_gap             # largest measured midpoint gap, m
field.report.stations            # defining stations plus the ones it added
field.events()                   # topology events: where runs start or stop
```

| Argument | Default | Meaning |
|---|---|---|
| `zs` | the blade's defining stations | Stations to start from |
| `tolerances` | `DEFAULT_TOLERANCES` | `fidelity` is the gap allowed on every structural line at mid-bay; `gap` the width an event is bracketed to |
| `refine` | `True` | With `False` the field keeps `zs` and only measures the gaps |
| `max_stations` | 257 | Refinement stops here; `report.cap_hit` says so |
| `samples` | 65 | Points per run used to measure a gap |

`probe(geo, s)` builds a field with the defaults when given a blade, so build the
field once and probe it many times.

## Probe a section

```python
jet = probe(field, 1.37)                    # the plane of constant z = z(s)
jet_n = probe(field, 1.37, plane="normal")  # the plane normal to the reference axis
jet.placement.frame, jet.placement.kappa    # frame D (rows in xyz), Darboux vector in D
jet.provenance.gap_bound_m                  # 0 at a station on the z plane
```

$s$ is arc length along the reference axis from the root (decision 0044); on a
straight axis it equals $z$ less the root's. Use `plane="normal"` on a prebent or
swept blade: its coordinates are along the plane's rotation-minimising basis from
the axis point, so bending of the axis does not show up as section motion. On a
straight axis the two planes give the same section.

## What a jet gives

| Call | Gives |
|---|---|
| `jet.mid_surface()` | The walls as one graph of mid-surface segments, every vertex on the field |
| `jet.runs[name]` | One run: points, `t`, arc length `a`, unit tangent, signed curvature |
| `jet.cells` | Closed cell loops and their areas |
| `jet.integrals()` | Thin-wall area, centroid and second moments, each layer at its own depth (R11.12); `eccentric=False` for the sums on the mid-surface |
| `jet.regions()` | Exact solid regions by partition with their area, centroid and second moments (R11.13) |
| `jet.point_record(host, t, extents)` | Points of a run with the laminate normal, the through-thickness metric $1 - n\kappa$ and, with extents, each point's layer intervals (R11.14) |
| `jet.layer_assignment(extents)` | Each mid-surface segment's layers and thicknesses (decision 0036), and the fibre angle of each layer whose extent has a fibre rule (`layer_angles`, decision 0051) |
| `jet.layer_share_rates(extents)` | How fast each segment's layer shares change with each layer edge, per metre (R9.47) |
| `jet.rates()` | Span rates of every run point: normal, tangential and shape parts, end velocities, gauge rates, and the placement's screw (R11.16, R12) |
| `jet.topology` | The runs at $s$, the nearest events, whether $s$ is inside an event's bracket |

Every array's shape, units, frame and sign is in [U8](../U8_data_contract.md#the-section-jet).
Read rates by their normal part and the end velocities: the tangential part only
says how the run parameter $t$ slides.

## Points in space: locate, distance, ply reference

```python
where = field.locate(points)                 # run, t, z, s, foot, signed n for each 3D point
d = field.wall_distance(points)              # |n| - g/2: negative inside a wall
E = field.reference_frame(run, t, z)         # (n, 3, 3) rows e1, e2, e3 (decision 0046)
f = field.fibre_direction(run, t, z, angle)  # cos(angle) e1 + sin(angle) e2; angle is required
```

`locate` is the field's inverse map (R11.18): Gauss–Newton from the nearest sample of
each candidate run, nearest foot wins. The ply-angle reference $\mathbf{e}_1$ is the
axis tangent projected on the surface, the same as the mesh's laminate frame E; the
kernel never chooses an angle.

## Design derivatives and covariance

```python
d = field.derivative("chord[1]")                       # names: blade.available_parameters(geo)
d.normal_velocity(run, t, z)                           # V_n: the geometric part (R13.3)
d.jet(1.3)["area"]                                     # derivative of the jet's area
dr = field.derivative("chord[1]", step=0.05, richardson=True)
dr.jet(1.3)["error"]["area"]                           # its error estimate (R13.7)
field.jet_covariance(1.3, ["chord[1]", "skin_thickness"], [1e-4, 4e-8])
```

Derivatives are central differences of the blade rebuilt at $p \pm h$ and cut at the
field's own stations, so the topology is frozen; a step that changes it is refused.
With `richardson=True` the blades at $p \pm 2h$ are cut too and every value carries
an error estimate. Read a point's derivative by its normal part (`normal_velocity`),
and a jet integral's together with its error: at the default step the integrals'
derivatives can be noise dominated (R13, Section 3.6).

## Accuracy and cost

| Quantity | Accuracy | Where |
|---|---|---|
| Field at a station | The builder, vertex for vertex | R11.1 |
| Field between stations | Measured midpoint gap ≤ `fidelity` (not a proven bound) | R11.4, `report.bay_gaps` |
| Normal-plane points | To the coincidence tolerance of the plane solve | R11.9 |
| Thin-wall integrals | $O((t/c)^2)$ against the exact regions | R11.12 |
| Normal-plane regions | Exact for a blade swept along its axis | R11.13 |
| Design derivatives | $O(h^2)$, or $O(h^4)$ with Richardson, plus a noise term | R13.4 to R13.7 |

The field on the two-station test blade above takes five builder cuts and under a
second; each derivative cuts the field's stations twice more (four times with
Richardson).

## See also

- Theory: [R11](../../r/R11_blade_field.md), [R12](../../r/R12_frames_rates.md),
  [R13](../../r/R13_sensitivities.md)
- Contracts: [U8](../U8_data_contract.md)
- The loft and its cuts: [blade](blade.md)
- Decisions [0041](../../decisions/0041-a-section-is-a-probe-of-one-blade-field.md) to
  [0046](../../decisions/0046-ply-angle-reference-field.md)
