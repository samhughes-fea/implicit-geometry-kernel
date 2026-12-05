# 0029. Curvature contract for shell elements: signed against the element normal, principal frame in 3D

*Proposed for the maintainer's review on 2026-12-05 (plan G31, consumer plan K3).*

**Decision.** `mesh.shell.fields.element_curvature` and `node_curvature` give
every consumer one stated curvature contract:

- `k1 <= k2` (1/m) are positive where the surface bends towards the reported
  unit `normal`.
- `orient="patch"` (the default, unchanged) reports the patch normal
  $\mathbf{x}_t \times \mathbf{x}_z$ ([0017](0017-analytic-surface-derivatives.md));
  `orient="mesh"` turns it, point by point, to agree with the element's own
  normal (`element_normals`, the node order of the mesh), the sense a shell
  element's local frame uses. Where it turns, the curvatures change sign and
  swap places so `k1 <= k2` still holds, and `d1` stays the direction of `k1`.
- `d1` is the first principal direction as a 3D unit vector in the blade frame,
  pointing along increasing `t` (so `theta`, its angle from the partition's `t`
  direction about `normal`, lies in $(-\pi/2, \pi/2]$); `d2 = normal x d1`.
  Where the point is `FLAT` or `UMBILIC`, `d1` is the unit $\mathbf{x}_t$ and
  `theta` is 0.
- `b = k1 d1 d1^T + k2 d2 d2^T` is the curvature tensor in the blade frame
  (3 x 3, symmetric, `b n = 0`), so a consumer gets its in-plane components in
  any local frame as `R^T b R` without handling directions or signs.
- Ribs and the tip closure lie in a plane of constant z: exact zeros, `FLAT`,
  normal `+z` (`orient="patch"`) or the element normal (`orient="mesh"`).

**Why.** A shallow-shell (Marguerre) element adds the curvature tensor to its
membrane strain, so a wrong sign or a principal direction left as an angle on
the partition's own parametrisation silently changes the structure. The patch
normal points against the element normals on the skin and webs of the test
blades, so the old output had the opposite sign to the one an element needs.
The kernel owns the surface, so it states the sign and hands over the tensor
(rule 19: fix the kernel, not the consumer).

**Follows.** The change is additive: the default `orient` and the values of
`k1`, `k2` and `kind` are unchanged; `theta` names the same line but is now
always in $(-\pi/2, \pi/2]$. Accuracy is the patch's: the section spline gives
the chordwise curvature to about 0.1 % inside a run, a run's last element or
two can be off by a few per cent where the section put a vertex on a chord (a
cap edge, a web foot; `blade.patch`), and the spanwise curvature is that of the
PCHIP patch through the mesh stations, which is only C1 and so only
approximate in $\mathbf{x}_{zz}$. Values are per element (centroid) or per node;
a consumer that needs b smooth across elements takes the node values.
