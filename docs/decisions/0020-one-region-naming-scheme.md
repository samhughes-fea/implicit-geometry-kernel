# 0020. Shell mesh regions keep one naming scheme: the partition names

**Decision.** The regions of a shell mesh are named after the partitions of the
cut (`spar_cap_suction_surface`, `shear_web_0`,
`skin_pressure_surface:leading_edge`, `rib_1:cell_0`, ...), as the partition
mesher names them. The kernel does not add the ruled mesher's short names
(`cap_su`, `te_su`, `web_0`, ...) to partition meshes, and ships no map from the
old names to the new. A consumer that looked regions up by the short names moves
to the partition names.

**Why.** Since #113 (decision 0015) `shell_mesh(geo, h=...)` uses the partition
mesher, and one shell-fem test asked for `cap_su` (plan row G21, V6). The
maintainer chose (2026-12-01) to have the consumer follow the kernel rather than
the kernel carry two schemes: two names for one region is a second contract to
test, document and keep in step, and the partition names already say what the
region is.

**Follows.**
- `ShellMesh.name` and `ShellMesh.partition` on a partition mesh use partition
  names only. The ruled mesher (`method="ruled"`) kept its own short names until
  it was retired in 0.9.9; a caller that needs one scheme across both reads
  `ShellMesh.partition`, which both meshers fill with partition names.
- New region names follow the partition names;
  [choose a shell mesher](../section/guides/choose_a_mesher.md) lists both
  meshers' names.
- Downstream breaks of this kind are caught by the `consumers` job of
  `tests.yml` once `CONSUMER_REPOS` is set (V6).
