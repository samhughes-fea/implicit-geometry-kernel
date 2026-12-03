# 0019. The kernel keeps an optional Gmsh wrapper to benchmark its own mesher

**Decision.** `mesh.gmsh` stays in the kernel as a supported, optional wrapper
(extra `[mesh]`). Its job is to mesh the same blade with Gmsh so the native shell
mesher (`shell_mesh`) can be benchmarked against it: element quality, node and
element counts, wall time. It is not deprecated. It is never the production
mesh: decision 0005 stands, and consumers use `shell_mesh` as it is. This
supersedes the sentence "The kernel has no Gmsh driver" in 0005.

**Why.** The maintainer wants a reference mesher in the same package as the
native one (2026-12-01), so a benchmark meshes identical geometry with both and
needs no consumer.

**Follows.**
- `gmsh` is imported only when a `mesh.gmsh` function runs; the core install and
  every geometry module stay free of it, and no other module imports `mesh.gmsh`.
- Gmsh output is never used to place nodes in `shell_mesh`, and no consumer is
  told to remesh with it.
- For a like-for-like benchmark the wrapper meshes the partition mesher's own
  partitions and station rings (`mesh.gmsh.mesh_partitions`, plan row L9, done);
  `mesh_shell`, which meshed the older template strips, went in 0.9.8 with the
  ruled-strip mesher.
