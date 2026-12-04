# 0025. B, S and S′ are right-handed; cuts and meshes are their swapped order

**Decision.** The section frames B, S and S′ are right-handed,
$\mathbf{e}_X\times\mathbf{e}_Y=\mathbf{e}_Z$, with $X$ flapwise towards the
suction side, $Y$ edgewise towards the trailing edge and $Z$ from root to tip. The
Cartesian space the kernel builds geometry in (`SectionCut`, `ShellMesh`,
`reference_frames`, `reference_axis_frames`) stays as it is: $x$ towards the trailing
edge, $y$ towards the suction side, $z$ towards the tip, right-handed. It is B in
swapped order. Vectors move between the two by swapping their first two components;
moments, rotations, curvatures and twist rates also change sign (R1.27)–(R1.29). B is
the frame consumers exchange vectors in.

**Why.** R1 left the moment sign as $\pm$ (CF-005), so two consumers could read the
same cut in mirror-image frames and both be consistent with the docs. The code and
tests already used the right-handed rule in B. Keeping the Cartesian order unchanged
moves no geometry and no golden number; a consumer needs one map, which the kernel
now provides.

**Follows.**
- Consumers report vectors in B, $(X, Y, Z)$ order. They read cuts and meshes through
  `transform_vectors_swapped_to_B`, never by swapping components of a moment or
  rotation themselves.
- The twist $\theta$ of (R1.3) is a number, the same in every frame; as a rotation it
  is $-\theta$ about $Z_B$ and $+\theta$ about $z$.
- Recorded as maintainer decision of 2026-12-03 (suite frame contract).
