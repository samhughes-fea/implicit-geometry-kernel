# 0026. Ribs and the tip closure take the twisted chord as their reference direction

**Decision.** Where the reference axis of `mesh.shell.frames.reference_frames` is
normal to the surface, as the default span axis $+z$ is on a rib or the tip closure,
the fallback direction is the chord of the section the point sits in, as placed:
$(\cos\tau, -\sin\tau, 0)$ with $\tau$ the placement twist at the point's $z$
(`chord_directions`), from the leading edge to the trailing edge. It was the untwisted
$+x$. A caller may still pass its own `fallback`; with no geometry the fallback is $+x$.

**Why.** A transverse member lies in a section plane, and its 0° direction is the
section's chord, which turns with the twist. The untwisted $+x$ differs from the chord
by the local twist, so a rib's laminate would turn relative to the section it closes as
the twist changes along the span. Before this, consumers disagreed: shell-fem fell back
to each element's first edge and tidalshell used the twisted chord. Putting the
twisted chord in the kernel gives every consumer the same rib frame from one call,
with no chord to pass in.

**Follows.**
- shell-fem and tidalshell take the rib and tip-closure 0° direction from
  `reference_frames` and do not build it themselves.
- `ReferenceFrames.angle` on ribs and the tip is still measured from $+x$, so it is
  the placed twist there.
- Recorded as maintainer decision of 2026-12-03 (suite frame contract).
