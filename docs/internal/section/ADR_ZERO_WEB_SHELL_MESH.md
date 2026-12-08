# ADR: Zero-web (`0A` / `0B`) shell-mesh handoff

**Audience: internal.** Maintainer notes; not part of the library manual.

**Status:** Accepted / Implemented for geometry topology + mesh handoff
**Date:** 2026-09-03
**Context:** Long-term `section_geometry` unification

## Decision

Shell mesh is for **any** blade section, including stations with **no webs**.
Catalogue keys `0A` and `0B` are valid shell-mesh stations: skin (and family-B
spar-cap) midlines are the strip graph; web feet and cap-web interior junctions
are simply absent.

## Why

A zero-web cross-section is still a shell structure (closed outer skin, optional
spar caps). Treating "no webs" as "no mesh hand-off" confuses a missing
topology feature (junction detectors that assume webs) with the product
boundary. The geometry worker already builds solids and can emit skin/cap
midlines for `0A`/`0B`; the mesh package must accept a web-less strip set.

## Current gap

Historical docs labelled `0A`/`0B` hand-off as "unsupported" because junction
prep assumed webs. That debt is closed for the geometry-to-mesh path:

- Geometry: assemble + gated midlines for `0A`/`0B`.
- Topology: skips web-foot split and cap–web inserts when `n_webs == 0`.
- Mesh: `shell_mesh_inputs_from_geometry_result` accepts web-less
  `midline_strips` (skin 뇂 挀愀瀀猀⤀⸀਀ⴀ 䌀攀氀氀ⴀ眀愀氀氀 氀漀漀瀀猀㨀 猀椀渀最氀攀 攀渀挀氀漀猀攀搀 挀愀瘀椀琀礀 眀栀攀渀 琀栀攀爀攀 愀爀攀 渀漀 眀攀戀猀⸀਀਀刀攀洀愀椀渀椀渀最 爀攀氀愀琀攀搀 挀漀渀猀琀爀愀椀渀琀猀 ⠀渀漀琀 瀀爀漀搀甀挀琀 攀砀挀氀甀猀椀漀渀猀⤀㨀 挀愀猀挀愀搀攀 猀琀攀瀀ⴀ搀漀眀渀਀猀琀椀氀氀 昀氀漀漀爀猀 愀琀 漀渀攀 眀攀戀 ⠀挀愀渀渀漀琀 搀攀最爀愀搀攀 ⨀椀渀琀漀⨀ 怀　䄀怀⼀怀　䈀怀⤀㬀 琀爀甀攀 夀ⴀ戀爀愀渀挀栀椀渀最਀琀漀瀀漀氀漀最礀 猀琀愀礀猀 漀甀琀 漀昀 猀挀漀瀀攀⸀਀਀⌀⌀ 䌀漀渀猀攀焀甀攀渀挀攀猀਀਀ⴀ 䐀漀 渀漀琀 爀攀樀攀挀琀 怀　䄀怀⼀怀　䈀怀 愀琀 琀栀攀 最攀漀洀攀琀爀礀ⴀ琀漀ⴀ洀攀猀栀 愀搀愀瀀琀攀爀 猀漀氀攀氀礀 昀漀爀 稀攀爀漀 眀攀戀猀⸀਀ⴀ 䘀䔀 ⼀ 洀攀猀栀 猀琀愀最攀猀 洀攀猀栀 琀栀攀 猀琀爀椀瀀猀 琀栀愀琀 攀砀椀猀琀 ⠀猀欀椀渀 爀椀渀最Ⰰ 漀瀀琀椀漀渀愀氀 挀愀瀀猀⤀⸀਀ⴀ 䌀攀氀氀ⴀ眀愀氀氀 ⼀ 瘀漀椀搀 氀漀漀瀀猀 昀漀爀 稀攀爀漀 眀攀戀猀 愀爀攀 琀栀攀 猀椀渀最氀攀 攀渀挀氀漀猀攀搀 挀愀瘀椀琀礀 ⠀漀爀਀  猀欀椀渀ⴀ漀渀氀礀⤀Ⰰ 渀漀琀 愀 眀攀戀ⴀ猀瀀氀椀琀 戀愀礀 猀攀琀⸀਀ⴀ 吀爀甀攀 夀ⴀ戀爀愀渀挀栀椀渀最 ⠀琀栀爀攀攀 漀爀 洀漀爀攀 眀愀氀氀 猀攀最洀攀渀琀猀 洀攀攀琀椀渀最 愀琀 漀渀攀 椀渀琀攀爀椀漀爀 渀漀搀攀⤀਀  椀猀 ⨀⨀漀甀琀 漀昀 猀挀漀瀀攀⨀⨀㨀 猀甀瀀瀀漀爀琀攀搀 琀漀瀀漀氀漀最礀 椀猀 椀渀搀攀瀀攀渀搀攀渀琀 猀欀椀渀ⴀ琀漀ⴀ猀欀椀渀 眀攀戀 愀砀攀猀਀  漀渀氀礀 ⠀瀀愀爀愀氀氀攀氀 漀爀 猀氀愀渀琀攀搀 瘀椀愀 怀眀攀戀开愀砀攀猀开洀怀 ⼀ 怀眀攀戀开攀渀搀瀀漀椀渀琀猀怀⤀⸀਀਀⌀⌀ 刀攀氀愀琀攀搀਀਀ⴀ 倀愀挀欀愀最攀 刀䔀䄀䐀䴀䔀 漀瀀琀椀漀渀愀氀 漀甀琀瀀甀琀猀 ⼀ 挀漀漀爀搀椀渀愀琀攀猀਀ⴀ 嬀最甀椀搀攀猀⼀昀攀愀猀椀戀椀氀椀琀礀开愀渀搀开搀爀漀瀀猀⸀洀搀崀⠀⸀⸀⼀最甀椀搀攀猀⼀昀攀愀猀椀戀椀氀椀琀礀开愀渀搀开搀爀漀瀀猀⸀洀搀⤀਀ⴀ 嬀最甀椀搀攀猀⼀最攀漀洀攀琀爀礀开琀漀开洀攀猀栀⸀洀搀崀⠀⸀⸀⼀最甀椀搀攀猀⼀最攀漀洀攀琀爀礀开琀漀开洀攀猀栀⸀洀搀⤀਀
