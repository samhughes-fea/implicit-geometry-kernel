# D · Development

The D manual is for anyone who changes the kernel or wants to know how it is built,
tested, released and governed. It also holds the project's running record: the bug
and fix log, the feature development log and the tracker.

## Documents

| Key | Title | Status |
|---|---|---|
| D1 | Architecture and internals walkthrough | [Architecture](D1_architecture.md); [D1: a traced call from `Station` to the shell mesh](D1_walkthrough.md) |
| D2 | Contributing, workflow, commits and labels | [Contributing](D2_contributing.md), [shared standard](https://github.com/samhughes-fea/repository-guidelines/tree/main/standards), [conventions](D2_contributing/conventions.md), [rules](D2_contributing/rules.md) |
| D3 | Testing, CI jobs and scripts | [D3](D3_testing.md); also [tests/README](../../tests/README.md) |
| D4 | Releases and governance | [Releasing](D4_releases.md), [security](D4_releases/security.md), [code of conduct](D4_releases/conduct.md) |
| D5 | Design decisions | [Architecture decision records](../decisions/README.md) |
| D6 | Roadmap | [Refactor plan](../internal/REFACTOR_PLAN.md); [stacking map](../internal/STACKING_MAP.md): groups, levels and the target tree |
| D7 | Bug and fix log | [Section (SG)](D7_bug_log/section.md), [blade (BG)](D7_bug_log/blade.md), [frames (CF)](D7_bug_log/frames.md), [sdf (SD)](D7_bug_log/sdf.md), [integration (IN)](D7_bug_log/integration.md); index and open defects in [D7](D7_bug_index.md) |
| D8 | Internal reports | [Internal notes](../internal/README.md) |
| D9 | Feature development log | [D9](D9_feature_log.md) |
| D10 | Tracker | [D10](D10_tracker.md), written from GitHub Issues at each build |
| D11 | Module map | [D11](D11_module_map.md): every module and public name, written from the source by `scripts/module_map.py` |

## Tracking

GitHub Issues is the one live tracker: it holds labels, assignees and `Closes #N`
links. The D manual shows its state (D10) and keeps the curated technical record:
D7 for defects (symptom, root cause, fix, test) and D9 for features (motivation,
design, R document changed, PRs, version, V check). Changelog lines link to the D7
and D9 entries they summarise.

```{toctree}
:maxdepth: 1
:caption: D documents

D1_architecture
D1_walkthrough
D2_contributing
D2_contributing/rules
D2_contributing/conventions
D2_contributing/documentation_standards
D2_contributing/module_architecture
D2_contributing/typing
D2_contributing/api_standards
D2_contributing/naming
D3_testing
D4_releases
D4_releases/security
D4_releases/conduct
/decisions/README
/internal/REFACTOR_PLAN
/internal/STACKING_MAP
D7_bug_index
D7_bug_log/section
D7_bug_log/blade
D7_bug_log/frames
D7_bug_log/sdf
D7_bug_log/integration
/internal/README
D9_feature_log
D10_tracker
D11_module_map
```
