# Rules for agents and contributors

<!-- guidelines:start (shared development standard 0.2.1; edit it there, not here) -->
## Shared rules

These rules hold in every tool repository. The full standard, with the reason
for each rule, is in the [development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards). The rules under
"Hard rules" below this block are this repository's own.

1. **Read before changing.** `AGENTS.md`, `SCOPE.md`, then the plan doc, if the
   repository has one (its `AGENTS.md` names it).
2. **Work through pull requests.** `main` is protected. One concern per pull
   request; the title is a Conventional Commit ([commits](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/commits.md)) and
   becomes the squash commit.
3. **Keep the plan doc current.** Update its status in the same pull request as
   the work, so anyone can resume from the repository alone.
4. **No private data.** Never commit confidential inputs; never name a private
   project ([data-and-security](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/data-and-security.md)).
5. **Generic source.** `src/` and `tests/` never name or special-case a downstream
   project.
6. **Deprecate before removing** ([api-stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)).
7. **Golden numbers move only on purpose**, with the `golden-change` label and the
   reason in the changelog ([testing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/testing.md#golden-numbers)).
8. **Never remove `needs-decision`.** Only the maintainer settles a decision.
   Record a lasting one in `docs/decisions/`.
9. **Releases follow the workflow.** Agents prepare release pull requests; merging
   one is the release ([releasing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md)). Never push or move a tag.
10. **Label everything**: one type, its areas, any flag, using only labels
    that exist; never create one ([labels](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/labels.md)).
11. **Example figures are committed** and embedded in the example README; commit a
    regenerated PNG only when the example's subject changed
    ([documentation](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#figures)).
12. **Re-run only what failed.** After a failing check, re-run that check while
    fixing it; run everything again before asking for review.
13. **Commit as the owner.** Set git's author to the repository owner and add no
    co-author trailer, session link or generated-by line
    ([commits](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/commits.md#authorship)).
14. **Log a bug when you find it.** Before fixing a defect, add its entry to the
    D manual's bug log: next ID, status **Open**, symptom, evidence, issue. The
    fixing pull request carries the `bug` label, adds a test that fails before
    the fix, and moves the entry to **Fixed** with its verification and PR; the
    `conventional / bug-log` check fails a `bug` pull request that leaves the
    bug log unchanged ([documentation](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs)).
15. **Open an issue first.** Every pull request answers an issue: open it (with
    the issue form) before the work if none exists, and put `Closes #N`, or
    `Refs #N` for part of the work, in the pull request body. The
    `conventional / issue` check fails a body that links no issue; only
    Dependabot's and the sync's pull requests are exempt
    ([workflow](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/workflow.md#1-issue)).

This repository's plan doc is `docs/internal/REFACTOR_PLAN.md`.
<!-- guidelines:end -->

Read this before changing the repository. It applies to people and to coding
agents alike. [SCOPE.md](SCOPE.md) says what belongs here;
[ARCHITECTURE.md](ARCHITECTURE.md) says where things live;
[CONTRIBUTING.md](CONTRIBUTING.md) lists the checks; past choices are in
[docs/decisions/](docs/decisions/README.md).

## Hard rules

These are this repository's own rules, numbered on from the shared ones above.

16. **Geometry only.** No materials, plies, stiffness, loads or solvers in `src/`.
    Gmsh lives only in the optional `mesh.gmsh` benchmark wrapper
    ([decision 0019](docs/decisions/0019-gmsh-benchmark-wrapper.md)), never as
    the production mesh. If a feature needs one of those, it belongs downstream
    ([SCOPE.md](SCOPE.md)).
17. **Consumer names.** `tests/test_consumer_names.py` checks that `src/` and
    `tests/` name no downstream project. Public docs may name public sibling
    packages; nothing anywhere names a private project.
18. **Published blades** are read from a separate checkout (`PRIVATE_DATA_DIR`,
    or a git-ignored `private_data/`); tests and examples skip when it is
    absent. Nothing computed from those files is committed: no results,
    golden values, report tables or figures
    ([G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md)).
    Numbers a source publishes may be quoted.
19. **Versions stay on 0.9.x** (`version-line: "0.9"` in the guidelines' `repos.yml`, passed to `release.yml`;
    [decision 0008](docs/decisions/0008-versioning.md)). Never set `__version__`
    to 1.0.0 or plan a 0.10.0. Release PRs are `chore(release): prepare 0.9.N`
    ([kernel release notes](docs/d/D4_releases.md)).
20. **Golden numbers.** `python scripts/snapshots.py` must pass; a deliberate
    geometry change runs it with `--update` and says why in the changelog.
21. **The plan doc** is [docs/internal/REFACTOR_PLAN.md](docs/internal/REFACTOR_PLAN.md).
22. **Fix the kernel, not the consumer.** Geometry a consumer has to compute,
    convert or refuse on top of the kernel is a kernel to-do: add it to the
    consumer adapter gaps table in the plan doc, with the `consumer-gap` label.

## Working conventions

- Commit scopes are listed in [pr-title.yml](.github/workflows/pr-title.yml) (set in the
  guidelines' `repos.yml`); `area:` labels are its scopes there, with their descriptions.
- Run the checks in [CONTRIBUTING.md](CONTRIBUTING.md) before pushing.
- `sdf/` stays self-contained: nothing in it imports `section/` or `blade/`.
- Import from a directory's door (its `__all__`), not from a module behind it; keep
  underscore names in their directory ([decision 0053](docs/decisions/0053-a-door-at-every-directory-level.md)).
  `python scripts/check_doors.py` must pass; its baseline only shrinks. No file is
  longer than 1,000 lines, not counting comment-only lines; a new module goes where
  the [stacking map](docs/internal/STACKING_MAP.md) puts it.
- Never commit mesh exports (STL, OBJ, VTK).
- Log a geometry defect in `docs/d/D7_bug_log/section.md`, `docs/d/D7_bug_log/blade.md` or
  `docs/d/D7_bug_log/frames.md` (symptom, root cause, fix, test) in the PR that fixes it.
- Docstrings are NumPy style and must build with `sphinx-build -W`. A stable-tier
  name lists every parameter under `Parameters` and has `Returns` when it returns
  a value (`scripts/check_docstrings.py`; its baseline only shrinks).
