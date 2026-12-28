# D4 · Kernel releases

**Audience: internal.** The release rules, steps and pinning are the shared
[releasing standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md); `release.yml` is synced from it and
calls the shared release workflow with this repository's values. This page keeps only what
is particular to the kernel.

## Version line

Every release is `0.9.N` (`version-line: "0.9"`,
[decision 0008](../decisions/0008-versioning.md)). The workflow refuses
`0.10.0` and `1.0.0`. Release PRs are titled `chore(release): prepare 0.9.N`.

## Install commands

The release PR also moves the install pins in `README.md`, `docs/index.md` and
`docs/u/U1_installation.md` to `v0.9.N`; `tests/test_install_pins.py` fails while any
of them differs from `__version__`.

## Dependency record

The release PR also runs `python scripts/release_env.py` in CI's environment (the
Shapely wheel pinned in `tests.yml`) and commits `requirements/releases/0.9.N.txt`:
the pinned CI set and the GEOS version the release was tested with. The file is never
edited after the release. `tests/test_release_env.py` fails while the file for
`__version__` is missing, and the lint step runs `release_env.py --check --runtime`,
which compares the recorded GEOS with the one CI loads.

## Archives

Two archives follow every release without a step in the release PR:

- **Zenodo** (once the maintainer has switched the repository on at zenodo.org):
  each published GitHub release is deposited and gets a version DOI under the
  project's concept DOI. Zenodo reads `CITATION.cff` for the title, authors and
  licence, so the release PR keeps its `version` and `date-released` current. The
  concept DOI goes in `CITATION.cff` (`doi:`) and a README badge once Zenodo has
  minted it.
- **The manual**: `docs-archive.yml` runs after `release`, builds the tag's docs site
  and attaches `implicit-geometry-kernel-docs-v0.9.N.zip` to the GitHub release. To
  archive an older release, run it by hand with the tag.

## Changelog headings

From 0.9.6 the changelog uses the shared form: the top section is
`## [Unreleased]`, and the release PR renames it `## [0.9.N] - YYYY-MM-DD`.
Older headings were normalised to the same form in 0.9.7.

## The release message

The squash message of the release PR is its body, and GitHub closes every issue or pull
request that a closing word names in it: `close`, `fix` or `resolve` in any form, then a
number. Only the release issue and the issues the release finishes take such a word
(`Closes #N`). Name a known issue or a later fix without one, for example "known issue
#549; its fix is #564, after this release". The 0.9.18 message said "fix #564 follows"
and closed pull request #564 unmerged.

## History

- `v0.9.4` was tagged by hand on the commit before its release PR merged, so it
  carries 0.9.3 code. Tags never move, so it stays; pin `v0.9.5` or later.
- `v0.9.5` was the first release tagged by the workflow
  ([decision 0013](../decisions/0013-release-workflow-tags.md)).

## Pinning the kernel

`implicit-geometry-kernel @ git+https://github.com/samhughes-fea/implicit-geometry-kernel@v0.9.N`.
A git submodule points at the tagged commit.
