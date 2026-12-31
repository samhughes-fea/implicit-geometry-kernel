# 0010. No confidential blade data in this repository

**Decision.** This repository holds no inputs for non-public blades: no aerofoil
coordinates, layups, planforms or material cards. Published blades are read from a
separate private data checkout, found through `PRIVATE_DATA_DIR` or a git-ignored
`private_data/` folder, and tests and examples skip without it. Private
projects are not named anywhere in the repository.

**Why.** Some blade data are confidential, and the repository is public.

**Follows.** Results and figures computed from the published blades' files are not
committed either: the code is public, the results stay private
([G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md),
2026-12-09; this replaces the earlier line that allowed them). Numbers a source
publishes may be quoted. `tests/test_consumer_names.py` checks for private names.
