# 0010. No confidential blade data in this repository

**Decision.** This repository holds no inputs for non-public blades: no aerofoil
coordinates, layups, planforms or material cards. Published blades are read from a
separate private data checkout, found through `PRIVATE_DATA_DIR` or a git-ignored
`private_data/` folder, and tests and examples skip without it. Private
projects are not named anywhere in the repository.

**Why.** Some blade data are confidential, and the repository is public.

**Follows.** Figures and summary results of published blades may be
committed. `tests/test_consumer_names.py` checks for private names.
