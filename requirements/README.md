# Pinned CI dependencies

`ci.txt` pins every package CI installs (`[dev]` and `[docs]` extras), with
markers where Python 3.11 needs an older release. CI installs with
`pip install -c requirements/ci.txt -e ".[dev]"`, so a new upstream release cannot
break `main` overnight. The `core-install` job stays unpinned to catch that early.

Regenerate after changing dependencies in `pyproject.toml`:

```bash
uv pip compile pyproject.toml --extra dev --extra docs --universal --python-version 3.11 --no-header -o requirements/ci.txt
```

Dependabot proposes monthly bumps to this file.

## Release records

`releases/0.9.N.txt` is the set a release was tested with, plus the GEOS version CI
loaded. The release pull request writes it with `python scripts/release_env.py`; it is
never edited afterwards. Use it as a constraints file to reproduce a release
([U1](../docs/u/U1_installation.md)).
