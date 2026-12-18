# GitHub workflows

These workflows are the same in every Starsim model, apart from the settings at the top of each file.

- `tests.yaml`: runs the tests on every PR, every merge to `main`, and every night.
- `test_docs.yaml`: builds the docs on every PR.
- `publish_docs.yaml`: publishes the docs to [stisim.org](https://stisim.org) on every merge to `main`.
- `release.yaml`: releases a new version on every merge to `main` that changes `stisim/version.py` (or when run by hand from `main`). It runs `docs/release`, which checks that the version is new and has a section in `CHANGELOG.md`, and that the tests and docs passed on that commit, then creates the tag and the GitHub release with the installers attached.
- `pypi_release.yaml`: started by `release.yaml` on the new tag (or by pushing a `v*` tag): builds the wheel and sdist, tests the wheel, and publishes them to PyPI if that passes.

To release by hand instead, run `docs/release` from an up-to-date `main`.

PyPI's trusted publisher for STIsim names `pypi_release.yaml` and the `pypi` environment, so don't rename either.
