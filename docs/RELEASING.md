# Making a release

The workflow `.github/workflows/release.yml` builds and publishes everything from a version tag. The version is defined once, in `include/thebes/thebes_c.h` (`THEBES_VERSION_MAJOR`, `_MINOR`, `_PATCH`); CMake and the Python package read it from there, and a test checks that the constants of the Free Pascal unit `bindings/pascal/thebes_api.pas` agree with it. Increase `THEBES_ABI_VERSION` only when a release breaks programs built against an earlier one.

## Once: trusted publishing on PyPI

The workflow publishes without stored passwords or tokens. On [PyPI](https://pypi.org/manage/account/publishing/) and on [TestPyPI](https://test.pypi.org/manage/account/publishing/), add a pending trusted publisher for the project `thebes` with

- owner and repository: those of the GitHub repository,
- workflow: `release.yml`,
- environment: `pypi` on PyPI, `testpypi` on TestPyPI.

In the GitHub repository (Settings, Environments) create the environments `pypi` and `testpypi`; requiring a reviewer for `pypi` makes every upload wait for your approval.

## Each release

1. Set the version in `thebes_c.h`, in the constants of `thebes_api.pas` and in `CITATION.cff` (with `date-released`), and complete `CHANGES.md` (with the date).
2. Check that the CI workflow passes on the commit.
3. Optional rehearsal: run the Release workflow by hand (Actions, Release, Run workflow). It builds everything and publishes the Python packages on TestPyPI only; `pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ thebes` installs them.
4. Tag the commit and push the tag, for example `git tag v1.0.0` and `git push origin v1.0.0`. The workflow checks that the tag matches the header, publishes the wheels and the source distribution on PyPI, and creates the GitHub release with the C library for Windows, Linux and macOS (no Python files).

A version can be uploaded to PyPI only once; a mistake needs a new patch version.
