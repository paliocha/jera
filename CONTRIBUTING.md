# Contributing to jēra

## Questions and bugs

Open an issue at <https://github.com/paliocha/jera/issues>. For a bug,
include the code that shows it, the error or the unexpected result, and
`sessionInfo()`. Unpublished data need not be shared: a small example made
with `simulateCurves()`, or a subset of genes, is usually enough to
reproduce the problem.

## Changes to the code

Open an issue before a large change, so we can agree on what it should do
before you write it. Pull requests are welcome. A pull request should:

- pass `R CMD check` without errors, warnings or notes (the GitHub Actions
  check runs on every pull request);
- add a test in `tests/testthat/` for a new feature or a fixed bug;
- document new or changed arguments with roxygen2 and add a line to
  `NEWS.md`;
- be formatted with [Air](https://posit-dev.github.io/air/): run
  `air format .` before you commit. The settings are in `air.toml`
  (Bioconductor conventions: 4 spaces, lines of at most 80 characters),
  and a GitHub Actions check fails if a file would change.

New statistical methods need a reference or a simulation that shows they
are calibrated: realised false discovery rates near the nominal level, and
few calls in null splits of real data.

## Support and governance

jēra is written and maintained by Martin Paliocha (Norwegian University of
Life Sciences, NMBU). The maintainer reviews and merges pull requests and
decides on the scope of the package, after discussion in the issue
tracker. Issues are answered on a best-effort basis, usually within two
weeks. Releases follow semantic versioning and are listed in `NEWS.md`.

By contributing you agree that your contribution is released under the
package's licence, GPL-3.
