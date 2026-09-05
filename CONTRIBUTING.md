# Contributing to dagmv

Thanks for your interest!

**Report a bug / request a feature.** Open a GitHub issue with a
minimal reproducible example (`reprex` welcome). For admissibility
questions, include the DAG string, the exposure/outcome pair, the
control subset, and the verdict you expected with a reference.

**Seek support.** Usage questions are welcome as GitHub issues tagged
`question`.

**Contribute code.** Fork, branch, and open a pull request. Please:
(1) keep the core dependency-free (base R only; heavier tools belong in
optional engines or Suggests); (2) add a test under `tests/testthat/`
(or to the plain-R battery `tests/test-core.R`) for any change to the
admissibility engine — every test should encode a
verdict citable to the graphical-identification literature; (3) run
`R CMD check` before submitting.

**Conduct.** Be kind and constructive; we follow the spirit of the
Contributor Covenant.
