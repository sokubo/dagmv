# dagmv 0.1.0 (JOSS-ready development cut, 2026-08-18)

* Initial public version.
* Dependency-free DAG core: parser, d-separation (moralization),
  generalized adjustment criterion, forbidden sets, latent nodes.
* `mv_specs()`, `mv_classify()`, `mv_run()` (engines: lm / negbin /
  feols), `mv_decompose()` (within/between-DAG split, structural share),
  `mv_plot()`.
* 16-test correctness battery.
* `mv_plot()` now accepts a `dagmv_mv` object directly (previously
  required a prebuilt stacked data frame).
* Complete roxygen documentation for all exported functions (man/
  generated); vignette "The causally disciplined multiverse in five
  minutes"; README, CONTRIBUTING, CITATION added (JOSS preparation).
