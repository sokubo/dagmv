# dagmv 0.1.4 (2026-12-12)

Maintenance release: four corrections found by auditing edge cases, a cap
on the size of the candidate pool, and files that say how to get help and
how to contribute. Results computed with 0.1.3 that contain no missing
estimate and no logical exposure are unchanged.

## Bug fixes

* `mv_run()` reported `NA` for every specification when the exposure was a
  logical column, which the documentation allows, because R names the
  coefficient of a logical term `<exposure>TRUE`. A logical exposure is now
  coded 0/1 before fitting, in all three engines.
* In `mv_decompose()`, a single missing estimate (a failed or aliased fit,
  which `mv_run()` records as `NA`) turned the metrics of its world, and
  with them the whole decomposition, into `NA`, and the print method then
  said that no candidate DAG had an admissible specification.
  Specifications without an estimate are now excluded from every metric
  and from the decomposition, with a warning, and counted (`n_missing`,
  `n_missing_total`). An identified world whose admissible fits all failed
  is listed in `no_estimate`, not in `unidentified`.
* `dag_dsep()` returned `TRUE` for a node and itself and accepted a
  conditioning set containing `x` or `y`. Both are now errors, since
  d-separation is defined for disjoint sets. The adjustment functions never
  made such calls.
* `dag_parse()` kept the last of several `[exposure]` (or `[outcome]`) tags
  without a word. More than one tagged node is now an error.

## Other changes

* `mv_specs()`, `mv_classify()` and `mv_run()` refuse a pool of more than
  20 candidate controls (over 2^20 specifications) before enumerating it.
  The option `dagmv.max_controls` raises the limit, up to 30.
* New `SUPPORT.md`, `CODE_OF_CONDUCT.md`, issue and pull-request templates
  and `CITATION.cff`. The README points to them and shows the status of the
  checks.

# dagmv 0.1.3 (2026-09-13)

* The printed decomposition now labels the within-world component
  "specification dispersion within worlds" and the between-world component
  "dispersion between worlds". On one data set the within-world component
  is specification dispersion alone; it contains sampling variation only
  when estimates are pooled across replications, as in a simulation. No
  computed value changed.
* `mv_specs()`, `mv_classify()` and `mv_run()` print a message naming any
  `fixed` term that is not a node of the candidate graph: such a term is
  conditioned on in every regression but cannot be checked by the
  adjustment criterion. Previously these terms were ignored silently.

# dagmv 0.1.2 (2026-09-06)

* A candidate control that is not a node of a graph, is duplicated, or
  equals the exposure or outcome is now an error; it was silently
  labelled "forbidden".
* `mv_run()` fits every specification to one complete-case sample,
  checks its inputs, and evaluates admissibility once per graph before
  fitting.
* `dag_parse()` rejects unquoted node names containing characters other
  than letters, digits, `.` and `_`.
* Examples for all exported functions; the duplicate `tests/test-core.R`
  removed; tests added for the eighteen models of Cinelli, Forney and
  Pearl (2024), butterfly bias and the decomposition arithmetic.

# dagmv 0.1.1 (2026-09-05)

Maintenance release: two parser fixes, explicit reporting of worlds that
are not identified by adjustment, and a testthat suite. No estimation
code changed; existing outputs keep their names.

## Bug fixes

* `dag_parse()` mis-parsed a node declaration followed by an edge on the
  same statement (dagitty's whitespace-separated form, e.g.
  `U1 [latent]  Z1 -> X`): it produced a bogus node `"U1   Z1"` and lost
  the `[latent]` attribute, so the latent restriction was silently
  dropped from the admissibility check. Such statements are now split
  correctly (`U1` latent; edge `Z1 -> X`).
* `dag_parse()` ignored attributes attached to nodes inside edge
  statements (`A [exposure] -> Y [outcome]`, `U [latent] -> A`). They are
  now recorded (`exposure`, `outcome`, `latent`) and stripped from the
  node name. Quoted node names are accepted; non-role attributes
  (`pos="..."`) are ignored as before. Bidirected (`<->`) and undirected
  (`--`) edges, trailing arrows, and unattached attribute blocks now raise
  an informative error instead of producing a garbled graph.
* `adjustment_valid()` / `forbidden_set()` stop with a clear message when
  the exposure or outcome is neither tagged in the DAG nor supplied, or
  is not a node; a set containing the exposure or outcome is never valid.
* `mv_run(fixed = ...)` fitted the always-included covariates but ignored
  them when evaluating admissibility, so a world identified only through
  a fixed baseline confounder was flagged as having no admissible set.
  Fixed covariates that are nodes of a candidate DAG now enter the
  adjustment set under that DAG (fixed terms outside the graph, such as
  wave dummies, only enter the regression). `mv_specs()` and
  `mv_classify()` gain a matching `fixed` argument (default unchanged).
* `mv_plot()` errored on a `dagmv_mv` object containing a DAG with no
  admissible specification; that world is now drawn as an empty panel
  labelled "not identified by adjustment".

## Worlds not identified by adjustment

A candidate DAG under which no subset of the candidate pool is an
admissible adjustment set is reported as *not identified by adjustment*
and is never silently dropped:

* `mv_classify()` no longer errors by default: it returns every role as
  `"not identified"` with attributes `identified = FALSE` and
  `n_valid = 0`. Identified worlds carry `identified = TRUE` and
  `n_valid` (the number of admissible subsets). The former behaviour is
  available with `on_unidentified = "error"`.
* `mv_run()` keeps such worlds (all-`FALSE` column in `validity`), adds a
  named logical element `identified`, emits a message naming them, and
  gains a `print()` method listing admissible specifications per DAG.
* `mv_decompose()` keeps them in `per_dag` with `n_specs = 0` and `NA`
  metrics (columns unchanged: `dag, n_specs, mean, sd_model, mean_se,
  sign_stab, sig_rate, robust_ratio`), computes within/between/`rho`
  over identified worlds only, and now exposes `identified`,
  `unidentified`, `weights_used` (weights renormalised over identified
  worlds), `equal_weights`, and `single_spec`. `weights` may be given in
  any order or unnamed; missing, negative, or all-on-unidentified weights
  error. If no world is identified the variance components are `NA` with
  a warning. The `p` column is optional for the data.frame input
  (`sig_rate` is then `NA`).
* `print.dagmv_decomp()` lists the non-identified worlds and states that
  weights were renormalised over the identified ones, prints the
  world-weight convention (equal `1/G` by default, or the supplied
  weights and the weights actually used), and notes worlds with a single
  admissible specification, whose within-world variance is mechanically
  0. `share_between` is reported as undefined when the total is 0.

## Tests

* New `tests/testthat/` suite (testthat edition 3; 450+ expectations)
  alongside the original plain-R battery: back-door adjustment, M-bias,
  mediators (and their descendants), instruments, colliders (and their
  descendants), a descendant of X off the causal path (admissible per
  Perkovic et al. 2018: `forb = de(cn) u {X}`), latent-variable
  restrictions, the role-label counterexample (G0: `A -> Y, Z1 -> Y,
  Z2 -> Y` vs G1: `Z2 -> Z1 -> A, Z2 -> Y, A -> Y`; identical role labels,
  different admissible families), a latent common cause with a
  contaminated proxy (latent G* -> E, Y, R; E -> R; Y -> R; pool {R}: not
  identified), the two parser regressions above, and the
  not-identified reporting path through `mv_run()`/`mv_decompose()`.
* Randomised cross-checks on small DAGs (5-7 nodes, fixed seed):
  `adjustment_valid()` against `dagitty::isAdjustmentSet()` over 100
  random DAGs (skipped when dagitty is not installed), and two
  package-free oracles that always run: d-separation by explicit path
  enumeration (100 DAGs, 800 queries) and exact population OLS bias in
  random linear SEMs (120 DAGs, 1,226 (DAG, set) pairs; zero bias iff
  admissible, Henckel, Perkovic & Maathuis 2022). Zero discrepancies.

# dagmv 0.1.0 (2026-08-18)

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
  minutes"; README, CONTRIBUTING, CITATION added.
