---
title: 'dagmv: Causally disciplined multiverse analysis in R'
tags:
  - R
  - multiverse analysis
  - specification curve analysis
  - model robustness
  - causal inference
  - directed acyclic graphs
authors:
  - name: "TODO Author"  # finalize at Phase 0 together with package name
    orcid: 0000-0000-0000-0000
    affiliation: 1
affiliations:
  - name: "TODO Affiliation, Japan"
    index: 1
date: 18 August 2026
bibliography: paper.bib
---

# Summary

Multiverse analysis — estimating a quantity of interest across the full
space of plausible model specifications and reporting the resulting
distribution — has become a standard response to concerns about
researcher degrees of freedom in the social and behavioral sciences
[@steegen2016; @simonsohn2020; @youngholsteen2017; @munozyoung2018].
But the specification space of a typical multiverse pools models that
are *causally incompatible*: some control sets identify the declared
causal effect, while others condition on mediators or colliders and
identify nothing of the kind [@cinelli2024; @elwertwinship2014]. Pooled
robustness metrics inherit this incoherence, and can certify as
"robust" a distribution whose spread reflects unresolved disagreement
about causal structure rather than specification noise — or, just as
misleadingly, can certify as "fragile" a finding that is stable within
every defensible causal account.

`dagmv` implements the *causally disciplined multiverse*. The analyst
encodes rival causal accounts of the contested covariates as a set of
candidate directed acyclic graphs (DAGs). The package then (i)
classifies every candidate control as required, forbidden, or optional
under each graph, using the generalized adjustment criterion
[@shpitser2010; @perkovic2018]; (ii) runs the multiverse over the valid
specifications within each graph; (iii) reports conventional robustness
metrics conditionally on each graph; and (iv) decomposes total
multiverse variance into a within-DAG component (sampling and
specification noise) and a between-DAG component (structural
uncertainty), summarized by the structural share, with a Dirichlet
sweep over graph weights so that no verdict depends on a default
weighting.

# Statement of need

Existing software splits into two families that do not communicate.
Multiverse tools — `mrobust` and `MULTIVRS` in Stata
[@youngholsteen2017], `specr` [@specr2020] and `multiverse`
[@multiverse2024] in R, `RobustiPy` in Python [@robustipy2025] — treat
every specification as an equally legitimate citizen of the model space
and provide no causal-validity layer. Causal tools — `dagitty`
[@textor2016], `pcalg` [@kalisch2012], and `DAGassist`
[@dagassist2025] — evaluate adjustment sets or classify covariates for
a *single* user-supplied graph, presupposing exactly what is contested
in applied practice: that the analyst possesses the true graph. No
available tool represents several candidate graphs simultaneously,
restricts a multiverse to the specifications each graph licenses, or
decomposes multiverse disagreement into within- and between-structure
components. `dagmv` fills this gap for the growing community of
multiverse practitioners in sociology, political science,
epidemiology, and psychology.

# State of the field

The two functions `dagmv` adds are not achievable by composing the
existing tools without substantial new code. First, *multiplicity of
graphs as a first-class object*: `dagitty` and `pcalg::gac()` answer
"is this set valid under this graph?", but the disciplined multiverse
requires the cross-product — every candidate subset evaluated under
every candidate graph, with the results aligned to a single fitted
specification table. `dagmv` computes this validity map directly and
attaches it to the fits, so adding a graph never re-estimates a model.
Second, the *within/between-DAG variance decomposition* and its
structural-share summary, together with per-graph versions of the
Young-Holsteen robustness metrics [@youngholsteen2017], exist in no
other package in any language. The design also deliberately trades
breadth for auditability where the graph engine is concerned: rather
than wrapping `dagitty` (whose R interface delegates parsing to V8
JavaScript) or depending on `pcalg` (which requires compiled
Bioconductor dependencies), the d-separation and adjustment machinery
is reimplemented in ~500 lines of base R, so that the validity engine
can be embedded in Monte Carlo loops, installed on restricted systems,
and read in one sitting by a reviewer. Correctness is anchored by a
test battery rather than by inheritance from an upstream engine.

| Capability | mrobust / MULTIVRS | specr, multiverse | RobustiPy | dagitty, pcalg | DAGassist | dagmv |
|---|---|---|---|---|---|---|
| Multiverse over control sets | yes | yes | yes | no | no | yes |
| Causal-validity classification | no | no | no | single graph | single graph | per candidate graph |
| Several candidate graphs | no | no | no | no | no | yes |
| Within/between-graph decomposition | no | no | no | no | no | yes |
| Dependency-free core | — | no | — | no (V8 / Bioconductor) | no | yes |
| Language | Stata | R | Python | R | R | R |

: Feature comparison with existing software. {#tbl-features}

# Software design

Three principles organize the package. (1) *A dependency-free core*:
DAG parsing (a dagitty-compatible syntax), d-separation via
moralization, forbidden-set computation, and the generalized
adjustment criterion are base R; `ggplot2`, `MASS`, and `fixest` are
optional engines. (2) *Fit once, map validity afterwards*: `mv_run()`
enumerates control subsets (optionally crossed with user-defined
functional-form, sample, and estimator dimensions), fits each unique
specification exactly once, and stores a logical validity matrix
(specifications by graphs); `mv_classify()`, `mv_decompose()`, and
`mv_plot()` operate on this object. Costs scale with the specification
count, not with the number of graphs. (3) *Estimand-first API*: the
exposure-outcome pair is declared once and every verdict is relative
to it, reflecting the estimand-dependence of covariate roles
[@lundberg2021]. Performance is not a constraint at realistic scales:
768 specifications by four graphs in two samples complete in about a
minute on a laptop, and eight graphs by 4,096 specifications take
seconds per simulated dataset.

# Example

The following analysis reproduces the design of the companion paper's
first simulation. Two candidate graphs disagree about whether `Z3` is a
confounder or an M-collider and whether `Z4` is a pretreatment
confounder or a mediator.

```r
library(dagmv)
g1 <- "dag { U1 [latent] ; U2 [latent] ; U1 -> Z3 ; U2 -> Z3 ; U1 -> X ;
             U2 -> Y ; Z1 -> X ; Z1 -> Y ; Z2 -> Y ; Z5 -> X ;
             X -> Z4 ; Z4 -> Y ; X -> Y }"
g4 <- "dag { Z3 -> X ; Z3 -> Y ; Z1 -> X ; Z1 -> Y ; Z2 -> Y ; Z5 -> X ;
             Z4 -> X ; Z4 -> Y ; X -> Y }"
ctrl <- c("Z1", "Z2", "Z3", "Z4", "Z5")
mv_classify(dag_parse(g1), ctrl, "X", "Y")   # Z3, Z4 forbidden; Z1 required
mv_classify(dag_parse(g4), ctrl, "X", "Y")   # Z3, Z4 required
fits <- mv_run(data, "Y", "X", ctrl, dags = list(G1 = g1, G4 = g4))
mv_decompose(fits)                            # per-graph metrics, rho
mv_plot(fits, true_effect = 0.5)
```

Under the true graph the 32-specification multiverse collapses to a
tight band around the true effect, while the naive multiverse averages
across incompatible worlds; the structural share reports that almost
all of the pooled spread is disagreement about the graph, not
specification noise (Figure 1).

![The disciplined multiverse: specifications valid under each candidate graph (filled) against the naive multiverse (outline); dashed line is the true effect.](fig1_multiverse_by_dag.png){#fig-example}

# Research impact statement

The package is the computational engine of a companion methods
manuscript (under submission at a sociology methods journal; preprint
to accompany this submission), which uses `dagmv` for all of its
results: a four-design simulation program including one hundred random
data-generating structures, and reanalyses of three canonical
multiverses — the female-hurricanes controversy and the LaLonde
job-training sample from @munozyoung2018, and the union wage premium
in two public samples. The replication archives of those analyses are
public and run end-to-end on the exported API. This constitutes
developer-side research use; adoption beyond the authors is expected
to grow with the companion paper and the package's CRAN release.

# Limitations and roadmap

The admissibility engine covers point exposures and total effects in
DAGs with latent nodes; conditional and direct effects, and
time-varying exposures, are not yet supported. The decomposition
weights candidate graphs equally by default and reports a
Dirichlet-sweep sensitivity rather than estimating graph weights from
data. Planned releases add a difference-in-differences engine for panel
multiverses, an `estimand` argument that applies estimand-specific
adjustment theory to the classification step, and an optional
`dagitty` cross-check of admissibility verdicts.

# AI usage disclosure

Portions of the code, documentation, and tests were drafted with the
assistance of a large language model (Claude, Anthropic), working
under continuous human direction and review. All algorithmic behavior
is validated against a hand-audited sixteen-case correctness battery
encoding published verdicts from the graphical-identification
literature (back-door adjustment, M-bias, mediators, instruments,
colliders, latent-variable restrictions), and the authors take full
responsibility for the software and the paper.

# Acknowledgements

This work was supported by JSPS KAKENHI (Grant-in-Aid for Scientific
Research (C), FY2026–FY2028; grant number to be inserted).

# References
