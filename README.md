# dagmv — causally disciplined multiverse analysis

> **Package name is provisional** pending a CRAN name check and a
> courtesy note to the authors of the Stata `mrobust` module.

Multiverse / specification-curve analysis pools model specifications
that are **causally incompatible**: some control sets identify the
declared causal effect, others condition on mediators or colliders and
identify nothing of the kind. `dagmv` disciplines the multiverse with a
set of **candidate causal graphs (DAGs)** encoding rival assumptions
about the contested controls, and decomposes multiverse disagreement
into **within-DAG** (sampling + specification noise) and **between-DAG**
(structural uncertainty) components — the *structural share* ρ.

## Installation

```r
# development version (repository URL to be finalized)
# remotes::install_github("TODO/dagmv")

# from a local checkout
# R CMD INSTALL pkg/dagmv
```

The core has no dependencies beyond base R (≥ 4.1). `ggplot2` (plots),
`MASS` (negative binomial engine), and `fixest` (panel engine) are
optional.

## Quick start

```r
library(dagmv)

# 1. Encode the disagreement as candidate graphs
g1 <- dag_parse("dag { occ -> union ; occ -> wage ; union -> wage ;
                       educ -> union ; educ -> wage }")
g2 <- dag_parse("dag { union -> occ ; occ -> wage ; union -> wage ;
                       educ -> union ; educ -> wage }")

# 2. What does each world say about each control?
mv_classify(g1, c("occ", "educ"), exposure = "union", outcome = "wage")
mv_classify(g2, c("occ", "educ"), exposure = "union", outcome = "wage")

# 3. Run the multiverse once; map validity per world
fits <- mv_run(data, outcome = "wage", exposure = "union",
               controls = c("occ", "educ"), dags = list(G1 = g1, G2 = g2))

# 4. Decompose: how much disagreement is structural?
mv_decompose(fits)
mv_plot(fits)
```

## What it does

- **DAG core in base R**: dagitty-compatible parser, d-separation via
  moralization, generalized adjustment criterion (Shpitser et al. 2010;
  Perković et al. 2018), forbidden-set computation, latent nodes.
- **Role classification**: each candidate control is *required*,
  *forbidden*, or *optional* under each candidate graph.
- **Fit-once architecture**: `mv_run()` estimates each unique
  specification once; validity is mapped per graph afterwards, so extra
  graphs cost no extra estimation. Engines: `lm`, negative binomial,
  fixed-effects panels (`fixest`).
- **Decomposition**: `mv_decompose()` reports Young-Holsteen metrics
  per graph, the within/between-DAG variance split, and the structural
  share ρ; weight sensitivity via Dirichlet sweeps.

## Correctness

`tests/test-core.R` contains a 16-test battery (back-door, M-bias,
mediator, instrument, collider, latent restrictions, role
classification), each encoding a textbook verdict. Run with:

```r
Rscript pkg/dagmv/tests/test-core.R
```

## Citation

A methods paper and a JOSS software paper are in preparation; see
`inst/CITATION`. Until then, please cite the package by name and
version.

## License

MIT. See `LICENSE`.
