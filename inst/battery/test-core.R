# Plain-R correctness tests for the dagmv core (no testthat dependency).
# With the package installed, run:
#   Rscript -e 'source(system.file("battery", "test-core.R", package = "dagmv"))'
# The testthat suite (tests/testthat/test-core.R) re-executes this file.

library(dagmv)
ok <- function(cond, msg) { stopifnot(cond); cat("PASS:", msg, "\n") }

# 1. Classic back-door
g1 <- dag_parse("dag { Z -> X ; Z -> Y ; X -> Y }")
ok(adjustment_valid(g1, "Z", "X", "Y"),  "back-door: {Z} valid")
ok(!adjustment_valid(g1, character(0), "X", "Y"), "back-door: {} invalid")

# 2. M-bias: conditioning on the collider opens the path
g2 <- dag_parse("dag { U1 [latent] ; U2 [latent] ;
                       U1 -> Z ; U2 -> Z ; U1 -> X ; U2 -> Y ; X -> Y }")
ok(adjustment_valid(g2, character(0), "X", "Y"), "M-bias: {} valid")
ok(!adjustment_valid(g2, "Z", "X", "Y"),         "M-bias: {Z} invalid")

# 3. Mediator is forbidden for the total effect
g3 <- dag_parse("dag { X -> M ; M -> Y ; X -> Y }")
ok("M" %in% forbidden_set(g3, "X", "Y"), "mediator in forbidden set")
ok(!adjustment_valid(g3, "M", "X", "Y"), "mediator: {M} invalid")
ok(adjustment_valid(g3, character(0), "X", "Y"), "mediator: {} valid")

# 4. Instrument passes the adjustment criterion (validity, not efficiency)
g4 <- dag_parse("dag { I -> X ; Z -> X ; Z -> Y ; X -> Y }")
ok(adjustment_valid(g4, c("Z"), "X", "Y"),      "IV case: {Z} valid")
ok(adjustment_valid(g4, c("Z", "I"), "X", "Y"), "IV case: {Z,I} valid")
ok(!adjustment_valid(g4, "I", "X", "Y"),        "IV case: {I} alone invalid")

# 5. d-separation sanity: collider
g5 <- dag_parse("dag { X -> C ; Y -> C }")
ok(dag_dsep(g5, "X", "Y", character(0)), "collider: X indep Y")
ok(!dag_dsep(g5, "X", "Y", "C"),         "collider: X dep Y | C")

# 6. Latents cannot be adjusted for
ok(!adjustment_valid(g2, "U1", "X", "Y"), "latent not adjustable")

# 7. Role classification on a five-node graph
g7 <- dag_parse("dag { Z1 -> X ; Z1 -> Y ; Z2 -> Y ; Z5 -> X ; X -> Y }")
cl <- mv_classify(g7, c("Z1", "Z2", "Z5"), "X", "Y")
ok(cl$role[cl$control == "Z1"] == "required", "Z1 classified required")
ok(cl$role[cl$control == "Z2"] == "optional", "Z2 classified optional")
ok(cl$role[cl$control == "Z5"] == "optional", "Z5 classified optional")

cat("\nAll core tests passed.\n")
