# Regression cases for the admissibility engine (generalized adjustment
# criterion; Shpitser, VanderWeele & Robins 2010; Perkovic et al. 2018).
# Each case encodes a verdict from the graphical-identification literature.

valid_family <- function(g, controls, x = g$exposure, y = g$outcome) {
  sp <- mv_specs(g, controls, x, y)
  sp$spec[sp$valid]
}

test_that("back-door adjustment: {Z} valid, {} invalid", {
  g <- dag_parse("dag { Z -> X ; Z -> Y ; X -> Y }")
  expect_true(adjustment_valid(g, "Z", "X", "Y"))
  expect_false(adjustment_valid(g, character(0), "X", "Y"))
  expect_setequal(forbidden_set(g, "X", "Y"), c("X", "Y"))
  cl <- mv_classify(g, "Z", "X", "Y")
  expect_identical(cl$role, "required")
  expect_true(attr(cl, "identified"))
})

test_that("M-bias: {} valid, {M} invalid (collider between latent causes)", {
  g <- dag_parse("dag { U1 [latent] ; U2 [latent] ;
                       U1 -> M ; U2 -> M ; U1 -> X ; U2 -> Y ; X -> Y }")
  expect_true(adjustment_valid(g, character(0), "X", "Y"))
  expect_false(adjustment_valid(g, "M", "X", "Y"))
  expect_false(adjustment_valid(g, "U1", "X", "Y"))        # latent: never adjustable
  expect_identical(mv_classify(g, "M", "X", "Y")$role, "forbidden")

  # with the M-structure's parents observed, M becomes admissible together with one of them
  g2 <- dag_parse("dag { A -> M ; B -> M ; A -> X ; B -> Y ; X -> Y }")
  expect_true(adjustment_valid(g2, character(0), "X", "Y"))
  expect_false(adjustment_valid(g2, "M", "X", "Y"))
  expect_true(adjustment_valid(g2, c("M", "A"), "X", "Y"))
  expect_true(adjustment_valid(g2, c("M", "B"), "X", "Y"))
  expect_identical(mv_classify(g2, c("M", "A", "B"), "X", "Y")$role,
                   c("optional", "optional", "optional"))
})

test_that("mediator: {} valid, {M} forbidden", {
  g <- dag_parse("dag { X -> M ; M -> Y ; X -> Y }")
  expect_true("M" %in% forbidden_set(g, "X", "Y"))
  expect_true(adjustment_valid(g, character(0), "X", "Y"))
  expect_false(adjustment_valid(g, "M", "X", "Y"))
  expect_identical(mv_classify(g, "M", "X", "Y")$role, "forbidden")
  # descendant of a mediator is forbidden too
  g2 <- dag_parse("dag { X -> M ; M -> Y ; M -> D }")
  expect_setequal(forbidden_set(g2, "X", "Y"), c("M", "Y", "D", "X"))
  expect_false(adjustment_valid(g2, "D", "X", "Y"))
})

test_that("instrument: {} and {Z} both valid; Z is optional", {
  g <- dag_parse("dag { Z -> X ; X -> Y }")
  expect_true(adjustment_valid(g, character(0), "X", "Y"))
  expect_true(adjustment_valid(g, "Z", "X", "Y"))
  expect_identical(mv_classify(g, "Z", "X", "Y")$role, "optional")
  # instrument plus a confounder: the confounder is required, the instrument optional
  g2 <- dag_parse("dag { I -> X ; Z -> X ; Z -> Y ; X -> Y }")
  cl <- mv_classify(g2, c("I", "Z"), "X", "Y")
  expect_identical(cl$role[cl$control == "I"], "optional")
  expect_identical(cl$role[cl$control == "Z"], "required")
  expect_false(adjustment_valid(g2, "I", "X", "Y"))
})

test_that("descendant of X off the causal path is not forbidden (Perkovic et al. 2018)", {
  # X -> Y, X -> Z: cn = {Y}, forb = de(cn) u {X} = {X, Y}; Z is admissible
  g <- dag_parse("dag { X -> Y ; X -> Z }")
  expect_setequal(forbidden_set(g, "X", "Y"), c("X", "Y"))
  expect_false("Z" %in% forbidden_set(g, "X", "Y"))
  expect_true(adjustment_valid(g, "Z", "X", "Y"))
  expect_true(adjustment_valid(g, character(0), "X", "Y"))
  expect_identical(mv_classify(g, "Z", "X", "Y")$role, "optional")
  # ... but a descendant of X that is a collider with Y is not
  g2 <- dag_parse("dag { X -> Y ; X -> Z ; Y -> Z }")
  expect_false(adjustment_valid(g2, "Z", "X", "Y"))
})

test_that("collider on X and Y: {C} invalid, {} valid; C forbidden", {
  g <- dag_parse("dag { X -> C ; Y -> C ; X -> Y }")
  expect_true(dag_dsep(dag_parse("dag { X -> C ; Y -> C }"), "X", "Y"))
  expect_false(dag_dsep(dag_parse("dag { X -> C ; Y -> C }"), "X", "Y", "C"))
  expect_true(adjustment_valid(g, character(0), "X", "Y"))
  expect_false(adjustment_valid(g, "C", "X", "Y"))
  expect_identical(mv_classify(g, "C", "X", "Y")$role, "forbidden")
  # descendant of the collider is equally bad
  g2 <- dag_parse("dag { X -> C ; Y -> C ; C -> D ; X -> Y }")
  expect_false(adjustment_valid(g2, "D", "X", "Y"))
})

test_that("latent confounding: no valid set; mv_classify flags 'not identified'", {
  g <- dag_parse("dag { U [latent] ; U -> X ; U -> Y ; X -> Y ; Z -> Y }")
  expect_false(adjustment_valid(g, character(0), "X", "Y"))
  expect_false(adjustment_valid(g, "Z", "X", "Y"))
  expect_false(adjustment_valid(g, "U", "X", "Y"))
  sp <- mv_specs(g, "Z", "X", "Y")
  expect_false(any(sp$valid))
  cl <- mv_classify(g, "Z", "X", "Y")
  expect_identical(cl$role, "not identified")
  expect_false(attr(cl, "identified"))
  expect_identical(attr(cl, "n_valid"), 0L)
  expect_identical(names(cl), c("control", "role"))
  expect_error(mv_classify(g, "Z", "X", "Y", on_unidentified = "error"),
               "No valid adjustment set")
  # a proxy of U does not restore identification
  g2 <- dag_parse("dag { U [latent] ; U -> X ; U -> Y ; U -> P ; X -> Y }")
  expect_false(attr(mv_classify(g2, "P", "X", "Y"), "identified"))
})

test_that("role-label counterexample: same roles, different admissible families", {
  # G0: Z1, Z2 are precision variables; G1: Z2 confounds through Z1
  g0 <- dag_parse("dag { A -> Y ; Z1 -> Y ; Z2 -> Y }")
  g1 <- dag_parse("dag { Z2 -> Z1 ; Z1 -> A ; Z2 -> Y ; A -> Y }")
  ctrl <- c("Z1", "Z2")
  r0 <- mv_classify(g0, ctrl, "A", "Y")
  r1 <- mv_classify(g1, ctrl, "A", "Y")
  expect_identical(r0$role, c("optional", "optional"))
  expect_identical(r1$role, c("optional", "optional"))
  expect_identical(r0$role, r1$role)                      # labels coincide ...
  f0 <- valid_family(g0, ctrl, "A", "Y")
  f1 <- valid_family(g1, ctrl, "A", "Y")
  expect_false(setequal(f0, f1))                          # ... families differ
  expect_true("" %in% f0)                                 # {} valid in G0 only
  expect_false("" %in% f1)
  expect_setequal(f0, c("", "Z1", "Z2", "Z1;Z2"))
  expect_setequal(f1, c("Z1", "Z2", "Z1;Z2"))
  expect_true(adjustment_valid(g0, character(0), "A", "Y"))
  expect_false(adjustment_valid(g1, character(0), "A", "Y"))
})

test_that("latent common cause with a contaminated proxy: G* -> E, Y, R; E -> R; Y -> R; pool {R} is not identified", {
  g <- dag_parse("dag { gstar [latent] ; gstar -> E ; gstar -> Y ; gstar -> R ;
                       E -> R ; Y -> R ; E -> Y }")
  expect_false(adjustment_valid(g, character(0), "E", "Y"))
  expect_false(adjustment_valid(g, "R", "E", "Y"))
  expect_true("R" %in% forbidden_set(g, "E", "Y"))
  cl <- mv_classify(g, "R", "E", "Y")
  expect_false(attr(cl, "identified"))
  expect_identical(cl$role, "not identified")
  # an uncontaminated but noisy proxy (G* -> R only) still does not identify:
  # conditioning on a child of the confounder leaves E <- G* -> Y open
  g2 <- dag_parse("dag { gstar [latent] ; gstar -> E ; gstar -> Y ; gstar -> R ; E -> Y }")
  expect_false(adjustment_valid(g2, character(0), "E", "Y"))
  expect_false(adjustment_valid(g2, "R", "E", "Y"))
  expect_false(attr(mv_classify(g2, "R", "E", "Y"), "identified"))
  # identification needs the report to stand in for G* itself (R -> E, R -> Y)
  g3 <- dag_parse("dag { R -> E ; R -> Y ; E -> Y }")
  expect_true(adjustment_valid(g3, "R", "E", "Y"))
  expect_identical(mv_classify(g3, "R", "E", "Y")$role, "required")
})

test_that("adjustment_valid rejects nonsensical sets and missing exposure/outcome", {
  g <- dag_parse("dag { Z -> X ; Z -> Y ; X -> Y }")
  expect_false(adjustment_valid(g, "X", "X", "Y"))
  expect_false(adjustment_valid(g, "Y", "X", "Y"))
  expect_false(adjustment_valid(g, "nonexistent", "X", "Y"))
  expect_error(mv_specs(g, "nonexistent", "X", "Y"), "not in the DAG")
  expect_error(mv_classify(g, c("Z", "X"), "X", "Y"), "must not contain the exposure")
  expect_error(mv_specs(g, c("Z", "Z"), "X", "Y"), "duplicated")
  expect_error(dag_dsep(g, "X", "Q"), "not in the DAG")
  expect_error(adjustment_valid(g, "Z"), "exposure")
  expect_error(adjustment_valid(g, "Z", "X"), "outcome")
  expect_error(adjustment_valid(g, "Z", "Q", "Y"), "not a node")
  expect_error(adjustment_valid(g, "Z", "X", "X"), "must differ")
  expect_true(adjustment_valid(g, NULL, "X", "Y") == FALSE)   # NULL == empty set
})

test_that("mv_specs enumerates 2^J subsets with validity", {
  g <- dag_parse("dag { Z -> X ; Z -> Y ; X -> M -> Y }")
  sp <- mv_specs(g, c("Z", "M"), "X", "Y")
  expect_equal(nrow(sp), 4)
  expect_identical(sp$spec, c("", "Z", "M", "Z;M"))
  expect_identical(sp$k, c(0L, 1L, 1L, 2L))
  expect_identical(sp$valid, c(FALSE, TRUE, FALSE, FALSE))
  sp0 <- mv_specs(g, character(0), "X", "Y")
  expect_equal(nrow(sp0), 1); expect_false(sp0$valid)
})

test_that("dag_dsep requires two different nodes outside the conditioning set", {
  # d-separation is defined for disjoint sets; before 0.1.4, dag_dsep(g, "A", "A")
  # returned TRUE and a set containing x or y was accepted
  g <- dag_parse("dag { A -> B ; B -> C }")
  expect_error(dag_dsep(g, "A", "A"), "different nodes")
  expect_error(dag_dsep(g, "A", "C", c("B", "A")), "must not contain")
  expect_error(dag_dsep(g, c("A", "B"), "C"), "single node names")
  expect_false(dag_dsep(g, "A", "C"))
  expect_true(dag_dsep(g, "A", "C", "B"))
})
