# testthat wrapper around the original correctness battery.
# The canonical battery (tests/test-core.R) remains runnable standalone
# via Rscript; this file re-executes it under testthat so that
# R CMD check and CI report granular failures.

test_that("core correctness battery passes", {
  env <- new.env()
  # run the standalone battery; it stop()s on any failure
  expect_no_error(
    sys.source(system.file("battery", "test-core.R", package = "dagmv"),
               envir = env)
  )
})
