# testthat wrapper around the plain-R correctness battery shipped in
# inst/battery/test-core.R, which remains runnable on its own with Rscript.

test_that("core correctness battery passes", {
  env <- new.env()
  # run the standalone battery; it stop()s on any failure
  expect_no_error(
    sys.source(system.file("battery", "test-core.R", package = "dagmv"),
               envir = env)
  )
})
