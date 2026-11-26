testthat::test_that("continuous 1D GOF exposes independently optimized ES and EP parameters", {
  set.seed(913)
  x <- stats::rnorm(100, 2)
  fit <- RChiSquare:::test_cont_1D_gof(
    x, pnull=function(z, theta) stats::pnorm(z, theta),
    phat=function(z) mean(z), nbins=7)
  params <- attr(fit, "parameters")
  testthat::expect_named(params, c("ES", "EP"))
  testthat::expect_true(all(vapply(params, function(z) is.numeric(z) && length(z)==1L && is.finite(z), logical(1))))
  testthat::expect_identical(rownames(fit), c("ES", "EP"))
  testthat::expect_true(!is.null(attr(fit, "breaks")))
})

testthat::test_that("discrete 1D GOF retains estimate and adds parameters alias", {
  set.seed(914)
  x <- stats::rpois(100, 3)
  fit <- RChiSquare:::test_disc_1D_gof(
    x, pnull=function(z, theta) stats::ppois(z, theta),
    phat=function(z) mean(z))
  testthat::expect_identical(attr(fit, "parameters"), attr(fit, "estimate"))
  testthat::expect_true(is.finite(attr(fit, "parameters")))
  testthat::expect_true(!is.null(attr(fit, "cells")))
})
