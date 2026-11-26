test_that("analytic GOF reference sizing ignores B", {
  set.seed(991)
  calls <- 0L
  generator <- function(n) {
    calls <<- calls + 1L
    rnorm(n, mean=0.2)
  }
  args <- list(pnull=pnorm, ralt=generator, n=200L, nbins=10L,
               method="analytic", maxProcessor=1L, seed=991L)
  set.seed(100)
  a <- do.call(power_cont_1D_gof, c(args, list(B=1L)))
  first_calls <- calls
  calls <- 0L
  set.seed(100)
  b <- do.call(power_cont_1D_gof, c(args, list(B=999L)))
  expect_equal(a, b)
  expect_identical(calls, first_calls)
  expect_gt(first_calls, 1L)
})

test_that("analytic GOF with known alternative does not use B", {
  generator <- function(n) rnorm(n, mean=0.2)
  args <- list(pnull=pnorm, ralt=generator, alt_cdf=function(x) pnorm(x,0.2),
               n=200L, nbins=6L, method="analytic", maxProcessor=1L)
  set.seed(102)
  a <- do.call(power_cont_1D_gof, c(args,list(B=1L)))
  set.seed(102)
  b <- do.call(power_cont_1D_gof, c(args,list(B=500L)))
  expect_equal(a,b)
})
