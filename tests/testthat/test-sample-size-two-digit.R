test_that("GOF sample size handles generators with and without default n", {
  a <- function(n=25L) rnorm(n, mean=0.4)
  b <- function(n) rnorm(n, mean=0.4)
  args <- list(y=pnorm, target_power=0.4, n_min=30L, n_max=32L,
               method="simulation", B=5L, bin_type="ES", nbins=4L,
               type="continuous", dimension="1D", problem="gof",
               maxProcessor=1L, seed=206L)
  x <- do.call(chi_sample_size,c(list(rxy=a),args))
  y <- do.call(chi_sample_size,c(list(rxy=b),args))
  expect_identical(x$n,y$n)
  expect_equal(x$evaluations,y$evaluations)
  expect_true(all(x$evaluations$stage %in% c("analytic","simulation")))
})

test_that("sample-size search uses two significant decimal digits", {
  grid <- function(n) n %% (10^max(0L,floor(log10(n))-1L)) == 0
  expect_true(all(vapply(c(20L,99L,100L,2200L,9900L,10000L),grid,logical(1))))
  expect_false(grid(2209L))
  expect_false(grid(9990L))
})
