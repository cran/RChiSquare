

test_that("analytic sample-size search is reproducible and preserves RNG", {
  r <- function(n) rnorm(n, mean=0.4)
  set.seed(321)
  before <- .Random.seed
  args <- list(rxy=r, y=pnorm, target_power=0.4,
               n_min=30L, n_max=32L, method="analytic", B=5L,
               bin_type="ES", nbins=4L, type="continuous",
               dimension="1D", problem="gof", maxProcessor=1L,
               seed=206L)
  a <- do.call(chi_sample_size, args)
  expect_identical(.Random.seed, before)
  args$B <- 50L
  b <- do.call(chi_sample_size, args)
  expect_equal(a$evaluations, b$evaluations)
})
