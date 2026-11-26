testthat::test_that("analytic parallel regression", {
  # Analytic reference parallelism smoke tests (run with an installed package).
  # Force the parallel path even for small B; results are reproducible by seed.
  rxy <- function(a=0,b=0) list(x=rnorm(40), y=rnorm(50,a))
  a <- RChiSquare:::power_cont_1D_2sample(rxy,40,50,nbins=5,method="analytic",B=40,
                              maxProcessor=1,seed=123)
  b <- RChiSquare:::power_cont_1D_2sample(rxy,40,50,nbins=5,method="analytic",B=40,
                              maxProcessor=2,seed=123)
  testthat::expect_equal(a$power, b$power)

})
