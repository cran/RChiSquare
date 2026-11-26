testthat::test_that("gof both regression", {
  # GOF method="both" returns the analytic approximations and Monte Carlo power.
  set.seed(42)
  a <- RChiSquare:::power_cont_1D_gof(pnorm,qnorm,function(n) rnorm(n,0.3),n=80,
    nbins=3:4,alt_cdf=function(x) pnorm(x,0.3),method="both",B=8,maxProcessor=1)
  testthat::expect_true(is.matrix(a))
  testthat::expect_identical(dim(a), c(2L, 6L))
  testthat::expect_identical(colnames(a), c("ES_normal","EP_normal","ES_scaled_ncx2",
      "EP_scaled_ncx2","ES_simulation","EP_simulation"))
  testthat::expect_true(is.list(attr(a,"details")))

})
