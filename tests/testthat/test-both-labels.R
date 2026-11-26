testthat::test_that("both labels regression", {
  # Run with the package loaded.
  rxy <- function(a=0,b=0) list(x=rnorm(40,a),y=rnorm(50,b))
  z <- RChiSquare:::power_cont_1D_2sample(rxy,40,50,nbins=5,
    xparam=c(0,0.1,0.2),yparam=c(0,0.02,0.04),
    method="both",B=12,maxProcessor=1,seed=42)
  testthat::expect_true(is.matrix(z$power))
  testthat::expect_identical(dim(z$power), c(3L, 6L))
  testthat::expect_identical(colnames(z$power), c("ES_normal","EP_normal",
    "ES_scaled_ncx2","EP_scaled_ncx2","ES_simulation","EP_simulation"))
  testthat::expect_identical(rownames(z$power), c("x=0.0, y=0.00",
    "x=0.1, y=0.02","x=0.2, y=0.04"))

})
