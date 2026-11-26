testthat::test_that("compare power regression", {
  # Smoke tests for missing n/m inference and common comparison plotting data.
  rxy <- function(a=0,b=0) list(x=rnorm(30),y=rnorm(40,a))
  a <- RChiSquare:::power_cont_1D_2sample(rxy,nbins=4,xparam=c(0,0.2),
                               yparam=c(0,0),method="both",B=12,maxProcessor=1,seed=42)
  testthat::expect_equal(nrow(a$power), 2L)
  testthat::expect_equal(ncol(a$power), 6L)
  testthat::expect_true(grepl("x=", rownames(a$power)[1L], fixed=TRUE))
  c <- RChiSquare::compare_power(RChiSquare:::power_cont_1D_2sample,rxy=rxy,nbins=4,
                     xparam=c(0,0.2),yparam=c(0,0),B=12,maxProcessor=1,seed=42,plot=FALSE)
  testthat::expect_s3_class(c, "RChiSquare_power_comparison")
  testthat::expect_true(all(c("normal","scaled_ncx2","simulation") %in% c$plot_data$method))

})

test_that("compare_power handles GOF power curves through chi_power", {
  z <- compare_power(chi_power, rxy=function(n, mu) rnorm(n, mu), y="pnorm",
                     alt_cdf=function(z, mu) pnorm(z, mu), par1=c(0, .3),
                     n=60, nbins=5, B=20, cores=1, seed=1, plot=FALSE, verbose=FALSE)
  expect_s3_class(z, "RChiSquare_power_comparison")
  expect_setequal(unique(z$plot_data$x), c(0, .3))
  a <- z$plot_data[z$plot_data$method=="analytic" & z$plot_data$x==0, "power"]
  expect_true(all(abs(a - 0.05) < 1e-6))
})
