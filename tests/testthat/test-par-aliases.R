test_that("par1 and par2 reject conflicting legacy aliases", {
  expect_error(RChiSquare::chi_power(function(n) rnorm(n), par1=1, xparam=2),
               "Specify par1 or xparam")
  expect_error(RChiSquare::chi_power(function(n) rnorm(n), par2=1, yparam=2),
               "Specify par2 or yparam")
})

test_that("parameter-driven GOF power infers sample size", {
  ans <- RChiSquare::chi_power(
    rxy=function(mu,n) rnorm(n,mu),
    par1=c(0.1,0.2), par2=c(30,40),
    y=function(z) pnorm(z),
    type="continuous",dimension="1D",problem="gof",
    method="simulation", B=3, nbins=4, maxProcessor=1,seed=11)
  expect_s3_class(ans, "RChiSquare_power_curve")
  expect_equal(nrow(ans$power), 2L)
  expect_length(ans$results, 2L)
  expect_equal(ans$yparam, c(30, 40))
})
