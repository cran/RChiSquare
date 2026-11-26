testthat::test_that("GOF chi_power infers size for all four data types", {
  set.seed(1901)
  examples <- list(
    list(gen=function(n=60) rnorm(n,0.3), null=pnorm, type="continuous",dim="1D"),
    list(gen=function(n=60) cbind(rnorm(n,0.3),rnorm(n)),
         null=function(z) prod(pnorm(z)),type="continuous",dim="MD"),
    list(gen=function(n=60) rpois(n,2.4),null=function(z) ppois(z,2),
         type="discrete",dim="1D"),
    list(gen=function(n=60) cbind(rpois(n,2.4),rpois(n,2)),
         null=function(z) prod(ppois(z,c(2,2))),type="discrete",dim="MD")
  )
  for (item in examples) {
    ans <- RChiSquare::chi_power(item$gen,y=item$null,
      type=item$type,dimension=item$dim,problem="gof",
      method="simulation",B=2,maxProcessor=1,seed=10)
    testthat::expect_true(is.data.frame(ans))
    testthat::expect_true(all(is.finite(ans$power)))
  }
})

testthat::test_that("GOF scenario parameters can control sample size", {
  ans <- RChiSquare::chi_power(function(size,mu) rnorm(size,mu),
    y=pnorm,par1=c(50,60),par2=0.2,type="continuous",dimension="1D",
    problem="gof",method="simulation",B=2,nbins=4,maxProcessor=1)
  testthat::expect_s3_class(ans, "RChiSquare_power_curve")
  testthat::expect_length(ans$results, 2L)
  testthat::expect_true(all(vapply(ans$results, is.data.frame, logical(1))))
  testthat::expect_true(all(is.finite(ans$power)))
  testthat::expect_error(RChiSquare::chi_power(function(n=40) rnorm(n),
    y=pnorm,n=40,problem="gof"),"omit n and m")
  testthat::expect_false("n" %in% names(formals(RChiSquare::chi_power)))
  testthat::expect_false("m" %in% names(formals(RChiSquare::chi_power)))
})

testthat::test_that("GOF generators must preserve inferred size", {
  i <- 0L
  gen <- function() { i <<- i+1L; rnorm(40+i) }
  testthat::expect_error(RChiSquare::chi_power(gen,y=pnorm,
    type="continuous",dimension="1D",problem="gof",nbins=4,
    method="simulation",B=2,maxProcessor=1),"different sample size")
})
