test_that("formatted summaries preserve original results", {
  x <- stats::rnorm(60)
  z <- RChiSquare::chi_test(x=x, y=function(t) stats::pnorm(t),
                           type="continuous", dimension="1D",problem="gof",nbins=5)
  expect_s3_class(z,"RChiSquare_test")
  expect_output(summary(z),"goodness-of-fit test")
  expect_output(summary(z),"p.value")
  expect_false(grepl("reject", paste(capture.output(summary(z)), collapse="\n"), fixed=TRUE))
})

test_that("GOF power accepts vector alternative parameters", {
  z <- RChiSquare::chi_power(
    rxy=function(n,df=5) stats::rt(n,df),
    y=function(x,p) stats::pnorm(x,p),
    n=40, nbins=5, type="continuous",dimension="1D",problem="gof",
    phat=mean, qnull=function(p,mu) stats::qnorm(p,mu),
    alt_cdf=function(x,df=5) stats::pt(x,df),
    xparam=c(5,10), method="analytic",B=10,maxProcessor=1,verbose=FALSE)
  expect_s3_class(z,"RChiSquare_power_curve")
  expect_length(z$results,2)
  expect_output(summary(z),"power curve")
})


test_that("GOF curve forwards explicit n to a generator with required n", {
  z <- chi_power(
    rxy=function(n, df=5) stats::rt(n, df),
    y=function(x, p) stats::pnorm(x, p),
    n=40, nbins=5, type="continuous", dimension="1D", problem="gof",
    phat=mean, qnull=function(p, mu) stats::qnorm(p, mu),
    alt_cdf=function(x, df=5) stats::pt(x, df),
    xparam=c(5, 10), method="analytic", B=10, maxProcessor=1, verbose=FALSE)
  expect_s3_class(z, "RChiSquare_power_curve")
  expect_length(z$results, 2L)
})
