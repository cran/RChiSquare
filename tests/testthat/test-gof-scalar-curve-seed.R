test_that("scalar and single-point GOF curves share their reference RNG stream", {
  gen <- function(n=400) stats::rt(n,df=5)*sqrt(3/5)
  pn <- function(z,theta) stats::pnorm(z,theta[1L],theta[2L])
  qn <- function(u,theta) stats::qnorm(u,theta[1L],theta[2L])
  fit <- function(z) c(mean=mean(z),sd=stats::sd(z))
  pa <- function(z) stats::pt(z/sqrt(3/5),df=5)
  a <- chi_power(rxy=gen,pnull=pn,qnull=qn,phat=fit,alt_cdf=pa,
                 nbins=10,seed=202,maxProcessor=1)
  b <- chi_power(rxy=gen,par1=400,pnull=pn,qnull=qn,phat=fit,
                 alt_cdf=pa,nbins=10,seed=202,maxProcessor=1)
  expect_equal(a$power,b$results[[1L]]$power,tolerance=1e-12)
  expect_equal(a$power_normal,b$results[[1L]]$power_normal,tolerance=1e-12)
})
