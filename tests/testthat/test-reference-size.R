# Analytic power sizes its reference data automatically; B is used only by
# simulation.

test_that("analytic power does not depend on B in any routine", {
  same <- function(...) {
    a <- suppressWarnings(chi_power(..., B=7, cores=1, seed=11, verbose=FALSE))
    b <- suppressWarnings(chi_power(..., B=1234, cores=1, seed=11, verbose=FALSE))
    expect_equal(a$power, b$power)
  }
  same(function(n) rnorm(n, 0.3), "pnorm", n=60, nbins=5)
  same(function(n, m) list(x=rnorm(n), y=rnorm(m, 0.3)), n=60, m=60, nbins=5)
  same(function(n) rpois(n, 2.4), "ppois", lambda=2, n=60)
  same(function(n, m) list(x=rbinom(n, 4, .5), y=rbinom(m, 4, .6)), n=80, m=80,
       type="discrete")
  same(function(n) cbind(rnorm(n, .2), rnorm(n)), function(z) prod(pnorm(z)),
       n=150, nbins=c(3, 3))
  same(function(n, m) list(x=cbind(rnorm(n), rnorm(n)), y=cbind(rnorm(m, .3), rnorm(m))),
       n=150, m=150, nbins=c(3, 3))
  same(function(n) cbind(rbinom(n, 2, .5), rbinom(n, 2, .6)),
       function(z) prod(pbinom(z, 2, .5)), n=150, type="discrete")
  same(function(n, m) list(x=cbind(rbinom(n, 2, .5), rbinom(n, 2, .5)),
                           y=cbind(rbinom(m, 2, .6), rbinom(m, 2, .5))),
       n=150, m=150, type="discrete")
})

test_that("reference streams are reproducible and independent of their length", {
  s1 <- .rcs_reference_stream(function(b) runif(3), seed=5)
  s2 <- .rcs_reference_stream(function(b) runif(3), seed=5)
  a <- s1$get(4)
  b <- s2$get(2); b <- s2$get(4)
  expect_identical(a, b)
  old <- RNGkind()
  set.seed(1); before <- .Random.seed
  invisible(.rcs_reference_stream(function(b) rnorm(2), seed=3)$get(3))
  expect_identical(.Random.seed, before)
  expect_identical(RNGkind(), old)
})

test_that("reference size follows the cell-variance rule", {
  ctl <- .rcs_reference_control()
  # Unknown variance: the worst case q = 1/2.
  expect_equal(.rcs_reference_target(0), ceiling(1.25*0.25/ctl$acc^2) + 1)
  expect_equal(.rcs_reference_target(0.001), ctl$M0)
  expect_equal(.rcs_reference_target(0.1), ceiling(1.25*0.1/ctl$acc^2) + 1)
})

test_that("automatic analytic power is calibrated under the null", {
  p <- suppressWarnings(chi_power(function(n, m) list(x=rnorm(n), y=rnorm(m)),
                                  n=100, m=100, nbins=5, cores=1, seed=3))
  expect_true(all(abs(p$power - 0.05) < 0.005))
  p <- suppressWarnings(chi_power(function(n, m) list(x=rbinom(n, 4, .5), y=rbinom(m, 4, .5)),
                                  n=150, m=150, type="discrete", cores=1, seed=3))
  expect_true(abs(p$power - 0.05) < 0.005)
})
