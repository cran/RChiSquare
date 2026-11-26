# Regression tests for the fixes made in version 1.0.4.

test_that("continuous 1D two-sample power forwards n and m to the generator", {
  g <- function(n, m) list(x=rnorm(n), y=rnorm(m, 0.3))
  for (method in c("simulation", "analytic")) {
    z <- chi_power(g, n=50, m=60, nbins=5, type="continuous",
                   dimension="1D", problem="2sample", method=method,
                   B=20, maxProcessor=1, seed=1, verbose=FALSE)
    expect_true(all(is.finite(z$power)))
  }
  # Defaults of the generator do not override explicit sizes.
  h <- function(n=40, m=45) list(x=rnorm(n), y=rnorm(m, 0.3))
  z <- chi_power(h, n=60, m=70, nbins=5, type="continuous", dimension="1D",
                 problem="2sample", method="simulation", B=5,
                 maxProcessor=1, seed=1, verbose=FALSE)
  expect_true(all(is.finite(z$power)))
  # Without n and m, the defaults define the sizes.
  z <- chi_power(h, nbins=4, type="continuous", dimension="1D",
                 problem="2sample", method="simulation", B=5,
                 maxProcessor=1, seed=1, verbose=FALSE)
  expect_true(all(is.finite(z$power)))
})

test_that("unnamed scenario parameters never fall through to n or m", {
  f <- function(n, m, delta) list(n=n, m=m, delta=delta)
  z <- .rcs_call_rxy(f, 0.4, NULL, n=30, m=20, with_sizes=TRUE)
  expect_identical(z, list(n=30, m=20, delta=0.4))
  expect_error(.rcs_call_rxy(function(n, m) list(x=n, y=m), 0.4, NULL,
                             n=30, m=20, with_sizes=TRUE), "no free argument")
  # GOF generators keep n as a scenario slot.
  f1 <- function(n=400, theta=0.5) c(n=n, theta=theta)
  expect_equal(do.call(f1, .rcs_match_generator_args(f1, 200, 0.7)),
               c(n=200, theta=0.7))
})

test_that("analytic two-sample merging uses the test's smaller-sample rule", {
  br <- c(-Inf, -2, -1, 0, 1, 2, Inf)
  q <- c(.02, .14, .34, .34, .14, .02); r <- c(.03, .16, .33, .32, .13, .03)
  n <- 60; m <- 60
  out <- .rcs_merge_pooled(br, n*q, m*r, 5)
  pooled <- out$x + out$y
  expect_true(all(pooled*min(n, m)/(n+m) >= 5))
  expect_identical(length(out$breaks), length(pooled)+1L)
})

test_that("seeded and unseeded simulations leave the caller's RNG intact", {
  old <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old)), add=TRUE)
  RNGkind("Mersenne-Twister")
  set.seed(11)
  before <- .Random.seed
  invisible(chi_power(function() list(x=rnorm(30), y=rnorm(30, .3)),
    n=30, m=30, nbins=4, type="continuous", dimension="1D",
    problem="2sample", method="simulation", B=4, maxProcessor=1,
    seed=9, verbose=FALSE))
  expect_identical(.Random.seed, before)
  expect_identical(RNGkind()[1L], "Mersenne-Twister")
  # Without a seed, results are reproducible after set.seed().
  run <- function() chi_power(function(n) rnorm(n, .3), y=pnorm, n=40,
    nbins=4, type="continuous", dimension="1D", problem="gof",
    method="simulation", B=6, maxProcessor=1, verbose=FALSE)$power
  set.seed(5); a <- run()
  set.seed(5); b <- run()
  expect_identical(a, b)
  expect_identical(RNGkind()[1L], "Mersenne-Twister")
})

test_that("scalar GOF infers n from frequency-table generators", {
  gen <- function() {
    x <- rpois(100, 2)
    cbind(vals=0:12, x=as.numeric(table(factor(x, levels=0:12))))
  }
  z <- chi_power(gen, y=function(k) ppois(k, 2), type="discrete",
                 dimension="1D", problem="gof", method="simulation", B=4,
                 maxProcessor=1, seed=1, verbose=FALSE)
  expect_true(all(is.finite(z$power)))
  expect_equal(.rcs_generated_size(gen()), 100)
  expect_equal(.rcs_generated_size(as.data.frame(gen())), 100)
  expect_equal(.rcs_generated_size(matrix(0, 7, 2)), 7)
})

test_that("pmnull alone selects a goodness-of-fit problem", {
  sup <- as.matrix(expand.grid(0:15, 0:15))
  z <- chi_power(function(n) cbind(rpois(n, 2), rpois(n, 2.3)),
    pmnull=function(z) dpois(z[, 1], 2)*dpois(z[, 2], 2), support=sup,
    n=100, type="discrete", dimension="MD", method="simulation", B=3,
    maxProcessor=1, seed=1, verbose=FALSE)
  expect_identical(attr(z, "chi_dispatch")$problem, "gof")
})

test_that("non-Pearson families default to simulation power", {
  z <- chi_power(function(n) rnorm(n, .3), y=pnorm, n=60, nbins=4,
                 family="likelihood", type="continuous", problem="gof",
                 dimension="1D", B=4, maxProcessor=1, seed=1, verbose=FALSE)
  expect_true(all(z$method=="simulation"))
  expect_error(chi_power(function(n) rnorm(n, .3), y=pnorm, n=60, nbins=4,
                 family="likelihood", method="analytic", type="continuous",
                 problem="gof", dimension="1D"), "Pearson")
})

test_that("fixed-alternative power falls back to Satterthwaite, not normal", {
  null <- .rcs_fixed_alt_power(5, 10, 5, .05)
  expect_equal(null$power, .05)
  expect_identical(null$power_method, "scaled noncentral chi-square")
  wide <- .rcs_fixed_alt_power(5.2, 40, 5, .05)
  expect_false(wide$moment_match_feasible)
  expect_identical(wide$power_method, "scaled central chi-square (Satterthwaite)")
  expect_equal(wide$power, pchisq(qchisq(.95, 5)/(40/(2*5.2)),
                                  2*5.2^2/40, lower.tail=FALSE))
})

test_that("analytic power is near the nominal level under the null", {
  a <- chi_power(function(n) rnorm(n), y=pnorm, n=200, nbins=8,
                 type="continuous", dimension="1D", problem="gof",
                 method="analytic", maxProcessor=1, seed=5, verbose=FALSE)
  expect_true(all(abs(a$power-.05) < .01))
  g <- function() list(x=cbind(rnorm(100), rnorm(100)),
                       y=cbind(rnorm(100), rnorm(100)))
  b <- suppressWarnings(chi_power(g, n=100, m=100, nbins=3, B=30,
                 type="continuous", dimension="MD", problem="2sample",
                 method="analytic", maxProcessor=1, seed=5, verbose=FALSE))
  expect_true(all(b$power < .1))
})

test_that("composite 1D analytic power with known alt_cdf does not depend on one sample", {
  p <- function(z, theta) pnorm(z, theta[1], theta[2])
  q <- function(u, theta) qnorm(u, theta[1], theta[2])
  ph <- function(z) c(mean(z), sd(z))
  pw <- vapply(1:2, function(s) chi_power(function(n) rt(n, 5), y=p,
    qnull=q, phat=ph, alt_cdf=function(z) pt(z, 5), n=200, nbins=6,
    type="continuous", problem="gof", dimension="1D", method="analytic",
    seed=s, verbose=FALSE)$power, numeric(2))
  expect_true(all(abs(pw[, 1]-pw[, 2]) < .02))
})

test_that("simulation sample-size search starts from the analytic estimate", {
  ss <- chi_sample_size(function(n) rnorm(n, .3), y=pnorm, method="simulation",
    B=50, nbins=6, bin_type="EP", type="continuous", problem="gof",
    dimension="1D", maxProcessor=1, n_max=2000)
  ev <- ss$evaluations
  expect_true(ss$reached)
  expect_lte(sum(ev$stage=="simulation"), 8L)
  # Without analytic power (non-Pearson family) simulation still runs.
  ss2 <- chi_sample_size(function(n) rnorm(n, .3), y=pnorm, method="simulation",
    B=30, nbins=5, bin_type="EP", family="likelihood", type="continuous",
    problem="gof", dimension="1D", maxProcessor=1, n_max=500)
  expect_true(is.na(ss2$analytic_n))
  expect_true(any(ss2$evaluations$stage=="simulation"))
})

test_that("custom bins accept Range=NULL", {
  set.seed(1)
  z <- test_cont_1D_gof(rnorm(60), pnorm, bins=c(-Inf, -1, 0, 1, Inf), Range=NULL)
  expect_true(all(is.finite(z[, "statistic"])))
  z <- test_cont_1D_2sample(rnorm(60), rnorm(60), bins=c(-Inf, 0, Inf), Range=NULL)
  expect_true(all(is.finite(z[, "statistic"])))
})
