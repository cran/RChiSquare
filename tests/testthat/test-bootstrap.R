# Parametric bootstrap p-values for goodness-of-fit tests.

test_that("bootstrap p-values work for every goodness-of-fit routine", {
  set.seed(1)
  ok <- function(r, B) {
    p <- unclass(r)
    p <- if (is.matrix(p)) p[, "p.value"] else p[["p.value"]]
    expect_true(all(p > 0 & p <= 1))
    expect_true(all((p*(B+1)) %% 1 < 1e-8 | (p*(B+1)) %% 1 > 1-1e-8))
    expect_identical(attr(r, "p.method"), "bootstrap")
    expect_false(is.null(attr(r, "asymptotic_p")))
  }
  x <- rnorm(80)
  ok(chi_test(x, "pnorm", phat=c("mean", "sd"), nbins=6, p_method="bootstrap", B=19, seed=1), 19)
  ok(chi_test(x, function(z) pnorm(z), nbins=6, p_method="bootstrap", B=19, seed=1), 19)
  ok(chi_test(rpois(80, 2), "ppois", phat="lambda", p_method="bootstrap", B=19, seed=1), 19)
  ok(chi_test(rpois(80, 2), function(z) ppois(z, 2), type="discrete",
              p_method="bootstrap", B=19, seed=1), 19)
  ok(chi_test(sample(c("a", "b", "c"), 60, TRUE), p=c(a=.5, b=.3, c=.2),
              p_method="bootstrap", B=19, seed=1), 19)
  w <- cbind(rnorm(150), rnorm(150))
  ok(chi_test(w, function(u) pnorm(u[1])*pnorm(u[2]), nbins=c(3, 3),
              rnull=function(n) cbind(rnorm(n), rnorm(n)),
              p_method="bootstrap", B=19, seed=1), 19)
  s <- as.matrix(expand.grid(0:12, 0:12))
  ok(chi_test(cbind(rpois(120, 2), rpois(120, 2)),
              pmnull=function(v) dpois(v[, 1], 2)*dpois(v[, 2], 2), support=s,
              p_method="bootstrap", B=19, seed=1), 19)
})

test_that("bootstrap results are reproducible and keep the asymptotic p-value", {
  set.seed(2); x <- rnorm(60)
  a <- chi_test(x, "pnorm", nbins=5, p_method="bootstrap", B=29, seed=4)
  b <- chi_test(x, "pnorm", nbins=5, p_method="bootstrap", B=29, seed=4)
  expect_identical(unclass(a)[, "p.value"], unclass(b)[, "p.value"])
  expect_equal(attr(a, "asymptotic_p"),
               unclass(chi_test(x, "pnorm", nbins=5))[, "p.value"])
  expect_true(any(grepl("bootstrap", capture.output(print(a)))))
  expect_match(as_htest(a, "EP")$method, "bootstrap")
})

test_that("a fully specified bootstrap agrees with simulation of the statistic", {
  # Under the null the bootstrap p-value of the observed statistic equals
  # the proportion of null statistics at least as large.
  set.seed(3); x <- rnorm(100)
  r <- chi_test(x, "pnorm", nbins=6, partition="EP", p_method="bootstrap", B=99, seed=7)
  sims <- attr(r, "bootstrap_statistics")[, 1]
  expect_equal(unclass(r)[1, "p.value"],
               (1 + sum(sims >= unclass(r)[1, "statistic"]))/(1 + length(sims)))
})

test_that("bootstrap needs a sampler and is not for two-sample tests", {
  w <- cbind(rnorm(50), rnorm(50))
  expect_error(chi_test(w, function(u) pnorm(u[1])*pnorm(u[2]), nbins=c(2, 2),
                        p_method="bootstrap", B=9), "rnull")
  expect_error(chi_test(rnorm(40), rnorm(40), p_method="bootstrap"), "permutation")
  expect_warning(chi_test(rnorm(40), "pnorm", rnull=function(n) rnorm(n)), "only")
})

test_that("bootstrap-calibrated simulated power uses 2B tests and holds the level", {
  calls <- 0L
  gen <- function(n) { calls <<- calls + 1L; rnorm(n) }
  p <- chi_power(gen, "pnorm", n=60, nbins=5, method="simulation",
                 p_method="bootstrap", B=300, cores=1, seed=1)
  expect_identical(attr(p, "p.method"), "bootstrap")
  # Fully specified null: null and alternative coincide, power is the level.
  expect_true(all(abs(p$power - 0.05) < 0.04))
  expect_true(all(is.finite(p$critical_value)))
  expect_lte(calls, 300L + 2L)
  a <- chi_power(function(n) rnorm(n, .3), "pnorm", n=60, nbins=5, method="simulation",
                 p_method="bootstrap", B=40, cores=1, seed=3)
  b <- chi_power(function(n) rnorm(n, .3), "pnorm", n=60, nbins=5, method="simulation",
                 p_method="bootstrap", B=40, cores=1, seed=3)
  expect_identical(a$power, b$power)
})

test_that("bootstrap power works for composite, discrete and MD nulls", {
  p <- chi_power(function(n) rnbinom(n, size=5, mu=2.5), "ppois", phat="lambda",
                 n=100, type="discrete", method="simulation", p_method="bootstrap",
                 B=40, cores=1, seed=1)
  expect_true(is.finite(p$power))
  p <- chi_power(function(n) cbind(rnorm(n, .2), rnorm(n)), function(z) prod(pnorm(z)),
                 rnull=function(n) cbind(rnorm(n), rnorm(n)), n=120, nbins=3,
                 method="simulation", p_method="bootstrap", B=30, cores=1, seed=1)
  expect_setequal(p$bins, c("ES", "EP"))
  expect_error(chi_power(function(n, m) list(x=rnorm(n), y=rnorm(m)), n=30, m=30,
                         method="simulation", p_method="bootstrap", B=5), "permutation")
  expect_error(chi_power(function(n) rnorm(n), "pnorm", n=30, method="analytic",
                         p_method="bootstrap"), "simulation")
})
