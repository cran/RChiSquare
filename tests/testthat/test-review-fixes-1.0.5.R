# Regression tests for the fixes made in version 1.0.5.

test_that("discrete MD composite-null analytic power is near alpha under the null", {
  pn <- function(z) ppois(z[1], 2)*ppois(z[2], 2)
  pnc <- function(z, th) ppois(z[1], th[1])*ppois(z[2], th[2])
  ph <- function(x) colMeans(as.matrix(x))
  a <- chi_power(function(n) cbind(rpois(n, 2), rpois(n, 2)), y=pnc, phat=ph,
                 alt_cdf=pn, n=300, B=10, type="discrete", dimension="MD",
                 problem="gof", method="analytic", seed=1, verbose=FALSE)
  expect_lt(abs(a$power-.05), .01)
  expect_true(is.finite(a$power_scaled_ncx2))
})

test_that("alternative functions receive scenario parameters by name", {
  f <- RChiSquare:::.rcs_bind_alternative(function(z, mu) c(z, mu), 50, 0.3,
         targets=c(x="size", y="mu"))
  expect_equal(f(1), c(1, 0.3))
  # Without matching names the positional convention is kept.
  g <- RChiSquare:::.rcs_bind_alternative(function(z, a) c(z, a), 0.4, NULL,
         targets=c(x="theta", y=NA))
  expect_equal(g(1), c(1, 0.4))
  h <- RChiSquare:::.rcs_bind_alternative(function(z, a) c(z, a), 200, 0.4,
         targets=c(x="n", y="mu"))
  expect_equal(h(1), c(1, 0.4))
  # Sample size as a scenario parameter is not passed to alt_cdf(z, mu).
  out <- chi_power(function(size, mu) rnorm(size, mu), y=pnorm,
                   alt_cdf=function(z, mu) pnorm(z, mu), par1=c(60, 120),
                   par2=0.4, nbins=5, type="continuous", dimension="1D",
                   problem="gof", method="analytic", seed=3, verbose=FALSE)
  expect_true(all(is.finite(out$power)))
  expect_true(all(out$power[2, ] > out$power[1, ]))
})

test_that("compare_power plot data include the recommended analytic power", {
  z <- compare_power(chi_power, rxy=function(n) rnorm(n, .4), y=pnorm,
    alt_cdf=function(q) pnorm(q, .4), n=40, nbins=4, type="continuous",
    problem="gof", dimension="1D", B=5, maxProcessor=1, seed=2,
    plot=FALSE, verbose=FALSE)
  expect_true(all(c("normal","scaled_ncx2","analytic","simulation") %in%
                  z$plot_data$method))
})

test_that("scenario-parameter targets are reported", {
  f <- function(n, theta=1, df=2) NULL
  m <- .rcs_match_generator_args(f, 10, c(df=3))
  expect_identical(unname(attr(m, "targets")), c("n", "df"))
})

test_that("summary omits fitted parameters for a fully specified null", {
  set.seed(1)
  x <- rnorm(100)
  out <- paste(capture.output(summary(chi_test(x, function(z) pnorm(z)))), collapse="\n")
  expect_false(grepl("Final fitted parameters", out))
  fit <- chi_test(x, function(z, th) pnorm(z, th[1], th[2]),
                  phat=function(z) c(mean(z), sd(z)))
  out <- paste(capture.output(summary(fit)), collapse="\n")
  expect_true(grepl("Final fitted parameters", out))
})

test_that("summary rounds to four significant digits and labels parameters", {
  set.seed(201)
  x <- rt(400, 5)*sqrt(3/5)
  fit <- chi_test(x, function(z, th) pnorm(z, th[1], th[2]),
                  phat=function(z) c(mean=mean(z), sd=sd(z)), nbins=10)
  out <- capture.output(summary(fit))
  # Statistic, p-value and parameter lines (the cell tables follow "Cells").
  top <- out[seq_len(min(grep("^Cells", out)) - 1L)]
  expect_false(any(grepl("[0-9]\\.[0-9]{6,}", top)))
  header <- out[grep("Final fitted parameters", out)+1L]
  expect_match(header, "mean +sd")
  expect_identical(.rcs_fmt4(c(16.826804, 7.1009e-05, NA)), c("16.83", "7.101e-05", "NA"))
})

test_that("parameterized nulls need phat or pstart and accept pstart everywhere", {
  set.seed(3)
  x <- rnorm(100, 0.2)
  expect_error(chi_test(x, function(x, p) pnorm(x, p)), "phat .* or pstart")
  expect_error(chi_power(function(n) rnorm(n), y=function(x, p) pnorm(x, p),
                         n=50, nbins=4, method="simulation", B=2,
                         maxProcessor=1), "phat .* or pstart")
  a <- chi_test(x, function(x, p) pnorm(x, p), pstart=0)
  b <- chi_test(x, function(x, p) pnorm(x, p), phat=function(z) 0)
  expect_equal(unclass(a)[, 1:3], unclass(b)[, 1:3])
  expect_equal(unname(a[, "df"]), unname(b[, "df"]))
  k <- rpois(100, 3)
  z <- chi_test(k, function(q, lambda) ppois(q, lambda), pstart=2, type="discrete")
  expect_true(is.finite(z[["statistic"]]))
  p <- chi_power(function(n) rnorm(n, .3), y=function(x, p) pnorm(x, p),
                 pstart=0, n=60, nbins=5, method="simulation", B=3,
                 maxProcessor=1, seed=1, verbose=FALSE)
  expect_true(all(is.finite(p$power)))
  # A default value still means a fully specified null.
  expect_no_error(chi_test(x, function(x, p=0) pnorm(x, p)))
})

test_that("summary prints a single fitted parameter", {
  set.seed(4)
  fit <- chi_test(rnorm(100, 0.2), function(x, p) pnorm(x, p), pstart=0)
  out <- capture.output(summary(fit))
  i <- grep("Final fitted parameters", out)
  expect_length(i, 1L)
  expect_match(out[i+1L], "theta1")
  expect_match(out[i+2L], "^ES ")
  expect_match(out[i+3L], "^EP ")
})

test_that("power nbins defaults match the test defaults", {
  a <- chi_power(function() rnorm(100), pnull=function(x) pnorm(x),
                 method="analytic", verbose=FALSE)
  expect_identical(unique(a$nbins), 7L)
  b <- chi_power(function() rnorm(100), pnull=function(x, th) pnorm(x, th[1], th[2]),
                 phat=function(z) c(mean(z), sd(z)), method="analytic",
                 seed=1, verbose=FALSE)
  expect_identical(unique(b$nbins), 9L)
  # The default equals an explicit nbins with the same value.
  c9 <- chi_power(function() rnorm(100), pnull=function(x, th) pnorm(x, th[1], th[2]),
                  phat=function(z) c(mean(z), sd(z)), nbins=9, method="analytic",
                  seed=1, verbose=FALSE)
  expect_equal(b$power, c9$power)
  d <- chi_power(function() list(x=rnorm(60), y=rnorm(60, .3)),
                 type="continuous", dimension="1D", problem="2sample",
                 method="simulation", B=3, maxProcessor=1, seed=1, verbose=FALSE)
  expect_identical(unique(d$nbins), 7L)
  e <- chi_power(function(n) cbind(rnorm(n), rnorm(n)), y=function(z) prod(pnorm(z)),
                 n=200, method="simulation", B=2, maxProcessor=1, seed=1, verbose=FALSE)
  expect_identical(unique(e$nbins), "5x5")
})

test_that("chi_sample_size has no fixed default seed", {
  expect_null(formals(chi_sample_size)$seed)
  run <- function() chi_sample_size(function(n) rnorm(n, .5), y=pnorm,
    method="simulation", B=20, nbins=5, bin_type="EP", n_max=300,
    maxProcessor=1)$evaluations
  set.seed(10); a <- run()
  set.seed(10); b <- run()
  expect_identical(a, b)
})

test_that("chi_sample_size requires a sample-size argument in rxy", {
  expect_error(chi_sample_size(function() rnorm(100, 0.1), function(x) pnorm(x)),
               "must take it as an argument")
  expect_error(chi_sample_size(function(p=0.1) rnorm(100, p), function(x) pnorm(x)),
               "must take it as an argument")
  expect_identical(.rcs_size_arguments(function(n, p=0.1) NULL, 1L), "n")
  expect_identical(.rcs_size_arguments(function(size, p=0.1) NULL, 1L), "size")
  expect_identical(.rcs_size_arguments(function(p=0.1, n) NULL, 1L), "n")
  expect_identical(.rcs_size_arguments(function(n, m, d=0) NULL, 2L), c("n","m"))
  expect_null(.rcs_size_arguments(function(d=0) NULL, 2L))
  expect_error(chi_sample_size(function(n) rnorm(50, 0.5), y=pnorm, nbins=5,
                 method="simulation", B=5, maxProcessor=1, n_max=200),
               "exactly n observations")
})

test_that("estimated alternative probabilities are bias-corrected", {
  # Exact first-order bias of a quadratic: E sum (qhat-p)^2/p - G = sum q(1-q)/(M p).
  q <- c(.2, .3, .5); p <- c(.25, .25, .5); M <- 1000
  b <- .rcs_estimation_bias(function(z) sum((z-p)^2/p), q, M)
  expect_equal(b, sum(q*(1-q)/(M*p)), tolerance=1e-6)
  expect_identical(.rcs_estimation_bias(function(z) sum(z), q, Inf), 0)
  # Averaged over many estimated alternatives, the corrected discrepancy
  # matches the exact one.
  set.seed(7)
  br <- c(-Inf, qnorm((1:5)/6), Inf)
  alt <- function(z) pnorm(z, 0.2)
  ex <- power_analytic_gof(pnorm, alt, br, n=300, verbose=FALSE)
  # Small reference samples (M=400): the uncorrected bias, about 5/400,
  # is several times the Monte Carlo error of the average.
  G <- replicate(200, {
    e <- stats::ecdf(rnorm(400, 0.2)); f <- function(z) e(z)
    c(power_analytic_gof(pnorm, f, br, n=300, verbose=FALSE)$G,
      power_analytic_gof(pnorm, f, br, n=300, verbose=FALSE,
                         alt_sample_size=400)$G)
  })
  expect_gt(mean(G[1, ]) - ex$G, 0.008)
  expect_lt(abs(mean(G[2, ]) - ex$G), 0.004)
})

test_that("chi_test seed makes permutation p-values reproducible", {
  set.seed(5)
  x <- rnorm(40); y <- rnorm(40, 0.4)
  RNGkind("Mersenne-Twister"); set.seed(99); before <- .Random.seed
  a <- chi_test(x, y, nbins=4, p.method="permutation", B=199, seed=11)
  expect_identical(.Random.seed, before)
  b <- chi_test(x, y, nbins=4, p.method="permutation", B=199, seed=11)
  expect_identical(unclass(a)[, "p.value"], unclass(b)[, "p.value"])
  set.seed(11); c1 <- chi_test(x, y, nbins=4, p.method="permutation", B=199)
  expect_identical(unclass(a)[, "p.value"], unclass(c1)[, "p.value"])
  expect_error(chi_test(x, y, nbins=4, seed=-1), "seed")
  expect_no_error(chi_test(x, y, nbins=4, seed=3))
})

test_that("two-sample power options are consistent across routines", {
  g1 <- function(n, m) list(x=rpois(n, 2), y=rpois(m, 2.5))
  g2 <- function(n, m) list(x=cbind(rpois(n, 2), rpois(n, 2)),
                            y=cbind(rpois(m, 2), rpois(m, 2.4)))
  g3 <- function(n, m) list(x=cbind(rnorm(n), rnorm(n)), y=cbind(rnorm(m, .3), rnorm(m)))
  cases <- list(list(g1, "discrete", "1D"), list(g2, "discrete", "MD"),
                list(g3, "continuous", "MD"))
  cols <- c("method","K","df","mean_K","mean_df","power","valid_fraction",
            "n_invalid","power_valid","power_normal","power_scaled_ncx2")
  for (cs in cases) {
    both <- chi_power(cs[[1]], n=60, m=60, type=cs[[2]], dimension=cs[[3]],
                      problem="2sample", method="both", B=4, maxProcessor=1,
                      seed=1, verbose=FALSE)
    expect_setequal(unique(both$method), c("analytic", "simulation"))
    expect_true(all(cols %in% names(both)))
    perm <- chi_power(cs[[1]], n=60, m=60, type=cs[[2]], dimension=cs[[3]],
                      problem="2sample", method="simulation", B=3,
                      p.method="permutation", B.permutation=19,
                      maxProcessor=1, seed=1, verbose=FALSE)
    expect_true(all(is.finite(perm$power)))
  }
  # Seeded scalar two-sample power is reproducible, including replication 1.
  run <- function() chi_power(function() list(x=cbind(rnorm(80), rnorm(80)),
    y=cbind(rnorm(80, .3), rnorm(80))), type="continuous", dimension="MD",
    method="simulation", B=5, maxProcessor=1, seed=9, verbose=FALSE)$power
  set.seed(1); a <- run(); set.seed(2); b <- run()
  expect_identical(a, b)
  # maxbins in the continuous 1D two-sample test and power, and under that
  # name in discrete 1D two-sample power.
  set.seed(3)
  t <- test_cont_1D_2sample(rnorm(300), rnorm(300), nbins=10, maxbins=4)
  expect_true(all(t[, "K"] <= 4))
  p <- chi_power(function(n, m) list(x=rpois(n, 3), y=rpois(m, 3.3)), n=80, m=80,
                 maxbins=4, type="discrete", problem="2sample",
                 method="simulation", B=3, maxProcessor=1, seed=1, verbose=FALSE)
  expect_lte(max(p$mean_K), 4)
})

test_that("custom bins work in chi_power as in chi_test", {
  br <- c(-Inf, -1, 0, 1, Inf)
  for (m in c("simulation", "analytic")) {
    a <- chi_power(function(n) rnorm(n, .3), y=pnorm, n=100, bins=br,
                   method=m, B=4, maxProcessor=1, seed=1, verbose=FALSE)
    expect_true(all(is.finite(a$power)))
    expect_identical(unique(a$nbins), 4L)
    b <- chi_power(function() list(x=rnorm(80), y=rnorm(80, .4)), bins=br,
                   type="continuous", dimension="1D", problem="2sample",
                   method=m, B=4, maxProcessor=1, seed=1, verbose=FALSE)
    expect_true(all(is.finite(b$power)))
  }
  bb <- list(c(-Inf, 0, Inf), c(-Inf, -1, 1, Inf))
  c1 <- chi_power(function(n) cbind(rnorm(n, .3), rnorm(n)), y=function(z) prod(pnorm(z)),
                  n=200, bins=bb, method="simulation", B=2, maxProcessor=1,
                  seed=1, verbose=FALSE)
  expect_identical(unique(c1$nbins), "2x3")
  c2 <- chi_power(function() list(x=cbind(rnorm(150), rnorm(150)),
                                  y=cbind(rnorm(150, .3), rnorm(150))), bins=bb,
                  type="continuous", dimension="MD", problem="2sample",
                  method="analytic", B=5, maxProcessor=1, seed=1, verbose=FALSE)
  expect_true(all(is.finite(c2$power)))
})

test_that("pdf/pmnull and alt_pdf/pmalt are accepted under either name", {
  set.seed(4)
  k <- rpois(150, 2)
  sup <- 0:30
  a <- chi_test(k, pdf=function(z) dpois(z, 2), support=sup, type="discrete")
  b <- chi_test(k, pmnull=function(z) dpois(z, 2), support=sup, type="discrete")
  expect_equal(unclass(a)[1:3], unclass(b)[1:3])
  s2 <- as.matrix(expand.grid(0:20, 0:20))
  p <- chi_power(function(n) cbind(rpois(n, 2), rpois(n, 2.3)),
                 pmnull=function(z) dpois(z[, 1], 2)*dpois(z[, 2], 2), support=s2,
                 alt_pdf=function(z) dpois(z[, 1], 2)*dpois(z[, 2], 2.3),
                 n=150, type="discrete", dimension="MD", method="analytic",
                 B=3, seed=1, verbose=FALSE)
  expect_true(is.finite(p$power))
})

test_that("discrete GOF analytic power works with estimated alternatives", {
  a <- chi_power(function(n) rpois(n, 3), y=function(k) ppois(k, 3), n=200,
                 type="discrete", dimension="1D", method="analytic", B=200,
                 seed=1, verbose=FALSE)
  expect_lt(abs(a$power - .05), .01)
  e <- chi_power(function(n) rnbinom(n, size=6, mu=3), y=function(k) ppois(k, 3),
                 n=200, type="discrete", dimension="1D", method="analytic",
                 B=500, seed=1, verbose=FALSE)
  x <- chi_power(function(n) rnbinom(n, size=6, mu=3), y=function(k) ppois(k, 3),
                 alt_cdf=function(k) pnbinom(k, size=6, mu=3), n=200,
                 type="discrete", dimension="1D", method="analytic", B=500,
                 seed=1, verbose=FALSE)
  expect_lt(abs(e$power - x$power), .03)
  m0 <- chi_power(function(n) cbind(rpois(n, 2), rpois(n, 2)),
                  y=function(z) prod(ppois(z, 2)), n=300, type="discrete",
                  dimension="MD", method="analytic", B=30, seed=1, verbose=FALSE)
  expect_lt(abs(m0$power - .05), .015)
})
