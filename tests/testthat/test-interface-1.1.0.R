# Tests for the 1.1.0 user interface.

test_that("a null given by name matches the equivalent function null", {
  set.seed(1); x <- rnorm(80, .5, 1.2)
  a <- chi_test(x, "pnorm", mean=.5, sd=1.2)
  b <- chi_test(x, function(z) pnorm(z, .5, 1.2))
  expect_equal(unclass(a)[, "statistic"], unclass(b)[, "statistic"])
  expect_equal(unclass(chi_test(x, "norm", mean=.5, sd=1.2))[, "p.value"],
               unclass(a)[, "p.value"])
  # Estimated parameters by name agree with an explicit composite null.
  e <- chi_test(x, "pnorm", phat=c("mean", "sd"), nbins=6)
  f <- chi_test(x, function(z, th) pnorm(z, th[1], th[2]),
                qnull=function(u, th) qnorm(u, th[1], th[2]),
                phat=function(z) c(mean(z), sd(z)), nbins=6)
  expect_equal(unclass(e)[, "statistic"], unclass(f)[, "statistic"], tolerance=1e-6)
  expect_equal(unname(unclass(e)[, "df"]), c(3, 3))
  expect_named(attr(e, "parameters")$EP, c("mean", "sd"))
})

test_that("named nulls check their parameters", {
  x <- rexp(50)
  expect_error(chi_test(x, "pgamma"), "shape")
  expect_error(chi_test(x, "pnorm", phat=c("mean"), mean=0), "both fixed and estimated")
  expect_error(chi_test(x, "pnorm", phat="mu"), "not a parameter")
  expect_error(chi_test(x, "pnotadist"), "Cannot find")
  expect_error(chi_test(x, "pnorm", pstart=c(0, 1)), "name pstart")
  r <- chi_test(x, "pexp", phat="rate")
  expect_true(all(is.finite(unclass(r)[, "p.value"])))
})

test_that("lambda of a named Poisson null is the distribution parameter", {
  set.seed(2); k <- rpois(150, 2.5)
  a <- chi_test(k, "ppois", lambda=2.5)
  b <- chi_test(k, function(z) ppois(z, 2.5), type="discrete")
  expect_equal(unclass(a)[["statistic"]], unclass(b)[["statistic"]])
  e <- chi_test(k, "ppois", phat="lambda")
  expect_equal(unname(unclass(e)[["df"]]), unclass(e)[["K"]] - 2)
})

test_that("p gives the same result as chisq.test", {
  set.seed(3)
  colour <- sample(c("red", "green", "blue"), 200, replace=TRUE, prob=c(.5, .3, .2))
  p <- c(red=.5, green=.3, blue=.2)
  r <- chi_test(colour, p=p)
  ref <- suppressWarnings(chisq.test(table(colour)[names(p)], p=p))
  expect_equal(unclass(r)[["statistic"]], unname(ref$statistic))
  expect_equal(unclass(r)[["p.value"]], ref$p.value)
  expect_identical(chi_cells(r)$cell, names(p))
  # Unnamed p follows the sorted categories, as for a factor.
  u <- chi_test(factor(colour), p=c(.2, .3, .5))
  expect_equal(unclass(u)[["statistic"]], unclass(r)[["statistic"]])
  # A table works too.
  t <- chi_test(table(colour), p=p)
  expect_equal(unclass(t)[["statistic"]], unclass(r)[["statistic"]])
  # Small categories are merged and labelled by their members.
  m <- chi_test(colour, p=c(red=.49, green=.49, blue=.02))
  expect_true(any(grepl("+", chi_cells(m)$cell, fixed=TRUE)))
  expect_error(chi_test(colour, p=c(.5, .5)), "one probability")
  expect_error(chi_test(colour, p=c(red=.5, green=.5)), "not among")
  expect_error(chi_test(colour, p=c(red=.6, green=.3, blue=.2)), "summing to one")
})

test_that("the formula interface splits the sample by group", {
  q <- datasets::quakes
  g <- q$mag >= 4.6
  a <- chi_test(cbind(long, lat, depth) ~ mag >= 4.6, data=q, nbins=c(3, 3, 3))
  b <- chi_test(as.matrix(q[!g, c("long", "lat", "depth")]),
                as.matrix(q[g, c("long", "lat", "depth")]), nbins=c(3, 3, 3))
  expect_equal(unclass(a)[, "statistic"], unclass(b)[, "statistic"])
  expect_match(attr(a, "data.name"), "by mag >= 4.6")
  expect_error(chi_test(mag ~ stations, data=q), "exactly two levels")
})

test_that("missing values are removed with a message", {
  set.seed(4); x <- c(rnorm(60), NA, NA)
  expect_message(r <- chi_test(x, "pnorm"), "Removed 2 missing")
  expect_equal(unname(unclass(r)[, "statistic"]),
               unname(unclass(chi_test(x[!is.na(x)], "pnorm"))[, "statistic"]))
  expect_message(chi_test(rbind(c(1, NA), matrix(rnorm(80), 40)),
                          matrix(rnorm(80), 40), nbins=c(2, 2)), "row")
})

test_that("partition selects rows and cell tables", {
  set.seed(5); x <- rnorm(100)
  r <- chi_test(x, "pnorm", partition="EP")
  expect_identical(rownames(unclass(r)), "EP")
  expect_s3_class(r, "RChiSquare_test")
  expect_equal(nrow(chi_cells(r)), unclass(r)[1, "K"])
  expect_error(chi_cells(r, "ES"), "not part")
})

test_that("cell contributions sum to the statistic for every test", {
  set.seed(6)
  check <- function(r) for (pp in c("ES", "EP")) {
    tab <- unclass(r)
    row <- if (is.matrix(tab) && pp %in% rownames(tab)) tab[pp, ] else
      if (is.matrix(tab)) tab[1L, ] else tab
    expect_equal(sum(chi_cells(r, pp)$contribution), unname(row["statistic"]),
                 tolerance=1e-8)
  }
  check(chi_test(rnorm(100), "pnorm"))
  check(chi_test(rnorm(100), rnorm(80, .3)))
  check(chi_test(cbind(rnorm(150), rnorm(150)), function(z) pnorm(z[1])*pnorm(z[2]),
                 nbins=c(3, 3)))
  check(chi_test(cbind(rnorm(150), rnorm(150)), cbind(rnorm(150), rnorm(150)), nbins=c(3, 3)))
  check(chi_test(rpois(100, 2), "ppois", lambda=2))
  check(chi_test(rpois(100, 2), rpois(100, 2.5)))
  check(chi_test(cbind(rpois(150, 2), rpois(150, 2)), cbind(rpois(150, 2), rpois(150, 2.4))))
  check(chi_test(rnorm(100), "pnorm", family="likelihood"))
})

test_that("as_htest gives a standard test object", {
  set.seed(7); x <- rnorm(100)
  r <- chi_test(x, "pnorm")
  h <- as_htest(r, "ES")
  expect_s3_class(h, "htest")
  expect_equal(unname(h$statistic), unname(unclass(r)["ES", "statistic"]))
  expect_equal(unname(h$parameter), unname(unclass(r)["ES", "df"]))
  expect_identical(names(h$statistic), "X-squared")
  expect_identical(names(as_htest(chi_test(x, "pnorm", family="likelihood"))$statistic),
                   "G-squared")
  d <- as_htest(chi_test(rpois(80, 2), rpois(80, 2)))
  expect_true(is.finite(d$p.value))
})

test_that("print shows a compact report without the reject column", {
  set.seed(8)
  out <- capture.output(print(chi_test(rnorm(50), "pnorm")))
  expect_true(any(grepl("goodness-of-fit", out)))
  expect_false(any(grepl("reject", out)))
  expect_true(any(grepl("choose one in advance", out)))
  out <- capture.output(summary(chi_test(rnorm(50), "pnorm", phat=c("mean", "sd"))))
  expect_true(any(grepl("Final fitted parameters", out)))
  expect_true(any(grepl("contribution", out)))
})

test_that("old and new argument names give the same results", {
  set.seed(9); x <- runif(100); y <- runif(90)
  expect_equal(unclass(chi_test(x, "punif", range=c(0, 1)))[, "statistic"],
               unclass(chi_test(x, "punif", Range=c(0, 1)))[, "statistic"])
  a <- chi_test(x, y, p_method="permutation", B=100, seed=1)
  b <- chi_test(x, y, p.method="permutation", B=100, seed=1)
  expect_equal(unclass(a)[, "p.value"], unclass(b)[, "p.value"])
  expect_error(chi_test(x, y, p_method="chisq", p.method="chisq"), "only once")
  # MD range given as a vector applies to every coordinate.
  z <- matrix(runif(400), 200); w <- matrix(runif(400), 200)
  expect_equal(unclass(chi_test(z, w, range=c(0, 1), nbins=c(3, 3)))[, "statistic"],
               unclass(chi_test(z, w, range=rbind(c(0, 0), c(1, 1)), nbins=c(3, 3)))[, "statistic"])
  # Power: cores/maxProcessor, par1/xparam.
  g <- function(n, shift) rnorm(n, shift)
  p1 <- chi_power(g, "pnorm", par1=c(0, .3), n=80, nbins=5, cores=1, seed=3)
  p2 <- chi_power(g, y=pnorm, xparam=c(0, .3), n=80, nbins=5, maxProcessor=1, seed=3)
  expect_equal(p1$power, p2$power)
  expect_error(chi_power(g, "pnorm", n=50, cores=1, maxProcessor=1), "only once")
  s1 <- chi_sample_size(function(n) rnorm(n, .5), "pnorm", power=.5, method="analytic",
                        nbins=5, partition="EP", seed=1)
  s2 <- chi_sample_size(function(n) rnorm(n, .5), y=pnorm, target_power=.5,
                        method="analytic", nbins=5, bin_type="EP", seed=1)
  expect_equal(s1$n, s2$n)
})

test_that("power results honour partition and print compactly", {
  a <- chi_power(function(n) rnorm(n, .3), "pnorm", n=100, nbins=6,
                 partition="EP", cores=1, seed=2)
  expect_identical(unique(a$bins), "EP")
  expect_s3_class(a, "RChiSquare_power")
  out <- capture.output(print(a))
  expect_true(any(grepl("power calculation", out)))
  cv <- chi_power(function(n, s) rnorm(n, s), "pnorm", par1=c(0, .3), n=100,
                  nbins=6, partition="ES", cores=1, seed=2)
  expect_identical(colnames(cv$power), "ES")
  expect_true(any(grepl("power curve", capture.output(print(cv)))))
  expect_true(any(grepl("sample size", capture.output(print(
    chi_sample_size(function(n) rnorm(n, .5), "pnorm", power=.5,
                    method="analytic", nbins=5, partition="EP", seed=1))))))
})

test_that("discrete MD goodness-of-fit returns a named vector", {
  set.seed(10)
  s <- as.matrix(expand.grid(0:15, 0:15))
  z <- cbind(rpois(150, 2), rpois(150, 2.3))
  r <- chi_test(z, pmnull=function(z) dpois(z[, 1], 2)*dpois(z[, 2], 2.3), support=s)
  expect_null(dim(unclass(r)))
  expect_named(unclass(r), c("statistic", "p.value", "df", "K", "reject"))
  expect_equal(nrow(chi_cells(r)), unclass(r)[["K"]])
})

test_that("partition also selects the fitted parameters", {
  set.seed(11)
  r <- chi_test(rnorm(100), "pnorm", phat=c("mean", "sd"), partition="EP")
  expect_named(attr(r, "parameters"), "EP")
  out <- capture.output(summary(r))
  expect_false(any(grepl("^ES ", out)))
})

test_that("discrete named nulls keep parameter names; nbinom takes mu or prob", {
  d <- as.numeric(datasets::discoveries)
  r <- chi_test(d, "ppois", phat="lambda")
  expect_named(attr(r, "parameters"), "lambda")
  expect_true(any(grepl("lambda", capture.output(summary(r)))))
  nb <- chi_test(d, "pnbinom", phat=c("size", "mu"))
  expect_named(attr(nb, "parameters"), c("size", "mu"))
  expect_true(is.finite(unclass(nb)[["p.value"]]))
  expect_error(chi_test(d, "pnbinom", size=2), "prob")
  expect_error(chi_test(d, "pnbinom", size=2, prob=.4, mu=3), "not both")
})

test_that("a user-defined CDF can be given by name, with estimates printed", {
  pmixtest <- function(q, mu) (pnorm(q) + pnorm(q, mu))/2
  assign("pmixtest", pmixtest, envir=globalenv())
  on.exit(rm("pmixtest", envir=globalenv()))
  set.seed(1); x <- c(rnorm(100), rnorm(100, 3))
  a <- chi_test(x, "pmixtest", mu=3)
  b <- chi_test(x, function(q) pmixtest(q, 3))
  expect_equal(unclass(a)[, "statistic"], unclass(b)[, "statistic"])
  expect_error(chi_test(x, "pmixtest", phat="mu"), "pstart")
  r <- chi_test(x, "pmixtest", pstart=c(mu=2))
  expect_named(attr(r, "parameters")$EP, "mu")
  expect_true(any(grepl("Final fitted parameters", capture.output(print(r)))))
  # No rmixtest: the bootstrap samples by inverting the CDF.
  bt <- chi_test(x, "pmixtest", pstart=c(mu=2), p_method="bootstrap", B=19, seed=1)
  expect_identical(attr(bt, "p.method"), "bootstrap")
})

test_that("qnull is not needed when R has the quantile function", {
  expect_identical(RChiSquare:::.rcs_known_quantile(stats::pexp), stats::qexp)
  expect_identical(RChiSquare:::.rcs_known_quantile(stats::pnorm), stats::qnorm)
  expect_null(RChiSquare:::.rcs_known_quantile(function(z) stats::pnorm(z)))
  set.seed(11); x <- stats::rnorm(300, 1, 2)
  pn <- function(z, theta) stats::pnorm(z, theta[1], theta[2])
  qn <- function(u, theta) stats::qnorm(u, theta[1], theta[2])
  a <- chi_test(x, pnull=pn, qnull=qn, phat=function(z) c(mean(z), sd(z)))
  b <- chi_test(x, "pnorm", phat=c("mean", "sd"))
  expect_equal(unclass(a)[, c("statistic", "df", "p.value")],
               unclass(b)[, c("statistic", "df", "p.value")])
  set.seed(12); xe <- stats::rexp(200)
  expect_equal(unclass(chi_test(xe, stats::pexp))[, "statistic"],
               unclass(chi_test(xe, stats::pexp, qnull=stats::qexp))[, "statistic"])
})
