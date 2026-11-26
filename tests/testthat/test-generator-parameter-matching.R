test_that("generator parameters use formal names before positional fallback", {
  f <- function(n=400, theta=0.5) c(n=n, theta=theta)
  match <- RChiSquare:::.rcs_match_generator_args
  expect_equal(do.call(f, match(f, 200, 0.7)), c(n=200,theta=0.7))
  expect_equal(do.call(f, match(f, c(theta=0.7), c(n=200))), c(n=200,theta=0.7))
  expect_equal(do.call(f, match(f, c(n=200), c(theta=0.7))), c(n=200,theta=0.7))
  expect_equal(do.call(f, match(f, 200)), c(n=200,theta=0.5))
  expect_error(match(f, c(theta=0.7), c(theta=0.8)), "Two parameters")
  expect_error(match(f, c(missing=1)), "not a formal")
})

test_that("GOF power curve uses n as a generator scenario parameter", {
  r <- function(n=400) stats::rnorm(n)
  p <- function(z, theta) stats::pnorm(z, theta[1], theta[2])
  q <- function(u, theta) stats::qnorm(u, theta[1], theta[2])
  ph <- function(z) c(mean(z), stats::sd(z))
  alt <- function(z) stats::pt(z/sqrt(3/5), 5)
  out <- chi_power(rxy=r, par1=c(200,400), pnull=p, qnull=q,
                   phat=ph, alt_cdf=alt, nbins=6, seed=202,
                   maxProcessor=1)
  expect_equal(out$xparam, c(200,400))
  expect_length(out$results, 2L)
})
