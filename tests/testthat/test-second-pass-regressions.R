test_that("unlabelled two-column observations remain MD", {
  z <- cbind(seq(0.1, 1, length.out=12), rep(0:3,3))
  expect_null(RChiSquare:::.rcs_frequency_dimension(z))
  expect_equal(RChiSquare:::.rcs_master_dimension(z), "MD")
  colnames(z) <- c("vals", "x")
  expect_equal(RChiSquare:::.rcs_frequency_dimension(z), 1L)
})

test_that("integer classification retains uniqueness heuristic", {
  z <- as.numeric(seq_len(40)*1000)
  expect_equal(RChiSquare:::.rcs_master_type(z, verbose=FALSE), "continuous")
  expect_equal(RChiSquare:::.rcs_master_type(rep(0:3, each=20), verbose=FALSE), "discrete")
})

test_that("large observed discrete spans fail early", {
  expect_error(RChiSquare:::.rcs_disc_atomic_cells(c(0,60000),c(1,1),c(-Inf,Inf)), "5000 atomic cells")
})

test_that("MD coordinate-list sizes are correctly inferred", {
  z <- list(x=list(c(0,1,0),c(1,0,1)), y=list(c(1,0),c(0,1)))
  expect_equal(unname(RChiSquare:::.rcs_discrete_pair_sizes(z,"MD")),c(3,2))
})

test_that("finite wide Range uses exact aggregate tail cells", {
  cells <- RChiSquare:::.rcs_disc_atomic_cells(c(4900, 5100), c(8, 12), c(0, 10000))
  expect_equal(nrow(cells), 203L)
  expect_equal(cells$lower[c(1, nrow(cells))], c(0, 5101))
  expect_equal(cells$upper[c(1, nrow(cells))], c(4899, 10000))
  expect_equal(sum(cells$observed), 20)
  probs <- RChiSquare:::.rcs_disc_cell_probs(
    function(k) pbinom(k, 10000, 0.5), cells$lower, cells$upper)
  expect_equal(sum(probs), 1, tolerance=1e-10)
  expect_equal(probs[1], pbinom(4899, 10000, 0.5), tolerance=1e-12)
  expect_equal(tail(probs, 1), 1-pbinom(5100, 10000, 0.5), tolerance=1e-12)
  expect_error(RChiSquare:::.rcs_disc_atomic_cells(c(0,60000),c(1,1),c(-Inf,Inf)),
               "5000 atomic cells")
})

test_that("discrete MD simulation power accepts coordinate-list samples", {
  gen <- function() list(
    x=list(rep(c(0,1), each=20), rep(c(0,1), 20)),
    y=list(rep(c(0,1), each=20), rep(c(1,0), 20)))
  ans <- RChiSquare:::power_disc_MD_2sample(gen, method="simulation", B=2,
                                             maxProcessor=1, verbose=FALSE)
  expect_true(is.data.frame(ans))
  expect_true(all(is.finite(ans$power)))
})

test_that("discrete GOF simulation accepts half-integer support", {
  gen <- function(n=100) sample(c(0.5, 1.5, 2.5), n, replace=TRUE,
                                 prob=c(0.25, 0.5, 0.25))
  ans <- RChiSquare:::power_disc_1D_gof(
    ralt=gen, n=100, pdf=function(z) c(0.25,0.5,0.25)[match(z,c(0.5,1.5,2.5))],
    support=c(0.5,1.5,2.5), method="simulation", B=3,
    maxProcessor=1, seed=51, verbose=FALSE)
  expect_true(is.data.frame(ans))
  expect_true(all(is.finite(ans$power)))
})

test_that("seeded power preserves RNG kind", {
  set.seed(291)
  before_kind <- RNGkind()
  invisible(RChiSquare:::power_disc_1D_2sample(
    function() list(x=rpois(60,2), y=rpois(60,2.2)),
    method="simulation", B=2, maxProcessor=1, seed=99, verbose=FALSE))
  expect_identical(RNGkind(), before_kind)
})

test_that("chi_power auto dispatch accepts pdf-only discrete GOF", {
  gen <- function(n=100) rbinom(n, 3, 0.5)
  ans <- RChiSquare::chi_power(gen, pdf=function(k) dbinom(k,3,0.5),
    support=0:3, problem="auto", type="discrete", dimension="1D",
    method="simulation", B=2, maxProcessor=1, seed=75, verbose=FALSE)
  expect_true(is.data.frame(ans))
  expect_true(all(is.finite(ans$power)))
})

test_that("composite-null analytic power is near nominal level", {
  gen <- function(n=300) rpois(n, 3)
  ans <- RChiSquare:::power_disc_1D_gof(
    pnull=function(k, theta) ppois(k, theta[1]), ralt=gen, n=300,
    phat=function(z) mean(z), alt_cdf=function(k) ppois(k, 3),
    method="analytic", B=5, maxProcessor=1, seed=123, verbose=FALSE)
  expect_true(is.data.frame(ans))
  expect_true(any(is.finite(c(ans$power_normal, ans$power_scaled_ncx2))))
  expect_lt(abs(ans$power_scaled_ncx2 - 0.05), 0.20)
})
