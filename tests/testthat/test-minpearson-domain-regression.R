test_that("minimum Pearson search handles invalid binomial trial parameters", {
  objective <- function(p) {
    v <- dbinom(3, 10, p)
    (v - dbinom(3, 10, .4))^2
  }
  expect_warning(fit <- RChiSquare:::.rcs_minpearson(.4, objective), NA)
  expect_true(is.finite(fit))
  expect_gte(fit, 0)
  expect_lte(fit, 1)
})

test_that("minimum Pearson search does not impose binomial bounds on other models", {
  objective <- function(theta) (theta - 3)^2
  expect_warning(fit <- RChiSquare:::.rcs_minpearson(2, objective), NA)
  expect_equal(fit, 3, tolerance=1e-3)
})

test_that("minimum Pearson search muffles invalid-trial warnings without hiding valid results", {
  objective <- function(theta) {
    if (theta < 0 || theta > 1) warning("outside parameter domain")
    (theta - .7)^2
  }
  expect_warning(fit <- RChiSquare:::.rcs_minpearson(.6, objective), NA)
  expect_equal(fit, .7, tolerance=1e-3)
})
