testthat::test_that("power summaries keep estimates without diagnostics", {
  d <- data.frame(method="simulation", nbins=3L, power=0.42,
                  valid_fraction=1, n_invalid=0L)
  class(d) <- c("RChiSquare_power", class(d))
  testthat::expect_identical(names(chi_power_table(d)),
                             c("method", "nbins", "power"))
  testthat::expect_output(summary(d), "0.42", fixed=TRUE)
  z <- chi_power_table(list("p=0.50"=d, "p=0.55"=d))
  testthat::expect_equal(z$alternative, c("p=0.50", "p=0.55"))
  testthat::expect_equal(z$power, c(0.42, 0.42))
  curve <- structure(list(power=matrix(c(0.2,0.6), ncol=1,
                         dimnames=list(c("a", "b"), "ES_simulation"))),
                     class="RChiSquare_power_curve")
  testthat::expect_equal(chi_power_table(curve)$alternative, c("a", "b"))
  testthat::expect_output(summary(curve), "ES_simulation", fixed=TRUE)
  both <- matrix(1:6/10, nrow=1,
                 dimnames=list("8", paste0("m", 1:6)))
  testthat::expect_equal(ncol(chi_power_table(both)), 7L)
})
