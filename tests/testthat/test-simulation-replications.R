testthat::test_that("B controls simulation replication count", {
  # B controls the simulation replication count.
  # Use a generator with a counter to verify the number of calls.
  # The power curve is evaluated sequentially here to avoid worker-local counters.
  local({
    calls <- 0L
    rxy <- function(a=0) {
      calls <<- calls + 1L
      list(x=rnorm(100), y=rnorm(120, a))
    }
    z <- RChiSquare:::power_cont_1D_2sample(rxy, nbins=3,
        xparam=c(0,0.1), method="simulation", B=7, maxProcessor=1)
    testthat::expect_equal(nrow(z$power), 2L)
    testthat::expect_gte(calls, 14L)
  })

})
