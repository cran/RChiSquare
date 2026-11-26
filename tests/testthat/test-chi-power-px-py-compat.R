test_that("chi_power accepts documented px/py two-sample curve", {
  rbinom_pair <- function(px=0.5, py=0.55) {
    list(x=rbinom(250, size=10, prob=px),
         y=rbinom(200, size=10, prob=py))
  }
  pgrid <- seq(0.50, 0.60, by=0.01)
  expect_no_error({
    ans <- suppressWarnings(chi_power(rxy=rbinom_pair, px=0.5, py=pgrid,
                     B=10, seed=111, maxProcessor=1))
    expect_true(!is.null(ans))
  })
})
