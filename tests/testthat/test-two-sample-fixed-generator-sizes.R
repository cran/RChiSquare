test_that("inferred sizes are not forwarded to probability-only generators", {
  f <- function(px=0.5, py=0.55) {
    list(x=rbinom(250, 10, px), y=rbinom(200, 10, py))
  }
  z <- .rcs_call_rxy(f, 0.5, 0.56, n=250, m=200, with_sizes=TRUE)
  expect_length(z$x, 250)
  expect_length(z$y, 200)
  expect_no_error(chi_power(rxy=f, px=0.5, py=c(0.55, 0.56),
                            B=3, seed=111, maxProcessor=1,
                            method="simulation"))
})

test_that("explicit n and m are matched by name", {
  f <- function(n, m, px=0.5, py=0.55) list(x=rbinom(n,10,px),y=rbinom(m,10,py))
  z <- .rcs_call_rxy(f, 0.5, 0.56, n=25, m=20, with_sizes=TRUE)
  expect_length(z$x, 25)
  expect_length(z$y, 20)
})
