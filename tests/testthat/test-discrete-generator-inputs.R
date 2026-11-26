testthat::test_that("discrete 1D power infers raw and frequency sample sizes", {
  set.seed(1201)
  raw <- function() list(x=rpois(40,2), y=rpois(55,2.5))
  z <- RChiSquare:::power_disc_1D_2sample(raw,method="simulation",B=3,maxProcessor=1)
  testthat::expect_true(all(is.finite(z$power)))
  freq <- function() list(vals=0:3,x=c(10,15,10,5),y=c(12,18,15,10))
  q <- RChiSquare:::power_disc_1D_2sample(freq,method="simulation",B=3,maxProcessor=1)
  testthat::expect_true(all(is.finite(q$power)))
})

testthat::test_that("discrete MD power infers sizes for aggregated data", {
  f <- function() list(vals=matrix(c(0,0,0,1,1,0,1,1),ncol=2,byrow=TRUE),
                       x=c(10,10,10,10),y=c(15,15,15,15))
  z <- RChiSquare:::power_disc_MD_2sample(f,method="simulation",B=2,maxProcessor=1)
  testthat::expect_true(all(is.finite(z$power)))
})

testthat::test_that("two-sample power rejects changing sample sizes", {
  i <- 0L
  f <- function() { i <<- i+1L; list(x=rpois(30+i,2),y=rpois(40,2)) }
  testthat::expect_error(RChiSquare:::power_disc_1D_2sample(
    f,method="simulation",B=3,maxProcessor=1),"constant sample sizes")
})

testthat::test_that("discrete 1D raw category labels can be noninteger", {
  z <- RChiSquare:::test_disc_1D_2sample(c(0.5,1.5,0.5,1.5),
                                        c(0.5,1.5,1.5,0.5))
  testthat::expect_true(is.finite(z[["statistic"]]))
})
