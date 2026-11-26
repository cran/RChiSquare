test_that("2D frequency phat receives original data in chi_test", {
  set.seed(731)
  a <- rbinom(1000, 10, .4)
  b <- rbinom(1000, 5, .4+a/100)
  x <- sq2rec(table(a,b))
  seen <- NULL
  start <- function(z) {
    seen <<- z
    sum(z[,"vals_x"]*z[,"counts"])/(10*sum(z[,"counts"]))
  }
  cdf <- function(z,p) {
    k <- 0:min(z[1],10)
    sum(dbinom(k,10,p)*pbinom(z[2],5,.4+k/100))
  }
  fit <- chi_test(x=x,y=cdf,phat=start)
  expect_identical(seen,x)
  expect_s3_class(fit,"RChiSquare_test")
  expect_true(is.finite(unname(fit[["p.value"]])))
})

test_that("2D frequency phat is preserved in analytic and simulation power", {
  seen <- list()
  generator <- function(p) {
    a <- rbinom(1000,10,p)
    b <- rbinom(1000,5,.4+a/100)
    sq2rec(table(a,b))
  }
  start <- function(z) {
    expect_true(is.matrix(z))
    expect_identical(colnames(z),c("vals_x","vals_y","counts"))
    seen[[length(seen)+1L]] <<- z
    sum(z[,"vals_x"]*z[,"counts"])/(10*sum(z[,"counts"]))
  }
  cdf <- function(z,p) {
    k <- 0:min(z[1],10)
    sum(dbinom(k,10,p)*pbinom(z[2],5,.4+k/100))
  }
  alternative <- function(z,p) cdf(z,p)
  for (method in c("analytic","simulation")) {
    seen <- list()
    ans <- chi_power(rxy=generator,par1=c(.4,.5),y=cdf,phat=start,
                     method=method,alt_cdf=alternative,B=2,
                     maxProcessor=1,seed=731)
    expect_s3_class(ans,"RChiSquare_power_curve")
    expect_gt(length(seen),0L)
    expect_true(all(vapply(seen,function(z) sum(z[,"counts"])==1000,logical(1))))
  }
})
