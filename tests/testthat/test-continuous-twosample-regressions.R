testthat::test_that("1D merging enforces expected counts for both samples", {
  set.seed(1001)
  x <- rnorm(40)
  y <- rnorm(200)
  z <- RChiSquare:::test_cont_1D_2sample(x,y,nbins=30,minexpcount=5)
  for (br in attr(z,"breaks")) {
    pooled <- RChiSquare:::.rcs_counts(x,br) + RChiSquare:::.rcs_counts(y,br)
    testthat::expect_true(length(pooled)==1L ||
      all(pooled * min(length(x),length(y))/(length(x)+length(y)) >= 5))
  }
})

testthat::test_that("MD merging enforces both sample expected counts", {
  set.seed(1002)
  x <- matrix(rnorm(40*2),ncol=2)
  y <- matrix(rnorm(200*2),ncol=2)
  z <- RChiSquare:::test_cont_MD_2sample(x,y,nbins=c(7,6),minexpcount=5)
  for (cell in attr(z,"cells")) {
    pooled <- cell$x+cell$y
    testthat::expect_true(length(pooled)==1L ||
      all(pooled * min(nrow(x),nrow(y))/(nrow(x)+nrow(y)) >= 5))
  }
})

testthat::test_that("continuous MD routines reject unsupported dimensions", {
  x <- matrix(rnorm(80),ncol=4)
  y <- matrix(rnorm(80),ncol=4)
  testthat::expect_error(RChiSquare:::test_cont_MD_2sample(x,y),"matrix|dimension|column|d=2 or 3")
  testthat::expect_error(RChiSquare:::test_cont_MD_gof(x,function(z) 0.5),"matrix|dimension|column|d=2 or 3")
  testthat::expect_error(RChiSquare:::power_cont_MD_2sample(
    function() list(x=x,y=y),method="simulation",B=2),"matrix|dimension|column|d=2 or 3")
  testthat::expect_error(RChiSquare:::power_cont_MD_gof(
    function(z) 0.5,function(n) x,n=nrow(x),method="simulation",B=2),
    "matrix|dimension|column|d=2 or 3")
})

testthat::test_that("1D power infers sizes and rejects varying generator sizes", {
  set.seed(1003)
  rxy <- function() list(x=rnorm(40),y=rnorm(60))
  z <- RChiSquare:::power_cont_1D_2sample(rxy,nbins=5,
      method="simulation",B=3,maxProcessor=1)
  testthat::expect_equal(nrow(z),2L)
  testthat::expect_true(all(is.finite(z$power)))
  i <- 0L
  changing <- function() {
    i <<- i+1L
    list(x=rnorm(40+i),y=rnorm(60))
  }
  testthat::expect_error(RChiSquare:::power_cont_1D_2sample(changing,
      nbins=5,method="simulation",B=3,maxProcessor=1),"constant sizes")
})

testthat::test_that("1D permutation power can be requested", {
  set.seed(1004)
  z <- RChiSquare:::power_cont_1D_2sample(
    function() list(x=rnorm(50),y=rnorm(80)),nbins=4,
    method="simulation",B=3,p.method="permutation",B.permutation=19,
    maxProcessor=1)
  testthat::expect_equal(nrow(z),2L)
  testthat::expect_true(all(z$power>=0 & z$power<=1))
})
