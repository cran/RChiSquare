test_that("frequency tables dispatch automatically and phat sees original x", {
  x <- cbind(vals=0:10, x=c(3,9,43,107,202,260,223,108,34,11,0))
  seen <- NULL
  phat <- function(z) {
    seen <<- z
    sum(z[,1L]*z[,2L])/(10*sum(z[,2L]))
  }
  ans <- chi_test(x, y=function(z,p) stats::pbinom(z,10,p), phat=phat)
  expect_identical(seen,x)
  expect_identical(attr(ans,"chi_dispatch")$type,"discrete")
  expect_identical(attr(ans,"chi_dispatch")$dimension,"1D")
  expect_s3_class(ans,"RChiSquare_test")
  expect_true(is.finite(unname(ans["p.value"])))
  expect_output(summary(ans),"statistic")
})
