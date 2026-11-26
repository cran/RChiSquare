test_that("frequency-table generators retain sample counts in discrete GOF power", {
  rxy <- function(a) {
    k <- floor(1000*(1-a))
    x <- c(rbinom(k,10,0.5),rbinom(1000-k,10,0.7))
    cbind(vals=0:10,x=tabulate(x+1L,nbins=11L))
  }
  phat <- function(x) {
    stopifnot(is.matrix(x),identical(colnames(x),c("vals","x")))
    sum(x[,1L]*x[,2L])/(10*sum(x[,2L]))
  }
  pnull <- function(x,p) pbinom(x,10,p)
  palt <- function(x,a) (1-a)*pbinom(x,10,0.5)+a*pbinom(x,10,0.7)
  ans <- RChiSquare::chi_power(rxy=rxy,par1=c(0,0.2),phat=phat,y=pnull,
    type="discrete",dimension="1D",method="analytic",alt_cdf=palt,
    B=3,maxProcessor=1,seed=14)
  expect_s3_class(ans,"RChiSquare_power_curve")
  expect_equal(nrow(ans$power),2L)
})
