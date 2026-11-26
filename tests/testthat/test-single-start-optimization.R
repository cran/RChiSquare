testthat::test_that("multivariate Pearson optimization uses one start", {
  calls <- 0L
  obj <- function(theta) { calls <<- calls + 1L; sum((theta-c(1,2,3))^2) }
  start <- c(0,0,0)
  fit <- RChiSquare:::.rcs_minpearson(start, obj)
  testthat::expect_length(fit, 3L)
  testthat::expect_lte(obj(fit), obj(start))
  testthat::expect_true(calls > 2L)
})

testthat::test_that("failed optimization falls back to supplied start", {
  start <- c(2,3)
  obj <- function(theta) if (identical(as.numeric(theta), start)) 0 else stop("failed")
  testthat::expect_equal(RChiSquare:::.rcs_minpearson(start,obj),start)
})

testthat::test_that("dispatch choice errors name the offending argument", {
  testthat::expect_error(RChiSquare:::.rcs_match_choice("bad",c("auto","1D","MD"),"dimension"), "dimension")
})
