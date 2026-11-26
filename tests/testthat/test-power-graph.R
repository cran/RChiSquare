testthat::test_that("power_graph accepts numeric power matrices", {
  testthat::skip_if_not_installed("ggplot2")
  z <- matrix(c(.1,.3,.5,.2,.4,.6),ncol=2,
              dimnames=list(NULL,c("ES","EP")))
  p <- power_graph(z,values=c(30,60,90),target=.8)
  testthat::expect_s3_class(p,"ggplot")
  testthat::expect_equal(nrow(p$data),6L)
  testthat::expect_error(power_graph(z,values=1:2),"coordinates")
})
testthat::test_that("power_graph uses scenario coordinates", {
  testthat::skip_if_not_installed("ggplot2")
  z <- structure(list(xparam=c(30,60,90),yparam=c(.1,.1,.1),
                      power=matrix(c(.2,.4,.7),ncol=1,
                                   dimnames=list(NULL,"ES"))),
                 class="RChiSquare_power_curve")
  p <- power_graph(z)
  testthat::expect_equal(p$data$x,c(30,60,90))
  testthat::expect_s3_class(p,"ggplot")
})

testthat::test_that("power curves have a plot method", {
  testthat::skip_if_not_installed("ggplot2")
  pw <- chi_power(function(n, mu) rnorm(n, mu), "pnorm", par1=c(0, .3),
                  n=80, nbins=5, cores=1, seed=1)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  testthat::expect_invisible(plot(pw, target=.8))
})

testthat::test_that("only the user-level functions are exported", {
  exported <- getNamespaceExports("RChiSquare")
  testthat::expect_setequal(exported, c("chi_test", "chi_power", "chi_sample_size",
    "chi_app", "chi_cells", "as_htest", "compare_power", "chi_power_table"))
})
