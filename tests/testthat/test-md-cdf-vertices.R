test_that("analytic MD cell probabilities reuse CDF vertices", {
  # An independent uniform distribution on [0, 1]^3 has an exact CDF.
  # With two bins per axis there are 27 vertices, only eight of which
  # have no coordinate equal to the lower support boundary.
  set.seed(2026)
  calls <- new.env(parent = emptyenv())
  calls$vertices <- character()
  p <- function(x, ...) {
    z <- if (is.matrix(x)) x else matrix(x, nrow = 1L)
    apply(z, 1L, function(v) prod(pmin(1, pmax(0, v))))
  }
  p_alt <- function(x) {
    calls$vertices <- c(calls$vertices, paste(x, collapse = ","))
    p(x)
  }
  r_alt <- function(n) matrix(stats::runif(n * 3L), ncol = 3L)
  result <- power_cont_MD_gof(
    pnull = p, ralt = r_alt, n = 80L, nbins = 2L,
    alt_cdf = p_alt, method = "analytic",
    minexpcount = 1, Ranges = rbind(rep(0, 3), rep(1, 3)),
    maxProcessor = 1L, verbose = FALSE
  )
  expect_equal(nrow(result), 2L)
  expect_true(all(result$bins %in% c("ES", "EP")))
  # Each ES/EP partition should evaluate each of its vertices only once.
  # Two partitions can legitimately share vertices.
  # One evaluation per vertex for each averaged reference partition and
  # each of the ES and EP grids. Under this alternative (the null) all
  # partitions give the same power, so averaging stops at the minimum
  # number of partitions.
  P <- .rcs_reference_control()$Pmin
  expect_lte(length(calls$vertices), P * 2L * 27L)
})
