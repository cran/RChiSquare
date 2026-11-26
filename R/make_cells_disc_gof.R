#' Construct one-dimensional discrete GOF cells
#'
#' Constructs ordered cells for a discrete goodness-of-fit test and combines
#' adjacent cells until the expected-count requirement is met. Raw discrete
#' observations are accepted, as are value/count data.
#'
#' @param x Either a numeric vector of raw discrete observations, a two-column
#'   matrix/data frame whose columns are value and count, or a numeric vector
#'   of counts when `values` is supplied.
#' @param pnull Null cumulative distribution function.
#' @param phat Optional parameter estimator. It is evaluated on the original `x`
#'   supplied by the caller and is used only to construct/merge
#'   cells; the final composite GOF statistic re-estimates parameters by
#'   minimum Pearson chi-square on the fixed final cells.
#' @param values Optional numeric support values corresponding to counts in
#'   `x`.
#' @param minexpcount Minimum expected count per final cell.
#' @param Range Integer-valued support limits `c(L, U)`; either endpoint may be
#'   infinite. Defaults to the full integer lattice when omitted.
#' @param pdf Optional null PMF, taking precedence over pnull.
#' @param support Complete finite support when pdf is supplied; required for noninteger categories.
#' @return A data frame with inclusive integer `lower` and `upper` cell
#'   boundaries, observed counts, and preliminary expected counts.
#' @noRd
make_cells_disc_gof <- function(x, pnull, phat=NULL, values=NULL,
                                minexpcount=5, Range=NULL, pdf=NULL, support=NULL) {
  original_x <- x
  mapping <- .rcs_disc_category_map(x,values,support,pnull,pdf,Range)
  if (!is.null(mapping)) {
    x <- mapping$x; values <- NULL; pnull <- mapping$pnull
    pdf <- mapping$pdf; support <- mapping$support; Range <- mapping$Range
  }
  if (is.null(Range)) Range <- c(-Inf,Inf)
  Range <- .rcs_validate_disc_range(Range)
  d <- .rcs_disc_input(x, values)
  if (any(d$values < Range[1L] | d$values > Range[2L]))
    stop("Observed values fall outside the declared 'Range'.")

  cells <- .rcs_disc_atomic_cells(d$values, d$counts, Range)
  param <- if (is.null(phat)) NULL else phat(original_x)
  p <- .rcs_disc_probs(pnull, pdf, support, cells$lower, cells$upper, param)
  E <- d$n * p
  if (any(!is.finite(E)) || any(E < 0)) stop("Invalid null cell probabilities.")
  .rcs_merge_disc_expected(cells$lower, cells$upper, cells$observed,
                           E, minexpcount)
}
