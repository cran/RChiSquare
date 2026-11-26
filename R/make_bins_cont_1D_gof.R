#' Construct continuous GOF cells
#'
#' Constructs ES and EP one-dimensional continuous cells for a goodness-of-fit test.
#'
#' @param x Numeric sample.
#' @param pnull Null cumulative distribution function.
#' @param qnull Optional null quantile function. If omitted, quantiles are obtained by numerical inversion of `pnull`.
#' @param phat Optional null-parameter estimator.
#' @param nbins Single integer giving the initial number of cells.
#' @param minexpcount Minimum expected count per final cell.
#' @param Range Known support limits `c(L, U)`. `NULL` is equivalent to
#'   `c(-Inf, Inf)`; either endpoint may be infinite.
#' @return A list containing ES and EP break vectors.
#' @noRd
make_bins_cont_1D_gof <- function(x, pnull, qnull=NULL, phat=NULL, nbins=7L,
                               minexpcount=5, Range=c(-Inf,Inf)) {
  n <- length(x); k <- as.integer(nbins)
  if (n < 2L || any(!is.finite(x))) stop("'x' must contain at least two finite observations.")
  if (k < 2L || length(nbins)!=1L) stop("'nbins' must be one integer >= 2.")
  Range <- .rcs_validate_range(Range)
  if (any(x < Range[1L] | x > Range[2L]))
    stop("Observed values fall outside the declared 'Range'.")
  param <- if (is.null(phat)) NULL else phat(x)
  PF <- function(z) .rcs_cell_probs(pnull,z,param)
  QF <- if (is.null(qnull)) {
    .rcs_numeric_quantile(pnull, param=param, Range=Range, sample=x)
  } else {
    function(u) if (is.null(param)) qnull(u) else qnull(u,param)
  }
  es <- .rcs_es_breaks_gof(QF, k, n, Range)
  ep <- QF(seq(0,1,length.out=k+1L))
  if (length(ep) != k + 1L || any(is.na(ep))) stop("Invalid null quantiles.")
  ep[c(1,k+1L)] <- Range
  finish <- function(b) {
    E <- n*PF(b)
    if (any(!is.finite(E)) || any(E < 0)) stop("Invalid null cell probabilities.")
    .rcs_merge_expected(b,E,minexpcount)$breaks
  }
  list(ES=finish(es), EP=finish(ep))
}
