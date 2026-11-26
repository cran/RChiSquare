#' Construct continuous two-sample cells
#'
#' Constructs ES and EP one-dimensional continuous cells for a two-sample test.
#' ES uses known finite endpoints from `Range` when supplied. For an unknown
#' endpoint (`-Inf` or `Inf`), it uses the corresponding pooled empirical
#' quantile at probability `1 / (n + m)` or `1 - 1 / (n + m)`. Interior breaks
#' are equally spaced. Thus bounded, lower-bounded, upper-bounded, and fully
#' unbounded supports are all allowed.
#'
#' @param x Numeric first sample.
#' @param y Numeric second sample.
#' @param nbins Single integer giving the initial number of cells.
#' @param minexpcount Minimum pooled count per final cell.
#' @param Range Length-two support, `c(L, U)`, allowing either endpoint to be infinite.
#' @param maxbins Maximum number of final cells.
#' @return A list containing ES and EP break vectors.
#' @noRd
make_bins_cont_1D_2sample <- function(x, y, nbins=7L, minexpcount=5,
                                   Range=c(-Inf,Inf), maxbins=Inf) {
  k <- as.integer(nbins)
  if (length(nbins)!=1L || k<2L) stop("'nbins' must be one integer >= 2.")
  xy <- c(x,y); N <- length(xy)
  if (N < 2L || any(!is.finite(xy))) stop("Samples must contain finite observations.")
  Range <- .rcs_validate_range(Range)
  if (any(xy < Range[1L] | xy > Range[2L]))
    stop("Observed values fall outside the declared 'Range'.")
  es <- .rcs_es_breaks_2sample(xy, k, N, Range)
  ep <- as.numeric(stats::quantile(xy,seq(0,1,length.out=k+1L),names=FALSE,type=8))
  ep[c(1,k+1L)] <- Range
  finish <- function(b) {
    ox <- .rcs_counts(x,b); oy <- .rcs_counts(y,b)
    .rcs_merge_pooled(b,ox,oy,minexpcount,maxbins)$breaks
  }
  list(ES=finish(es),EP=finish(ep))
}
