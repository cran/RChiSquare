#' Pearson chi-square two-sample test
#'
#' Performs one-dimensional continuous two-sample Pearson chi-square tests
#' using equal-space (ES) and equal-probability (EP) partitions.
#'
#' @param x Numeric first sample.
#' @param y Numeric second sample.
#' @param bins Optional user-defined cell boundaries: a strictly increasing
#'   numeric vector in 1D, or a list of one such vector per dimension in MD.
#'   Include the outer support limits (which may be infinite). When supplied,
#'   `nbins` is ignored. ES and EP rows then represent the same custom grid.
#' @param nbins Single integer giving the initial number of cells.
#' @param minexpcount Minimum pooled count per final cell.
#' @param Range Length-two support, `c(L, U)`, allowing either endpoint to be infinite.
#' @param alpha Test level.
#' @return A matrix with ES and EP test results; final breaks are stored as an attribute.
#' @param family Named Cressie--Read member: pearson (default), likelihood,
#'   freeman-tukey, modified-likelihood, cressie-read, neyman, or custom.
#' @param lambda Finite divergence parameter; required when family='custom'.
#' @param p.method Either 'chisq' (default) or 'permutation'.
#' @param B Number of label permutations (default 999).
#' @param maxbins Maximum number of final cells (default `Inf`).
#' @noRd
test_cont_1D_2sample <- function(x, y, nbins=7L, minexpcount=5,
                             Range=c(-Inf,Inf), alpha=.05, family="pearson", lambda=NULL,
                             p.method=c("chisq","permutation"), B=999L, bins=NULL,
                             maxbins=Inf) {
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  p.method <- .rcs_check_pmethod(p.method,B)
  if (!is.numeric(maxbins) || length(maxbins)!=1L || is.na(maxbins) ||
      maxbins<2 || (is.finite(maxbins) && maxbins!=floor(maxbins)))
    stop("'maxbins' must be an integer >= 2 or Inf.")
  if (!is.null(bins)) {
    Range <- .rcs_validate_range(Range)
    if (!is.numeric(bins) || length(bins)<3L || anyNA(bins) ||
        any(diff(bins)<=0) || bins[1L]!=Range[1L] ||
        tail(bins,1L)!=Range[2L])
      stop("bins must be strictly increasing boundaries spanning Range.")
    if (any(!is.finite(c(x,y))) || any(c(x,y)<Range[1L] | c(x,y)>Range[2L]))
      stop("Observations must be finite and inside Range.")
    custom <- .rcs_merge_pooled(bins,.rcs_counts(x,bins),
                                 .rcs_counts(y,bins),minexpcount,maxbins)$breaks
    bins <- list(ES=custom,EP=custom)
  } else {
    bins <- make_bins_cont_1D_2sample(x,y,nbins,minexpcount,Range,maxbins)
  }
  one <- function(b) {
    ox <- .rcs_counts(x,b); oy <- .rcs_counts(y,b); K <- length(ox); df <- K-1L
    nx <- sum(ox); ny <- sum(oy); pooled <- ox+oy; s <- sqrt(nx/ny)
    stat <- .rcs_2sample_divergence(ox,oy,lambda)
    pv <- if (p.method=="permutation")
      .rcs_permutation_pvalue(ox,oy,lambda,B) else
      if(df>0L) pchisq(stat,df,lower.tail=FALSE) else NA_real_
    c(statistic=stat,p.value=pv,df=df,K=K,reject=as.numeric(is.finite(pv)&&pv<alpha))
  }
  table <- function(b) .rcs_2s_cell_table(.rcs_interval_labels(b),
    .rcs_counts(x,b),.rcs_counts(y,b),lambda)
  ans <- rbind(ES=one(bins$ES),EP=one(bins$EP)); attr(ans,"breaks") <- bins; attr(ans,"p.method") <- p.method;
  attr(ans,"cell_table") <- list(ES=table(bins$ES),EP=table(bins$EP))
  if (p.method=="permutation") attr(ans,"B") <- B
  ans
}
