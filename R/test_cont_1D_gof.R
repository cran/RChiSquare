#' Pearson chi-square goodness-of-fit test
#'
#' Performs one-dimensional continuous Pearson goodness-of-fit tests using
#' equal-space (ES) and equal-probability (EP) partitions. Exactly one initial
#' number of cells is tested.
#'
#' @param x Numeric sample.
#' @param pnull Null cumulative distribution function.
#' @param qnull Optional null quantile function; when omitted, `pnull` is numerically inverted.
#' @param phat Optional parameter estimator for a composite null.
#' @param bins Optional user-defined cell boundaries: a strictly increasing
#'   numeric vector in 1D, or a list of one such vector per dimension in MD.
#'   Include the outer support limits (which may be infinite). When supplied,
#'   `nbins` is ignored. ES and EP rows then represent the same custom grid.
#' @param nbins Single integer giving the initial number of cells.
#' @param minexpcount Minimum expected count per final cell.
#' @param Range Known support limits `c(L, U)`. `NULL` is equivalent to
#'   `c(-Inf, Inf)`; either endpoint may be infinite.
#' @param alpha Test level.
#' @return A matrix with ES and EP test results; final breaks and final fitted parameters are stored as attributes.
#' @param family Named Cressie--Read member: pearson (default), likelihood,
#'   freeman-tukey, modified-likelihood, cressie-read, neyman, or custom.
#' @param lambda Finite divergence parameter; required when family='custom'.
#' @noRd
test_cont_1D_gof <- function(x, pnull, qnull=NULL, phat=NULL, nbins=NULL,
                         minexpcount=5, Range=c(-Inf,Inf), alpha=.05, family="pearson", lambda=NULL, bins=NULL) {
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  if (is.null(nbins) && is.null(bins)) {
    theta_start <- if (is.null(phat)) NULL else phat(x)
    nbins <- 7L + if (is.null(theta_start)) 0L else length(unlist(theta_start))
  }
  if (!is.null(bins)) {
    Range <- .rcs_validate_range(Range)
    if (!is.numeric(bins) || length(bins)<3L || anyNA(bins) ||
        any(diff(bins)<=0) || bins[1L]!=Range[1L] ||
        tail(bins,1L)!=Range[2L])
      stop("bins must be strictly increasing boundaries spanning Range.")
    param <- if (is.null(phat)) NULL else phat(x)
    expected <- length(x)*.rcs_cell_probs(pnull,bins,param)
    if (any(!is.finite(expected)) || any(expected<0))
      stop("Invalid expected counts for custom bins.")
    custom <- .rcs_merge_expected(bins,expected,minexpcount)$breaks
    bins <- list(ES=custom,EP=custom)
  } else {
    bins <- make_bins_cont_1D_gof(x,pnull,qnull,phat,nbins,minexpcount,Range)
  }
  start <- if (is.null(phat)) NULL else phat(x); r <- if (is.null(start)) 0L else length(start)
  one <- function(b) {
    O <- .rcs_counts(x,b); K <- length(O); df <- K-1L-r
    obj <- function(theta=NULL) {
      p <- tryCatch(.rcs_cell_probs(pnull,b,theta), error=function(e) NULL)
      if (is.null(p) || length(p)!=K || any(!is.finite(p)) || any(p<=0))
        return(1e100)
      E <- length(x)*p
      .rcs_divergence(O,E,lambda)
    }
    theta <- if (r==0L) NULL else .rcs_minpearson(start,obj)
    fitted_p <- .rcs_cell_probs(pnull,b,theta)
    if (length(fitted_p)!=K || any(!is.finite(fitted_p)) || any(fitted_p<=0))
      stop("Fitted null has invalid final cell probabilities.")
    E <- length(x)*fitted_p
    stat <- .rcs_divergence(O,E,lambda)
    pv <- if (df>0L && !is.na(stat)) pchisq(stat,df,lower.tail=FALSE) else NA_real_
    list(result=c(statistic=stat,p.value=pv,df=df,K=K,
                  reject=as.numeric(!is.na(pv)&&pv<alpha)), parameters=theta,
         table=.rcs_gof_cell_table(.rcs_interval_labels(b),O,E,lambda))
  }
  es <- one(bins$ES); ep <- one(bins$EP)
  ans <- rbind(ES=es$result,EP=ep$result)
  attr(ans,"breaks") <- bins
  attr(ans,"parameters") <- list(ES=es$parameters,EP=ep$parameters)
  attr(ans,"cell_table") <- list(ES=es$table,EP=ep$table)
  ans
}
