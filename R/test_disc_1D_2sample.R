#' Pearson chi-square two-sample test for discrete data
#'
#' Tests equality of two discrete distributions. Accepts raw samples or a
#' three-column frequency table (value, first-sample count, second-sample
#' count), or a list with components `x`, `y`, and `vals` containing
#' first-sample counts, second-sample counts, and category values. Adjacent ordered categories are merged until each pooled observed count is at least
#' `minexpcount`, where feasible, following the R2sample convention. A test with fewer
#' than two final cells has undefined p-value and is not rejected.
#'
#' @param x Raw finite numeric observations from sample one, or a three-column
#'   numeric matrix/data frame containing value, x count and y count.
#'   Alternatively, a list with elements `x`, `y`, `vals`, or
#'   first-sample counts if `values` is supplied.
#' @param y Raw finite numeric observations from sample two, or second-sample counts
#'   if `values` is supplied. Must be `NULL` for three-column input.
#' @param values Optional finite numeric category values for count-vector input.
#' @param minexpcount Minimum pooled observed count per merged category.
#' @param Range Optional numeric support limits `c(L,U)` (infinite endpoints
#'   permitted). If omitted, the observed minimum and maximum are used.
#' @param maxbins Optional maximum number of final categories (at least 2).
#' @param alpha Test significance level.
#' @return Named numeric vector with `statistic`, `p.value`, `df`, `K`, and
#'   `reject`. Attribute `cells` contains the minimum and maximum observed category labels in each merged cell, observed
#'   counts and expected counts for both samples.
#' @param family Named Cressie--Read member: pearson (default), likelihood,
#'   freeman-tukey, modified-likelihood, cressie-read, neyman, or custom.
#' @param lambda Finite divergence parameter; required when family='custom'.
#' @param p.method Either 'chisq' (default) or 'permutation'.
#' @param B Number of label permutations (default 999).
#'   For frequency inputs, permutations are sampled directly from pooled
#'   category counts without expanding observations.
#' @noRd
test_disc_1D_2sample <- function(x, y=NULL, values=NULL,
                                 minexpcount=5, Range=NULL, alpha=.05, maxbins=Inf, family="pearson", lambda=NULL,
                                 p.method=c("chisq","permutation"), B=999L) {
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  p.method <- .rcs_check_pmethod(p.method,B)
  if (!is.numeric(alpha) || length(alpha)!=1L || !is.finite(alpha) ||
      alpha<=0 || alpha>=1) stop("'alpha' must lie between 0 and 1.")
  if (!is.numeric(minexpcount) || length(minexpcount)!=1L ||
      !is.finite(minexpcount) || minexpcount<=0)
    stop("'minexpcount' must be a positive finite number.")

  if (!is.numeric(maxbins) || length(maxbins)!=1L || is.na(maxbins) ||
      maxbins<2 || (is.finite(maxbins) && maxbins!=floor(maxbins)))
    stop("'maxbins' must be an integer >= 2 or Inf.")

  if (is.list(x) && !is.data.frame(x)) {
    if (!is.null(y) || !is.null(values))
      stop("List input requires y=NULL and values=NULL.")
    if (!all(c("x","y","vals") %in% names(x)))
      stop("List input must contain 'x', 'y', and 'vals'.")
    v <- x[["vals"]]; cx <- x[["x"]]; cy <- x[["y"]]
  } else if (is.matrix(x) || is.data.frame(x)) {
    if (!is.null(y) || !is.null(values) || ncol(x)!=3L)
      stop("Three-column input requires x=(value,x_count,y_count), y=NULL and values=NULL.")
    v <- x[,1L]; cx <- x[,2L]; cy <- x[,3L]
  } else if (!is.null(values)) {
    v <- values; cx <- x; cy <- y
  } else {
    if (is.null(y)) stop("Supply two raw samples or a three-column frequency table.")
    if (!is.numeric(x) || !is.numeric(y) || !length(x) || !length(y) ||
        any(!is.finite(x)) || any(!is.finite(y)))
      stop("Both raw samples must contain finite numeric observations.")
    v <- c(x,y)
    cx <- c(rep.int(1,length(x)),rep.int(0,length(y)))
    cy <- c(rep.int(0,length(x)),rep.int(1,length(y)))
  }
  if (!is.numeric(v) || !is.numeric(cx) || !is.numeric(cy) ||
      !length(v) || length(cx)!=length(v) || length(cy)!=length(v) ||
      any(!is.finite(v)) ||
      any(!is.finite(cx)) || any(!is.finite(cy)) ||
      any(cx<0) || any(cy<0) || any(cx!=floor(cx)) || any(cy!=floor(cy)))
    stop("Values must be finite numeric category labels; both count columns must contain nonnegative integer counts.")
  if (sum(cx)<=0 || sum(cy)<=0)
    stop("Each sample must contain at least one observation.")
  keep <- cx+cy>0
  v <- as.numeric(v[keep]); cx <- as.numeric(cx[keep]); cy <- as.numeric(cy[keep])
  ix <- order(v)
  v <- v[ix]; cx <- cx[ix]; cy <- cy[ix]
  # Aggregate repeated values without expanding frequency data.
  u <- unique(v)
  g <- match(v,u)
  ox <- as.numeric(rowsum(cx,g,reorder=TRUE)[,1L])
  oy <- as.numeric(rowsum(cy,g,reorder=TRUE)[,1L])
  # rowsum sorts numeric group identifiers.
  nx <- sum(ox); ny <- sum(oy); N <- nx+ny
  if (is.null(Range)) Range <- c(min(u),max(u))
  if (!is.numeric(Range) || length(Range)!=2L || anyNA(Range) ||
      Range[1L]>Range[2L] || Range[1L]==Inf || Range[2L]==-Inf)
    stop("'Range' must be ordered numeric support limits, optionally infinite.")
  if (any(u<Range[1L] | u>Range[2L]))
    stop("Observed values lie outside 'Range'.")

  # Discrete cells are sets of observed category labels, not intervals.
  # When merged, show the smallest and largest observed labels in the cell.
  lower <- u
  upper <- u
  # Every initial cell contains an observed value, so pooled counts are > 0.
  repeat {
    pooled <- ox+oy
    if (length(pooled)<=1L ||
        (all(pooled>=minexpcount) && length(pooled)<=maxbins)) break
    i <- which.min(pooled)[1L]
    k <- length(pooled)
    j <- if (i==1L) 2L else if (i==k) k-1L else
      if (pooled[i-1L]<=pooled[i+1L]) i-1L else i+1L
    lo <- min(i,j); hi <- max(i,j)
    ox[lo] <- ox[lo]+ox[hi]
    oy[lo] <- oy[lo]+oy[hi]
    upper[lo] <- upper[hi]
    ox <- ox[-hi]; oy <- oy[-hi]
    lower <- lower[-hi]; upper <- upper[-hi]
  }
  pooled <- ox+oy
  ex <- nx*pooled/N; ey <- ny*pooled/N
  K <- length(ox); df <- K-1L
  stat <- .rcs_2sample_divergence(ox,oy,lambda)
  pv <- if (p.method=="permutation")
    .rcs_permutation_pvalue(ox,oy,lambda,B) else
    if (df>0L) stats::pchisq(stat,df,lower.tail=FALSE) else NA_real_
  ans <- c(statistic=stat,p.value=pv,df=df,K=K,
           reject=as.numeric(is.finite(pv) && pv<alpha))
  attr(ans,"cells") <- data.frame(lower=lower,upper=upper,
                                  x=ox,y=oy,expected_x=ex,expected_y=ey)
  attr(ans,"cell_table") <- .rcs_2s_cell_table(.rcs_range_labels(lower,upper),
                                               ox,oy,lambda)
  attr(ans,"p.method") <- p.method
  if (p.method=="permutation") attr(ans,"B") <- B
  ans
}
