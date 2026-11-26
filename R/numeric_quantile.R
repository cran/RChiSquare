# Numerically invert a continuous null CDF, without data-dependent cell edges.
# Sample values are used solely to initialize a bracket; the returned quantiles
# are roots of the specified null CDF, not empirical quantiles.
.rcs_numeric_quantile <- function(pnull, param=NULL, Range=c(-Inf,Inf), sample=NULL) {
  Range <- .rcs_validate_range(Range)
  cdf <- function(z) {
    v <- if (is.null(param)) pnull(z) else pnull(z,param)
    if (length(v)!=length(z) || any(!is.finite(v)) ||
        any(v < -1e-10 | v > 1+1e-10))
      stop("pnull must return finite CDF values in [0,1] at finite inputs.")
    as.numeric(v)
  }
  observed <- sample[is.finite(sample)]
  center <- if (length(observed)) stats::median(observed) else 0
  spread <- if (length(observed)>1L) stats::sd(observed) else 1
  if (!is.finite(spread) || spread<=0) spread <- max(1,abs(center)*0.1)
  function(u) {
    if (!is.numeric(u) || anyNA(u) || any(u<0 | u>1))
      stop("Quantile probabilities must lie in [0,1].")
    vapply(u, function(prob) {
      if (prob==0) return(Range[1L])
      if (prob==1) return(Range[2L])
      lo <- if (is.finite(Range[1L])) Range[1L] else center-spread
      hi <- if (is.finite(Range[2L])) Range[2L] else center+spread
      fl <- cdf(lo); fh <- cdf(hi)
      step <- spread
      for (i in seq_len(100L)) {
        if (fl<=prob && fh>=prob) break
        step <- step*2
        if (fl>prob && !is.finite(Range[1L])) {
          lo <- center-step
          if (!is.finite(lo)) break
          fl <- cdf(lo)
        }
        if (fh<prob && !is.finite(Range[2L])) {
          hi <- center+step
          if (!is.finite(hi)) break
          fh <- cdf(hi)
        }
        if ((fl>prob && is.finite(Range[1L])) ||
            (fh<prob && is.finite(Range[2L]))) break
      }
      if (!is.finite(lo) || !is.finite(hi) || fl>prob || fh<prob)
        stop("Cannot bracket null quantile at probability ",format(prob),
             "; check pnull and Range, or supply qnull.")
      if (fl==prob) return(lo)
      if (fh==prob) return(hi)
      stats::uniroot(function(z) cdf(z)-prob, c(lo,hi),
                     tol=1e-9*max(1,abs(lo),abs(hi)))$root
    },numeric(1))
  }
}
