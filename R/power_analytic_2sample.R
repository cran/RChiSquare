#' Analytic power for a fixed two-sample partition
#'
#' Computes fixed-alternative analytic power for a specified one-dimensional
#' two-sample partition.
#'
#' @param rxy Generator returning `list(x=..., y=...)`.
#' @param xparam Optional parameter passed to `rxy`.
#' @param yparam Optional parameter passed to `rxy`.
#' @param breaks Fixed cell boundaries.
#' @param n Size of the first sample.
#' @param m Size of the second sample.
#' @param alpha Test level.
#' @param B Number of reference datasets to generate when `reference` is not
#'   supplied.
#' @param reference Optional pre-generated reference datasets for reuse across
#'   partitions; their number replaces `B`.
#' @return A list containing discrepancy, moments, and analytic power approximations.
#' @noRd
power_analytic_2sample <- function(rxy, xparam=NULL, yparam=NULL, breaks,
                                   n, m, alpha=.05, B=1000, maxProcessor=NULL,
                                   parallel.threshold=30, seed=NULL, reference=NULL) {
  K <- length(breaks)-1L; cx <- cy <- numeric(K)
  refs <- if (is.null(reference)) {
    .rcs_analytic_reference(B, function(b) .rcs_call_rxy(rxy,xparam,yparam,n,m,with_sizes=TRUE),
                            maxProcessor, parallel.threshold, seed)
  } else {
    if (!is.list(reference) || !length(reference))
      stop("reference must be a nonempty list of generated datasets.")
    reference
  }
  B <- length(refs)
  for (z in refs) {
    if (is.list(z) && length(z)==2L && is.null(names(z))) names(z) <- c("x","y")
    if (!is.list(z)||is.null(z$x)||is.null(z$y)) stop("'rxy' must return list(x=..., y=...).")
    if(length(z$x)!=n||length(z$y)!=m) stop("'rxy' returned wrong sample sizes.")
    cx <- cx + .rcs_counts(z$x,breaks); cy <- cy + .rcs_counts(z$y,breaks)
  }
  q <- cx/(B*n); r <- cy/(B*m)
  # q and r are estimated from B*n and B*m reference observations.
  ans <- .rcs_twosample_core(q,r,n,m,alpha,Mx=B*n,My=B*m)
  if(is.null(ans)) stop("Invalid cell probabilities or degrees of freedom.")
  ans$q <- q; ans$r <- r; ans$breaks <- breaks; ans
}
