#' Pearson chi-square goodness-of-fit test for discrete data
#'
#' Performs a one-dimensional discrete Pearson goodness-of-fit test. The
#' support is supplied through `Range`; adjacent discrete cells are combined
#' as needed to satisfy `minexpcount`. For a composite null, the final
#' parameter estimate minimizes Pearson's chi-square statistic on the fixed
#' final cells.
#'
#' @param x Either a numeric vector of raw discrete observations, a two-column
#'   matrix/data frame whose columns are value and count, or a numeric vector
#'   of counts when `values` is supplied.
#' @param pnull Null cumulative distribution function.
#' @param phat Optional parameter estimator.
#' @param values Optional numeric support values corresponding to counts in
#'   `x`.
#' @param minexpcount Minimum expected count per final cell.
#' @param Range Integer-valued support limits `c(L, U)`; either endpoint may be
#'   infinite. Defaults to the full integer lattice when omitted.
#' @param alpha Test level.
#' @param pdf Optional null PMF; overrides pnull when supplied.
#' @param support Complete finite support when pdf is supplied; required for noninteger categories.
#' @return A named numeric vector containing the statistic, p-value, degrees
#'   of freedom, final number of cells, and rejection indicator. Final cells
#'   and the minimum-Pearson parameter estimate are stored as attributes.
#'   `parameters` is an alias of the existing `estimate` attribute.
#' @param family Named Cressie--Read member: pearson (default), likelihood,
#'   freeman-tukey, modified-likelihood, cressie-read, neyman, or custom.
#' @param lambda Finite divergence parameter; required when family='custom'.
#' @noRd
test_disc_1D_gof <- function(x, pnull=NULL, phat=NULL, values=NULL,
                              minexpcount=5, Range=NULL, alpha=.05, pdf=NULL, support=NULL, family="pearson", lambda=NULL) {
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  if (length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=1)
    stop("'alpha' must lie between 0 and 1.")
  if (is.null(pdf) && !is.function(pnull)) stop("Supply pnull (CDF) or pdf (PMF).")
  original_x <- x
  mapping <- .rcs_disc_category_map(x,values,support,pnull,pdf,Range)
  if (!is.null(mapping)) {
    x <- mapping$x; values <- NULL; pnull <- mapping$pnull
    pdf <- mapping$pdf; support <- mapping$support; Range <- mapping$Range
  }
  d <- .rcs_disc_input(x, values)
  # Preserve the user-facing estimator contract through category mapping.
  start <- if (is.null(phat)) NULL else phat(original_x)
  cell_phat <- if (is.null(phat)) NULL else function(z) start
  cells <- make_cells_disc_gof(x, pnull, cell_phat, values, minexpcount, Range, pdf=pdf, support=support)
  r <- if (is.null(start)) 0L else length(start)
  K <- nrow(cells)
  df <- K - 1L - r

  obj <- function(theta=NULL) {
    # Trial parameters may lie outside the null family's parameter space.
    # Penalize those trials without aborting the optimizer.
    p <- tryCatch(
      suppressWarnings(.rcs_disc_probs(
        pnull, pdf, support, cells$lower, cells$upper, theta
      )),
      error=function(e) NULL
    )
    if (is.null(p) || length(p)!=K || any(!is.finite(p)) ||
        any(p<=0)) return(1e100)
    E <- d$n * p
    .rcs_divergence(cells$observed,E,lambda)
  }
  theta <- if (r==0L) NULL else .rcs_minpearson(start,obj)
  # A penalized objective is not a valid fitted chi-square statistic.
  fitted_p <- .rcs_disc_probs(pnull, pdf, support, cells$lower, cells$upper, theta)
  if (any(fitted_p<=0))
    stop("Fitted null has nonpositive final cell probabilities.")
  stat <- .rcs_divergence(cells$observed,d$n*fitted_p,lambda)
  pv <- if (df>0L && !is.na(stat)) stats::pchisq(stat,df,lower.tail=FALSE) else NA_real_
  ans <- c(statistic=stat,p.value=pv,df=df,K=K,
           reject=as.numeric(!is.na(pv) && pv<alpha))
  attr(ans,"cells") <- cells
  labels <- if (is.null(mapping)) .rcs_range_labels(cells$lower,cells$upper) else
    .rcs_range_labels(mapping$original_support[cells$lower],
                      mapping$original_support[cells$upper])
  attr(ans,"cell_table") <- .rcs_gof_cell_table(labels,cells$observed,
                                                d$n*fitted_p,lambda)
  attr(ans,"estimate") <- theta
  attr(ans,"parameters") <- theta
  ans
}
