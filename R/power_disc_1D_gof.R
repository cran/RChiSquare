#' Power of the one-dimensional discrete Pearson GOF test
#'
#' Estimates power against a specified discrete alternative using complete
#' test simulations or fixed-partition moment approximations. Unlike continuous
#' GOF power, there is no ES/EP choice or initial `nbins`: cells are determined
#' by the integer support and `minexpcount`.
#'
#' @param pnull Null CDF, accepting `(x)` or `(x, theta)`.
#' @param ralt Alternative generator taking one integer sample size.
#' @param n Test sample size.
#' @param phat Optional estimator of null parameters from raw observations.
#' @param alt_cdf Alternative CDF for analytic power. Without `alt_cdf` and
#'   `alt_pdf`, alternative probabilities are estimated from automatically
#'   sized reference samples, with a first-order bias correction.
#' @param alpha Significance level.
#' @param method `"analytic"`, `"simulation"`, or `"both"`.
#' @param B Number of simulation replications; not used by analytic power.
#' @param minexpcount Minimum preliminary expected count per final cell.
#' @param Range Explicit integer-valued null support, with infinite endpoints allowed.
#' @param pdf Optional null PMF; overrides pnull.
#' @param support Complete finite integer support for PMF evaluation.
#' @param alt_pdf Optional alternative PMF for analytic power.
#' @return A one-row data frame with power, cell-count and df information;
#'   analytic results also include normal and scaled noncentral chi-square power.
#'   For simulation, tests with nonpositive degrees of freedom have undefined
#'   p-values and count as non-rejections in unconditional power. The columns
#'   `valid_fraction`, `n_invalid`, and `power_valid` report the fraction of
#'   valid tests, number of invalid tests, and conditional rejection fraction
#'   among valid tests (NA when none are valid). Other errors are propagated.
#' @param family Named Cressie--Read member (default pearson); use custom for arbitrary lambda.
#' @param lambda Finite divergence parameter, required for family='custom'.
#' @param maxProcessor Maximum parallel workers; NULL selects automatically.
#' @param parallel.threshold Estimated sequential seconds before automatic parallelization.
#' @param seed Optional integer seed.
#' @noRd
power_disc_1D_gof <- function(pnull=NULL, ralt, n, phat=NULL, alt_cdf=NULL,
                               alpha=.05, method=c("analytic","simulation","both"),
                               B=1000, minexpcount=5, Range=NULL,
                               pdf=NULL, support=NULL, alt_pdf=NULL, family="pearson", lambda=NULL, maxProcessor=NULL, parallel.threshold=30, seed=NULL, verbose=getOption("RChiSquare.verbose", TRUE)) {
  .rcs_set_verbosity(verbose)
  if (identical(method[1L], "both")) {
    mc <- as.list(match.call(expand.dots=FALSE))[-1L]
    mc$method <- NULL
    args <- lapply(mc, eval, envir=parent.frame())
    
    fun <- power_disc_1D_gof
    analytic <- do.call(fun, c(args,list(method="analytic")))
    simulation <- do.call(fun, c(args,list(method="simulation")))
    result <- matrix(c(analytic$power_normal,analytic$power_scaled_ncx2,
                       simulation$power),nrow=1L,
                     dimnames=list(NULL,c("normal","scaled_ncx2","simulation")))
    attr(result,"details") <- list(analytic=analytic,simulation=simulation)
    return(result)
  }
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  if (method[1L] %in% c("analytic","both") && lambda!=1)
    stop("Analytic power is currently validated only for Pearson (lambda=1); use method='simulation'.")
  method <- match.arg(method)
  if (is.null(pdf) && !is.function(pnull)) stop("Supply pnull (CDF) or pdf (PMF).")
  if (is.null(Range)) Range <- c(-Inf,Inf)
  Range <- .rcs_validate_disc_range(Range)
  if (!is.null(support) && any(support != floor(support))) Range <- NULL
  if (length(n)!=1L || !is.finite(n) || n!=floor(n) || n<1)
    stop("'n' must be a positive integer.")
  if (length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=1)
    stop("'alpha' must lie between 0 and 1.")
  if (length(minexpcount)!=1L || !is.finite(minexpcount) || minexpcount<=0)
    stop("'minexpcount' must be positive.")
  if (length(B)!=1L || !is.finite(B) || B!=floor(B) || B<1)
    stop("'B' must be a positive integer.")
  if (method=="simulation") {
    rej <- kval <- dfv <- numeric(B)
    valid <- logical(B)
    task <- function(b) {
      x <- ralt(n)
      if (.rcs_disc_input(x)$n!=n) stop("'ralt(n)' must return exactly n observations.")
      z <- test_disc_1D_gof(x,pnull,phat=phat,
                             minexpcount=minexpcount,Range=Range,alpha=alpha,family=family,lambda=lambda,
                             pdf=pdf,support=support)
      df <- unname(z["df"]); pv <- unname(z["p.value"])
      ok <- is.finite(df) && df>0 && is.finite(pv)
      if (!ok && !(is.finite(df) && df<=0 && is.na(pv)))
        stop("Simulation produced an undefined p-value for a reason other than nonpositive df.")
      c(reject=if (ok) as.numeric(pv<alpha) else 0, K=unname(z["K"]),df=df,valid=as.numeric(ok))
    }
    ctx <- .rcs_power_context(B,task,maxProcessor,parallel.threshold,seed)
    on.exit(ctx$close(),add=TRUE)
    sims <- ctx$execute()
    for (b in seq_len(B)) {
      rej[b] <- sims[[b]][1L]; kval[b] <- sims[[b]][2L]
      dfv[b] <- sims[[b]][3L]; valid[b] <- as.logical(sims[[b]][4L])
    }
    return(data.frame(method=method,K=NA_integer_,df=NA_integer_,
                      mean_K=mean(kval),mean_df=mean(dfv),power=mean(rej),
                      valid_fraction=mean(valid),n_invalid=sum(!valid),
                      power_valid=if(any(valid)) mean(rej[valid]) else NA_real_,
                      power_normal=NA_real_,power_scaled_ncx2=NA_real_))
  }
  # Without alt_cdf/alt_pdf the alternative category probabilities are
  # estimated from the pooled reference samples (bias-corrected below).
  estimate_alt <- is.null(alt_cdf) && is.null(alt_pdf)
  # An automatically sized reference sample supplies the preliminary null
  # estimate and the representative partition. The expected counts use the
  # test size n.
  compute <- function(references) {
    if (any(!vapply(references, function(z) .rcs_disc_input(z)$n==n, logical(1))))
      stop("Each 'ralt(n)' call must return n observations.")
    pnull <- pnull; pdf <- pdf; support <- support; Range <- Range
    alt_cdf <- alt_cdf; alt_pdf <- alt_pdf
    frequency <- any(vapply(references, function(z)
      is.matrix(z) || is.data.frame(z), logical(1)))
    if (frequency) {
      values <- unlist(lapply(references, function(z) .rcs_disc_input(z)$values), use.names=FALSE)
      counts <- unlist(lapply(references, function(z) .rcs_disc_input(z)$counts), use.names=FALSE)
      xref <- cbind(vals=values, x=counts)
      d <- .rcs_disc_input(xref)
      xref <- cbind(vals=d$values, x=d$counts)
    } else {
      xref <- unlist(references,use.names=FALSE)
      d <- .rcs_disc_input(xref)
    }
    if (!is.null(Range) && any(d$values < Range[1L] | d$values > Range[2L]))
      stop("Alternative observations fall outside 'Range'.")
    start <- if (is.null(phat)) NULL else as.numeric(phat(xref))
    if (!is.null(start) && (!length(start) || any(!is.finite(start))))
      stop("'phat' must return a nonempty finite parameter vector.")
    if (is.null(Range)) {
      mapped <- .rcs_disc_category_map(xref, support=support, pnull=pnull, pdf=pdf)
      d <- .rcs_disc_input(mapped$x)
      pnull <- mapped$pnull; pdf <- mapped$pdf
      support <- mapped$support; Range <- mapped$Range
      if (!is.null(alt_pdf)) {
        original_support <- mapped$original_support
        original_alt_pdf <- alt_pdf
        alt_pdf <- function(k, ...) original_alt_pdf(original_support[k], ...)
      }
      if (!is.null(alt_cdf)) {
        original_alt_cdf <- alt_cdf
        mids <- (head(mapped$original_support,-1L)+tail(mapped$original_support,-1L))/2
        alt_cdf <- function(k, ...) original_alt_cdf(ifelse(k<1,-Inf,ifelse(k>=length(mapped$original_support),Inf,mids[pmax(1,pmin(length(mids),floor(k)))])), ...)
      }
    }
    atomic <- .rcs_disc_atomic_cells(d$values,d$counts,Range)
    p0 <- .rcs_disc_probs(pnull,pdf,support,atomic$lower,atomic$upper,start)
    if (any(!is.finite(p0)) || any(p0<0)) stop("Invalid preliminary null probabilities.")
    cells <- .rcs_merge_disc_expected(atomic$lower,atomic$upper,atomic$observed,
                                      n*p0,minexpcount)
    K <- nrow(cells); r <- length(start); df <- K-1L-r
    if (df<=0L) stop("Nonpositive degrees of freedom in representative partition.")
    if (estimate_alt) {
      alt_M <- sum(d$counts)
      q <- vapply(seq_len(K), function(j)
        sum(d$counts[d$values>=cells$lower[j] & d$values<=cells$upper[j]]),
        numeric(1))/alt_M
    } else {
      alt_M <- Inf
      q <- .rcs_disc_probs(alt_cdf,alt_pdf,support,cells$lower,cells$upper,NULL)
    }
    if (any(!is.finite(q)) || any(q<0) || abs(sum(q)-1)>1e-8)
      stop("Invalid alternative cell probabilities.")
    objective <- function(theta=NULL) {
      p <- tryCatch(suppressWarnings(.rcs_disc_probs(pnull,pdf,support,cells$lower,cells$upper,theta)),
                    error=function(e) NULL)
      if (is.null(p) || length(p)!=K || any(!is.finite(p)) || any(p<=0) ||
          abs(sum(p)-1)>1e-8) return(1e100)
      sum((q-p)^2/p)
    }
    theta <- if (r==0L) NULL else .rcs_minpearson(start,objective)
    p <- .rcs_disc_probs(pnull,pdf,support,cells$lower,cells$upper,theta)
    if (any(!is.finite(p)) || any(p<=0) || abs(sum(p)-1)>1e-8)
      stop("Invalid projected null probabilities.")
    fp <- .rcs_gof_moments(q, p, df, n, alpha, M=alt_M, r=r)
    list(value=data.frame(method=method,K=K,df=df,mean_K=NA_real_,mean_df=NA_real_,
                          power=fp$power,
                          valid_fraction=NA_real_,n_invalid=NA_integer_,power_valid=NA_real_,
                          power_normal=fp$power_normal,power_scaled_ncx2=fp$power_scaled_ncx2),
         v=if (estimate_alt) .rcs_cell_variance(q) else 0)
  }
  stream <- .rcs_reference_stream(function(b) ralt(n), seed)
  .rcs_reference_fixed(stream, n, compute)
}
