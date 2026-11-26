#' Power of the Pearson two-sample chi-square test
#'
#' Estimates power for ES and EP one-dimensional continuous two-sample tests
#' over a vector of requested initial cell counts. For analytic ES power, the
#' reference pooled sample is evaluated at endpoint probabilities `1 / (n + m)`
#' and `1 - 1 / (n + m)`, where `n` and `m` are the requested test sample sizes.
#'
#' @param rxy Generator returning `list(x=..., y=...)`.
#' @param n Size of the first sample.
#' @param m Size of the second sample.
#' @param nbins Integer vector of initial numbers of cells; the default 7
#'   matches `test_cont_1D_2sample()`.
#' @param xparam Optional parameter passed to `rxy`.
#' @param yparam Optional parameter passed to `rxy`.
#' @param alpha Test level.
#' @param method `"analytic"`, `"simulation"`, or `"both"`.
#' @param B Number of simulation replications; not used by analytic power,
#'   whose reference data are sized automatically.
#' @param minexpcount Minimum pooled count per final cell.
#' @param Range Length-two support, `c(L, U)`, allowing either endpoint to be infinite.
#' @return A data frame of ES and EP power results for each requested `nbins`.
#' @param family Named Cressie--Read member (default pearson); use custom for arbitrary lambda.
#' @param lambda Finite divergence parameter, required for family='custom'.
#' @param maxProcessor Maximum parallel workers; NULL selects automatically.
#' @param parallel.threshold Estimated sequential seconds before automatic parallelization.
#' @param seed Optional integer seed, reproducible across worker counts.
#' @param verbose Whether to display informational progress and timing messages; defaults to option RChiSquare.verbose.
#' @param maxbins Maximum number of final cells, as in `test_cont_1D_2sample()`.
#' @param bins Optional custom cell boundaries spanning `Range`, as in
#'   `test_cont_1D_2sample()`; overrides `nbins`, and ES and EP coincide.
#' @param p.method Calibration method for simulated tests: 'chisq' or 'permutation'.
#' @param B.permutation Number of permutations per simulated test.
#' @noRd
power_cont_1D_2sample <- function(rxy, n, m, nbins=7L, xparam=NULL, yparam=NULL,
                              alpha=.05, method=c("analytic","simulation","both"),
                              B=1000, minexpcount=5,
                              Range=c(-Inf,Inf), family="pearson", lambda=NULL, maxProcessor=NULL, parallel.threshold=30, seed=NULL, verbose=getOption("RChiSquare.verbose", TRUE),
                              p.method=c("chisq","permutation"), B.permutation=999L,
                              maxbins=Inf, bins=NULL) {
  .rcs_set_verbosity(verbose)
  # Infer omitted sample sizes from one generated alternative dataset.  This
  # supports generators such as function(a,b) list(x=rnorm(100),y=rnorm(200,a)).
  if (missing(n) || missing(m)) {
    xp <- if (length(xparam)) xparam[[1L]] else NULL
    yp <- if (length(yparam)) yparam[[1L]] else NULL
    probe <- .rcs_call_rxy(rxy, xp, yp)
    if (!is.list(probe) || length(probe)!=2L ||
        is.null(probe[[1L]]) || is.null(probe[[2L]]))
      stop("'rxy' must return list(x=..., y=...) to infer n and m.")
    if (missing(n)) n <- length(probe[[1L]])
    if (missing(m)) m <- length(probe[[2L]])
  }
  if (length(n)!=1L || length(m)!=1L || !is.finite(n) ||
      !is.finite(m) || n<2 || m<2 || n!=floor(n) || m!=floor(m))
    stop("'n' and 'm' must be sample sizes of at least two.")
  if (length(xparam)>1L || length(yparam)>1L) {
    # Resolve all supplied arguments before serializing work to PSOCK workers.
    # In particular, rxy must be captured as a function object rather than
    # looked up by name in the worker's (different) global environment.
    original <- match.call(expand.dots=FALSE)
    caller <- parent.frame()
    args <- lapply(as.list(original)[-1L], eval, envir=caller)
    args$n <- n; args$m <- m
    # Capture the effective replication count for every scalar curve point.
    if (method[1L] %in% c("simulation", "both")) args$B <- B
    args$xparam <- NULL
    args$yparam <- NULL
    args$maxProcessor <- getOption("RChiSquare.curve.inner.maxProcessor", 1L)
    args$seed <- NULL
    scalar_power <- power_cont_1D_2sample
    evaluate <- function(xp,yp) {
      callargs <- args
      callargs$xparam <- xp
      callargs$yparam <- yp
      do.call(scalar_power, callargs)
    }
    return(.rcs_power_curve(xparam,yparam,evaluate,maxProcessor,parallel.threshold,seed))
  }
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  if (method[1L] %in% c("analytic", "both") && lambda!=1)
    stop("Analytic power is currently validated only for Pearson (lambda=1); use method='simulation'.")
  method <- match.arg(method)
  if (!is.null(bins)) {
    # Custom boundaries, as in test_cont_1D_2sample(): ES and EP coincide.
    Range <- .rcs_validate_range(Range)
    if (!is.numeric(bins) || length(bins)<3L || anyNA(bins) ||
        any(diff(bins)<=0) || bins[1L]!=Range[1L] || tail(bins,1L)!=Range[2L])
      stop("bins must be strictly increasing boundaries spanning Range.")
    nbins <- length(bins)-1L
  }
  nbins <- as.integer(nbins)
  p.method <- match.arg(p.method)
  if (p.method=="permutation" && method!="simulation")
    stop("Permutation calibration is supported only for simulation power.")
  if (p.method=="permutation") .rcs_check_pmethod(p.method,B.permutation)
  gen <- function() {
    # Forward n and m to generators that declare them.
    z <- .rcs_call_rxy(rxy,xparam,yparam,n,m,with_sizes=TRUE)
    if (is.list(z) && length(z)==2L && is.null(names(z))) names(z) <- c("x","y")
    if (!is.list(z) || is.null(z$x) || is.null(z$y) ||
        length(z$x)!=n || length(z$y)!=m)
      stop("Generator must return constant sizes n and m.")
    z
  }
  out <- list(); zc <- 0L
  if(method %in% c("analytic", "both")) {
    # Representative partitions and alternative cell probabilities from an
    # automatically sized pooled reference sample.
    N <- n+m
    Range <- .rcs_validate_range(Range)
    compute <- function(refs) {
      xr <- unlist(lapply(refs, `[[`, "x"),use.names=FALSE)
      yr <- unlist(lapply(refs, `[[`, "y"),use.names=FALSE)
      if (any(c(xr,yr) < Range[1L] | c(xr,yr) > Range[2L]))
        stop("Reference observations fall outside the declared 'Range'.")
      rows <- list(); v <- 0
      for (k in nbins) {
        if (!is.null(bins)) {
          es <- ep <- bins
        } else {
          es <- .rcs_es_breaks_2sample(c(xr,yr),k,N,Range)
          ep <- as.numeric(quantile(c(xr,yr),seq(0,1,length.out=k+1L),
                                    names=FALSE,type=8))
          ep[c(1,k+1L)] <- Range
        }
        for (j in 1:2) {
          br <- list(es,ep)[[j]]
          q0 <- .rcs_counts(xr,br)/length(xr)
          r0 <- .rcs_counts(yr,br)/length(yr)
          # Merge with the same rule as the test (make_bins_cont_1D_2sample):
          # smaller-sample expected count min(n,m)*pooled/(n+m), here using
          # expected rather than observed counts.
          br <- .rcs_merge_pooled(br,n*q0,m*r0,minexpcount,maxbins)$breaks
          if (length(br) < 3L) {
            rows[[length(rows)+1L]] <- data.frame(method="analytic",bins=c("ES","EP")[j],
              nbins=k,K=1L,df=0L,mean_K=NA_real_,mean_df=NA_real_,
              power=NA_real_,valid_fraction=NA_real_,n_invalid=NA_integer_,
              power_valid=NA_real_,power_normal=NA_real_,power_scaled_ncx2=NA_real_)
            next
          }
          pa <- power_analytic_2sample(rxy,xparam,yparam,br,n,m,alpha,
                                       reference=refs)
          v <- max(v, .rcs_cell_variance(pa$q, pa$r))
          rows[[length(rows)+1L]] <- data.frame(method="analytic",bins=c("ES","EP")[j],
            nbins=k,K=pa$K,df=pa$df,mean_K=NA_real_,mean_df=NA_real_,
            power=pa$power,valid_fraction=NA_real_,n_invalid=NA_integer_,
            power_valid=NA_real_,power_normal=pa$power_normal,
            power_scaled_ncx2=pa$power_scaled_ncx2)
        }
      }
      list(value=rows, v=v)
    }
    stream <- .rcs_reference_stream(function(b) gen(), seed)
    analytic_rows <- .rcs_reference_fixed(stream, min(n,m), compute)
    analytic_k <- vapply(analytic_rows, function(z) z$nbins, numeric(1))
  }
  if (method %in% c("simulation", "both")) {
    ctx <- .rcs_power_context(B, function(b) gen(), maxProcessor, parallel.threshold, seed)
    on.exit(ctx$close(),add=TRUE)
    datasets <- ctx$execute()
  }
  for(k in nbins) {
    if (method %in% c("simulation", "both")) {
      rej <- kval <- dfv <- matrix(NA_real_, B, 2L)
      for (b in seq_len(B)) {
        z <- datasets[[b]]
        a <- test_cont_1D_2sample(z$x,z$y,k,minexpcount,Range,alpha,
                                  family=family,lambda=lambda,
                                  p.method=p.method,B=B.permutation,
                                  bins=bins,maxbins=maxbins)
        rej[b,] <- a[,"reject"]; kval[b,] <- a[,"K"]; dfv[b,] <- a[,"df"]
      }
      for (j in 1:2) {
        valid <- is.finite(dfv[,j]) & dfv[,j]>0
        zc <- zc+1L
        out[[zc]] <- data.frame(method="simulation", bins=c("ES","EP")[j],
          nbins=k, K=NA_integer_,df=NA_integer_,mean_K=mean(kval[,j]),
          mean_df=mean(dfv[,j]),power=mean(rej[,j]),
          valid_fraction=mean(valid),n_invalid=sum(!valid),
          power_valid=if (any(valid)) mean(rej[valid,j]) else NA_real_,
          power_normal=NA_real_,power_scaled_ncx2=NA_real_)
      }
    }
    if (method %in% c("analytic", "both")) {
      for (row in analytic_rows[analytic_k==k]) {
        zc <- zc+1L
        out[[zc]] <- row
      }
    }
  }
  do.call(rbind,out)
}
