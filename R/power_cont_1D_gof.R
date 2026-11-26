#' Power of the Pearson goodness-of-fit test
#'
#' Estimates power for ES and EP one-dimensional continuous goodness-of-fit
#' tests over a vector of requested initial cell counts. Power can be obtained
#' analytically or by simulation.
#'
#' @param pnull Null cumulative distribution function.
#' @param qnull Optional null quantile function; when omitted, `pnull` is numerically inverted.
#' @param ralt Alternative random generator accepting the sample size.
#' @param n Test sample size.
#' @param nbins Integer vector of initial numbers of cells. The default
#'   matches `test_cont_1D_gof()`: 7 plus the number of estimated parameters.
#' @param phat Optional null-parameter estimator.
#' @param alt_cdf Alternative cumulative distribution function; required for analytic power.
#' @param alpha Test level.
#' @param method `"analytic"`, `"simulation"`, or `"both"`.
#' @param B Number of simulation replications; ignored for analytic power.
#' @param minexpcount Minimum expected count per final cell.
#' @param Range Known support limits `c(L, U)`. `NULL` is equivalent to
#'   `c(-Inf, Inf)`; either endpoint may be infinite.
#' @return A data frame of ES and EP power results for each requested `nbins`.
#'   Simulation includes `valid_fraction`, `n_invalid`, and `power_valid`
#'   (conditional power among tests with positive df). Invalid tests count
#'   as non-rejections in unconditional `power`.
#' @param bins Optional custom cell boundaries spanning `Range`, as in
#'   `test_cont_1D_gof()`; overrides `nbins`, and ES and EP coincide.
#' @param family Named Cressie--Read member (default pearson); use custom for arbitrary lambda.
#' @param lambda Finite divergence parameter, required for family='custom'.
#' @param maxProcessor Maximum parallel workers; NULL selects automatically.
#' @param parallel.threshold Estimated sequential seconds before automatic parallelization.
#' @param seed Optional integer seed.
#' @noRd
power_cont_1D_gof <- function(pnull, qnull=NULL, ralt, n, nbins=NULL,
                          phat=NULL, alt_cdf=NULL, alpha=.05,
                          method=c("analytic","simulation","both"), B=1000, minexpcount=5, Range=c(-Inf,Inf), family="pearson", lambda=NULL, maxProcessor=NULL, parallel.threshold=30, seed=NULL, verbose=getOption("RChiSquare.verbose", TRUE),
                          bins=NULL) {
  .rcs_set_verbosity(verbose)
  if (identical(method[1L], "both")) {
    mc <- as.list(match.call(expand.dots=FALSE))[-1L]
    mc$method <- NULL
    args <- lapply(mc, eval, envir=parent.frame())
    
    fun <- power_cont_1D_gof
    analytic <- do.call(fun, c(args,list(method="analytic")))
    simulation <- do.call(fun, c(args,list(method="simulation")))
    keys <- unique(as.character(analytic$nbins))
    result <- t(vapply(keys, function(k) {
      a <- analytic[as.character(analytic$nbins)==k,,drop=FALSE]
      b <- simulation[as.character(simulation$nbins)==k,,drop=FALSE]
      c(a$power_normal[match(c("ES","EP"),a$bins)],
        a$power_scaled_ncx2[match(c("ES","EP"),a$bins)],
        b$power[match(c("ES","EP"),b$bins)])
    }, numeric(6)))
    colnames(result) <- c("ES_normal","EP_normal",
      "ES_scaled_ncx2","EP_scaled_ncx2","ES_simulation","EP_simulation")
    rownames(result) <- make.unique(keys)
    attr(result,"details") <- list(analytic=analytic,simulation=simulation)
    return(result)
  }
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  if (method[1L] %in% c("analytic","both") && lambda!=1)
    stop("Analytic power is currently validated only for Pearson (lambda=1); use method='simulation'.")
  method <- match.arg(method)
  custom_bins <- bins
  if (!is.null(custom_bins)) {
    # Custom boundaries, as in test_cont_1D_gof(): ES and EP coincide.
    Rg <- .rcs_validate_range(Range)
    if (!is.numeric(custom_bins) || length(custom_bins)<3L || anyNA(custom_bins) ||
        any(diff(custom_bins)<=0) || custom_bins[1L]!=Rg[1L] ||
        tail(custom_bins,1L)!=Rg[2L])
      stop("bins must be strictly increasing boundaries spanning Range.")
    nbins <- length(custom_bins)-1L
  }
  if (is.null(nbins)) {
    # Same default as the test: 7 plus the number of estimated parameters.
    # The draw used to count them leaves the caller's RNG state unchanged.
    r <- 0L
    if (!is.null(phat)) {
      restore <- .rcs_save_rng()
      r <- length(unlist(phat(ralt(n))))
      restore()
    }
    nbins <- 7L + r
  }
  nbins <- as.integer(nbins)
  Range <- .rcs_validate_range(Range)
  if (any(nbins<2L)) stop("All 'nbins' values must be >= 2.")
  out <- vector("list",2L*length(nbins)); zc <- 0L
  if (method=="analytic") {
    # B is reserved exclusively for simulation replications.
    # Only estimate the alternative CDF empirically when it was not supplied.
    ctl <- .rcs_reference_control()
    acc <- ctl$acc
    M0 <- as.integer(ctl$M0)
    alt_M <- Inf
    draw_reference <- function(M) {
      pieces <- vector("list", ceiling(M / n))
      remaining <- M
      for (i in seq_along(pieces)) {
        z <- ralt(n)
        if (!is.numeric(z) || length(z) != n || any(!is.finite(z)))
          stop("'ralt(n)' must produce n finite numeric observations.")
        take <- min(remaining, n)
        pieces[[i]] <- z[seq_len(take)]
        remaining <- remaining - take
      }
      unlist(pieces, use.names=FALSE)
    }
    if (is.null(alt_cdf)) {
      xref <- draw_reference(M0)
      if (any(xref < Range[1L] | xref > Range[2L]))
        stop("Reference observations fall outside the declared 'Range'.")
      # The pilot determines the representative test partitions. The maximum
      # estimated Bernoulli variance over all requested cells determines M.
      pref0 <- if (is.null(phat)) NULL else phat(xref)
      phref0 <- if (is.null(phat)) NULL else function(z) pref0
      pilot_bins <- lapply(nbins, function(k) {
        if (!is.null(custom_bins)) return(list(ES=custom_bins))
        make_bins_cont_1D_gof(xref[seq_len(min(n,length(xref)))],
                              pnull,qnull,phref0,k,minexpcount,Range)
      })
      vmax <- max(vapply(unlist(pilot_bins, recursive=FALSE), function(br) {
        pi <- .rcs_counts(xref, br) / length(xref)
        max(pi * (1 - pi))
      }, numeric(1)))
      M <- .rcs_reference_target(vmax)
      if (M > M0) xref <- c(xref, draw_reference(M - M0))
      if (any(xref < Range[1L] | xref > Range[2L]))
        stop("Reference observations fall outside the declared 'Range'.")
      empirical_cdf <- stats::ecdf(xref)
      alt_cdf <- function(z, ...) empirical_cdf(z)
      alt_M <- length(xref)
    } else {
      # Known alternative probabilities need no Monte Carlo reference. For a
      # composite null, however, the representative cells and the optimizer
      # start use phat; estimate it from a large reference sample (as when
      # alt_cdf is unknown) rather than from one test-size sample, which
      # would make the analytic power depend on the seed.
      xref <- if (is.null(phat)) ralt(n) else draw_reference(M0)
      if (!is.numeric(xref) || any(!is.finite(xref)) ||
          (is.null(phat) && length(xref)!=n))
        stop("'ralt(n)' must produce n finite numeric observations.")
      if (any(xref < Range[1L] | xref > Range[2L]))
        stop("Reference observations fall outside the declared 'Range'.")
    }
    pref <- if (is.null(phat)) NULL else phat(xref)
    phref <- if (is.null(phat)) NULL else function(z) pref
  }
  if (method=="simulation") {
    task <- function(b) {
      x <- ralt(n)
      lapply(nbins,function(k) test_cont_1D_gof(x,pnull,qnull,phat,k,minexpcount,Range,alpha,family=family,lambda=lambda,bins=custom_bins))
    }
    ctx <- .rcs_power_context(B,task,maxProcessor,parallel.threshold,seed)
    on.exit(ctx$close(),add=TRUE)
    simulations <- ctx$execute()
  }
  for (k in nbins) {
    if (method=="simulation") {
      rej <- matrix(0,B,2L); kval <- matrix(NA_real_,B,2L); dfv <- kval
      for (b in seq_len(B)) {
        z <- simulations[[b]][[match(k,nbins)]]
        rej[b,] <- z[,"reject"]; kval[b,] <- z[,"K"]; dfv[b,] <- z[,"df"]
      }
      for (j in 1:2) {
        valid <- is.finite(dfv[,j]) & dfv[,j]>0
        zc <- zc+1L
        out[[zc]] <- data.frame(method=method,bins=c("ES","EP")[j],nbins=k,
          K=NA_integer_,df=NA_integer_,mean_K=mean(kval[,j]),
          mean_df=mean(dfv[,j]),power=mean(rej[,j]),
          valid_fraction=mean(valid),n_invalid=sum(!valid),
          power_valid=if(any(valid)) mean(rej[valid,j]) else NA_real_,
          power_normal=NA_real_,power_scaled_ncx2=NA_real_)
      }
    } else {
      # Representative bins: phat from a large alternative reference sample, but test sample size n.
      if (!is.null(custom_bins)) {
        # Merge the custom cells by null expected counts, as the test does.
        E <- n*.rcs_cell_probs(pnull,custom_bins,pref)
        if (any(!is.finite(E)) || any(E<0))
          stop("Invalid null expected counts for custom bins.")
        merged <- .rcs_merge_expected(custom_bins,E,minexpcount)$breaks
        bins <- list(ES=merged,EP=merged)
      } else {
        xdummy <- if (is.null(phref)) ralt(n) else xref[seq_len(min(n,length(xref)))]
        bins <- make_bins_cont_1D_gof(xdummy,pnull,qnull,phref,k,minexpcount,Range)
      }
      for (j in 1:2) {
        br <- bins[[j]]
        pa <- power_analytic_gof(pnull,alt_cdf,br,n,alpha,start=pref,
                                 alt_sample_size=alt_M)
        zc<-zc+1L; out[[zc]]<-data.frame(method=method,bins=c("ES","EP")[j],nbins=k,K=length(br)-1L,df=pa$df,mean_K=NA_real_,mean_df=NA_real_,power=pa$power,valid_fraction=NA_real_,n_invalid=NA_integer_,power_valid=NA_real_,power_normal=pa$power_normal,power_scaled_ncx2=pa$power_scaled_ncx2)
      }
    }
  }
  do.call(rbind,out)
}
