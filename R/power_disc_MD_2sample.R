#' Power of the multidimensional discrete two-sample Pearson test
#'
#' @description Estimates power using the analytic fixed-alternative
#'   approximation averaged over reference merged partitions, or by simulation
#'   of the complete test. Generator returns `list(x=raw_matrix,y=raw_matrix)`,
#'   `list(vals=coordinate_matrix,x=counts1,y=counts2)`, or a frequency matrix
#'   with d coordinate columns followed by two count columns.
#' @param rxy Generator, preferably `function(n,m)`. A zero-argument generator
#'   is also supported. Optional `xparam` and `yparam` are passed if supplied.
#' @param n,m Sample sizes; inferred from the first generated dataset when omitted.
#' @param xparam,yparam Optional generator parameters.
#' @param alpha Significance level.
#' @param method `"analytic"` (default), `"simulation"`, or `"both"`.
#' @param p.method Calibration of the simulated tests: 'chisq' or
#'   'permutation' (simulation only).
#' @param B.permutation Number of permutations per simulated test.
#' @param B Number of simulation replications; not used by analytic power.
#' @param minexpcount Minimum pooled count used by the test.
#' @param maxbins Maximum number of merged cells.
#' @return Data frame with estimated power, mean K and df, validity diagnostics.
#'   Analytic power uses the mean and variance of the statistic under the
#'   alternative (noncentrality n*m/(n+m) * sum((q-r)^2 / w), with
#'   w=(n*q+m*r)/(n+m)) and a moment-matched scaled noncentral chi-square
#'   (Satterthwaite when infeasible). Reference probabilities are estimated
#'   from automatically sized generated reference data and corrected for
#'   their first-order estimation bias. `power_normal` and `power_scaled_ncx2` report the
#'   normal and scaled noncentral chi-square approximations.
#' @param family Named Cressie--Read member (default pearson); use custom for arbitrary lambda.
#' @param lambda Finite divergence parameter, required for family='custom'.
#' @param maxProcessor Maximum parallel workers; NULL selects automatically.
#' @param parallel.threshold Estimated sequential seconds before automatic parallelization.
#' @param seed Optional integer seed, reproducible across worker counts.
#' @param verbose Whether to display informational progress and timing messages; defaults to option RChiSquare.verbose.
#' @noRd
power_disc_MD_2sample <- function(rxy,n,m,xparam=NULL,yparam=NULL,
                                  alpha=.05,method=c("analytic","simulation","both"),
                                  B=1000,minexpcount=5,maxbins=Inf, family="pearson", lambda=NULL, maxProcessor=NULL, parallel.threshold=30, seed=NULL, verbose=getOption("RChiSquare.verbose", TRUE),
                                  p.method=c("chisq","permutation"), B.permutation=999L) {
  .rcs_set_verbosity(verbose)
  if (length(xparam)>1L || length(yparam)>1L) {
    # Resolve all supplied arguments before serializing work to PSOCK workers.
    # In particular, rxy must be captured as a function object rather than
    # looked up by name in the worker's (different) global environment.
    original <- match.call(expand.dots=FALSE)
    caller <- parent.frame()
    args <- lapply(as.list(original)[-1L], eval, envir=caller)
    # Capture the effective replication count for every scalar curve point.
    if (identical(method[1L], "simulation")) args$B <- B
    args$xparam <- NULL
    args$yparam <- NULL
    args$maxProcessor <- getOption("RChiSquare.curve.inner.maxProcessor", 1L)
    args$seed <- NULL
    scalar_power <- power_disc_MD_2sample
    evaluate <- function(xp,yp) {
      callargs <- args
      callargs$xparam <- xp
      callargs$yparam <- yp
      do.call(scalar_power, callargs)
    }
    return(.rcs_power_curve(xparam,yparam,evaluate,maxProcessor,parallel.threshold,seed))
  }
  # Infer omitted sizes from the first generated dataset, retaining it for
  # the first replication rather than silently discarding it.
  first_sample <- NULL
  if (missing(n) || missing(m)) {
    if (!is.function(rxy)) stop("'rxy' must be a function.")
    first_sample <- .rcs_call_rxy(rxy,xparam,yparam)
    if (is.list(first_sample) && !is.data.frame(first_sample) &&
        all(c("x","y","vals") %in% names(first_sample))) {
      inferred <- c(sum(first_sample$x),sum(first_sample$y))
    } else if (is.matrix(first_sample) || is.data.frame(first_sample)) {
      if (ncol(first_sample)<3L) stop("Generator frequency table needs count columns.")
      inferred <- c(sum(first_sample[,ncol(first_sample)-1L]),
                    sum(first_sample[,ncol(first_sample)]))
    } else if (is.list(first_sample) &&
               all(c("x","y") %in% names(first_sample))) {
      inferred <- c(if (is.list(first_sample$x)) length(first_sample$x[[1L]]) else NROW(first_sample$x),
                    if (is.list(first_sample$y)) length(first_sample$y[[1L]]) else NROW(first_sample$y))
    } else stop("Generator must return raw samples or a frequency table to infer n and m.")
    if (missing(n)) n <- inferred[1L]
    if (missing(m)) m <- inferred[2L]
  }
  if (identical(method[1L], "both")) {
    # Analytic and simulation results, one row each.
    mc <- as.list(match.call(expand.dots=FALSE))[-1L]
    mc$method <- NULL
    args <- lapply(mc, eval, envir=parent.frame())
    args$n <- n; args$m <- m
    sim <- do.call(power_disc_MD_2sample, c(args, list(method="simulation")))
    args$p.method <- NULL; args$B.permutation <- NULL
    ana <- do.call(power_disc_MD_2sample, c(args, list(method="analytic")))
    return(rbind(ana, sim))
  }
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  if (method[1L]=="analytic" && lambda!=1)
    stop("Analytic power is currently validated only for Pearson (lambda=1); use method='simulation'.")
  method <- match.arg(method)
  p.method <- match.arg(p.method)
  if (p.method=="permutation" && method!="simulation")
    stop("Permutation calibration is supported only for simulation power.")
  if (p.method=="permutation") .rcs_check_pmethod(p.method,B.permutation)
  for (nm in c("n","m","B")) {
    v <- get(nm)
    if (!is.numeric(v) || length(v)!=1L || !is.finite(v) ||
        v<1 || v!=floor(v)) stop(sprintf("'%s' must be a positive integer.",nm))
  }
  if (!is.numeric(alpha) || length(alpha)!=1L || !is.finite(alpha) ||
      alpha<=0 || alpha>=1) stop("'alpha' must be in (0,1).")
  if (!is.numeric(minexpcount) || length(minexpcount)!=1L ||
      !is.finite(minexpcount) || minexpcount<=0)
    stop("'minexpcount' must be positive.")
  if (!is.numeric(maxbins) || length(maxbins)!=1L || is.na(maxbins) ||
      maxbins<2 || (is.finite(maxbins) && maxbins!=floor(maxbins)))
    stop("'maxbins' must be an integer >= 2 or Inf.")
  if (!is.function(rxy)) stop("'rxy' must be a function.")
  fml <- names(formals(rxy))
  gen <- function() {
    if (all(c("n","m") %in% fml)) {
      z <- .rcs_call_rxy(rxy,xparam,yparam,n,m,with_sizes=TRUE)
    } else {
      z <- .rcs_call_rxy(rxy,xparam,yparam)
    }
    check_sample(z)
    z
  }
  check_sample <- function(z) {
    if (is.list(z) && !is.data.frame(z) && !is.null(z$vals)) {
      if (sum(z$x)!=n || sum(z$y)!=m)
        stop("Generator must return constant sample sizes (incorrect sample totals).")
    } else if (is.list(z) && !is.data.frame(z) &&
               all(c("x","y") %in% names(z))) {
      if ((if (is.list(z$x)) length(z$x[[1L]]) else NROW(z$x))!=n ||
          (if (is.list(z$y)) length(z$y[[1L]]) else NROW(z$y))!=m)
        stop("Generator must return constant sample sizes (incorrect raw sample sizes).")
    } else if (is.matrix(z) || is.data.frame(z)) {
      if (ncol(z)<3L || sum(z[,ncol(z)-1L])!=n ||
          sum(z[,ncol(z)])!=m)
        stop("Generator must return constant sample sizes (incorrect sample totals).")
    } else stop("Generator must return raw samples, a frequency list or a frequency matrix.")
    invisible(TRUE)
  }
  unpack <- function(z) {
    if (is.list(z) && !is.data.frame(z) && !is.null(z$vals)) {
      vals <- as.matrix(z$vals); cx <- z$x; cy <- z$y
    } else if (is.list(z) && !is.data.frame(z)) {
      a <- as.matrix(z$x); b <- as.matrix(z$y)
      vals <- rbind(a,b)
      cx <- c(rep.int(1,nrow(a)),rep.int(0,nrow(b)))
      cy <- c(rep.int(0,nrow(a)),rep.int(1,nrow(b)))
    } else {
      z <- as.matrix(z)
      vals <- z[,seq_len(ncol(z)-2L),drop=FALSE]
      cx <- z[,ncol(z)-1L]; cy <- z[,ncol(z)]
    }
    list(vals=vals,x=as.numeric(cx),y=as.numeric(cy))
  }
  run_test <- function(z, pm="chisq") {
    if (is.list(z) && !is.data.frame(z) && is.null(z$vals))
      test_disc_MD_2sample(if (is.list(z$x)) do.call(cbind,z$x) else z$x,
                           if (is.list(z$y)) do.call(cbind,z$y) else z$y,minexpcount=minexpcount,
                           alpha=alpha,maxbins=maxbins,family=family,lambda=lambda,
                           p.method=pm,B=B.permutation)
    else test_disc_MD_2sample(z,minexpcount=minexpcount,
                              alpha=alpha,maxbins=maxbins,family=family,lambda=lambda,
                              p.method=pm,B=B.permutation)
  }
  if (method=="simulation") {
    rejected <- kval <- dfv <- rep(NA_real_,B)
    task <- function(b) {
      z <- if (b==1L && !is.null(first_sample)) first_sample else gen()
      if (b==1L && !is.null(first_sample)) check_sample(z)
      t <- run_test(z, p.method)
      unname(t[c("reject","K","df")])
    }
    ctx <- .rcs_power_context(B,task,maxProcessor,parallel.threshold,seed)
    on.exit(ctx$close(),add=TRUE)
    sims <- ctx$execute()
    for (b in seq_len(B)) {
      rejected[b] <- sims[[b]][1L]
      kval[b] <- sims[[b]][2L]
      dfv[b] <- sims[[b]][3L]
    }
    valid <- is.finite(dfv) & dfv>0
    return(data.frame(method=method,K=NA_integer_,df=NA_integer_,
                      mean_K=mean(kval),mean_df=mean(dfv),
                      power=mean(rejected),valid_fraction=mean(valid),
                      n_invalid=sum(!valid),
                      power_valid=if(any(valid)) mean(rejected[valid]) else NA_real_,
                      power_normal=NA_real_,power_scaled_ncx2=NA_real_))
  }
  # Analytic power. Pooled reference frequencies on the union of observed
  # support points estimate the alternative probabilities of every
  # reference partition.
  stream <- .rcs_reference_stream(function(b) {
    if (b==1L && !is.null(first_sample)) {
      check_sample(first_sample); first_sample
    } else gen()
  }, seed)
  d <- NULL
  key <- function(v) do.call(paste, c(as.data.frame(v), sep="\r"))
  make_pool <- function(refs) {
    us <- lapply(refs, unpack)
    if (is.null(d)) d <<- ncol(us[[1L]]$vals)
    if (any(vapply(us, function(u) ncol(u$vals)!=d, logical(1))))
      stop("Generator changed the dimension.")
    allvals <- do.call(rbind,lapply(us,`[[`,"vals"))
    allkey <- key(allvals)
    first_row <- !duplicated(allkey)
    labels <- allvals[first_row,,drop=FALSE]
    ix <- match(allkey, allkey[first_row])
    cx <- unlist(lapply(us,`[[`,"x"), use.names=FALSE)
    cy <- unlist(lapply(us,`[[`,"y"), use.names=FALSE)
    qcounts <- rcounts <- numeric(nrow(labels))
    sx <- rowsum(cx,ix,reorder=TRUE); sy <- rowsum(cy,ix,reorder=TRUE)
    qcounts[as.integer(rownames(sx))] <- sx[,1L]
    rcounts[as.integer(rownames(sy))] <- sy[,1L]
    R <- length(refs)
    list(labels=labels, q0=qcounts/(R*n), r0=rcounts/(R*m), Mx=R*n, My=R*m)
  }
  partition <- function(z) {
    u <- unpack(z)
    if (is.null(d)) d <<- ncol(u$vals)
    attr(run_test(z),"cells")
  }
  cell_qr <- function(cell, pool) {
    labels <- pool$labels
    levels <- cell$grid_levels
    dims <- vapply(levels,length,integer(1))
    # Assign each reference support point to the nearest coordinate level
    # in this partition; points at observed levels map exactly.
    ix <- matrix(0L,nrow(labels),d)
    for (j in seq_len(d)) {
      lev <- levels[[j]]
      ix[,j] <- vapply(labels[,j],function(v) which.min(abs(lev-v)),integer(1))
    }
    stride <- cumprod(c(1,dims[-length(dims)]))
    grid_index <- 1L + as.vector((ix-1L) %*% stride)
    group <- integer(nrow(cell$grid))
    for (j in seq_along(cell$grid_members))
      group[cell$grid_members[[j]]] <- j
    dest <- group[grid_index]
    K <- length(cell$x)
    q <- as.numeric(rowsum(pool$q0,dest,reorder=TRUE))
    r <- as.numeric(rowsum(pool$r0,dest,reorder=TRUE))
    # rowsum omits empty groups; restore their zero probabilities.
    qfull <- rfull <- numeric(K)
    used <- sort(unique(dest))
    qfull[used] <- q; rfull[used] <- r
    list(q=qfull, r=rfull)
  }
  probe <- function(cell, pool) {
    qr <- cell_qr(cell, pool); .rcs_cell_variance(qr$q, qr$r)
  }
  evaluate_partition <- function(cell, pool) {
    res <- matrix(NA_real_, 1L, 6L, dimnames=list(NULL,
                  c("power","normal","scaled","K","df","sparse")))
    qr <- cell_qr(cell, pool); q <- qr$q; r <- qr$r
    K <- length(q)
    res[1L,"K"] <- K; res[1L,"df"] <- K-1L
    res[1L,"sparse"] <- any(pmin(n,m)/(n+m)*(cell$x+cell$y) < 5)
    if (K<2L) { res[1L,c("power","normal","scaled")] <- 0; return(res) }
    w <- (n*q+m*r)/(n+m)
    if (any(w==0 & q!=r)) stop("Inconsistent zero pooled probability.")
    keep <- w>0
    # Same fixed-alternative approximation as the other two-sample routines,
    # with q and r estimated from the pooled reference observations.
    core <- .rcs_twosample_core(q[keep],r[keep],n,m,alpha,Mx=pool$Mx,My=pool$My)
    if (!is.null(core)) {
      res[1L,"power"] <- core$power
      res[1L,"normal"] <- core$power_normal
      res[1L,"scaled"] <- core$power_scaled_ncx2
    }
    res
  }
  avg <- .rcs_reference_average(stream, min(n,m), make_pool, partition, probe, evaluate_partition)
  vals <- attr(avg,"values")
  sparse <- mean(vals[1L,"sparse",] > 0)
  if (sparse > 0) warning(sprintf(
    "Analytic power may be inaccurate: %.1f%% of reference partitions have expected counts below 5 in the smaller sample; consider method='simulation'.",
    100*sparse),call.=FALSE)
  data.frame(method=method,K=NA_integer_,df=NA_integer_,
             mean_K=mean(vals[1L,"K",]),mean_df=mean(vals[1L,"df",]),
             power=unname(avg[1L,"power"]),
             valid_fraction=unname(attr(avg,"valid")[1L]),
             n_invalid=sum(!is.finite(vals[1L,"power",])),
             power_valid=unname(avg[1L,"power"]),
             power_normal=unname(avg[1L,"normal"]),
             power_scaled_ncx2=unname(avg[1L,"scaled"]))
}
