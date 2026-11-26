#' Power of the discrete Pearson two-sample chi-square test
#'
#' Estimates power by repeated complete tests or by a reference-partition analytic
#' approximation. The generator must return either two raw samples in a list
#' (`x`, `y`) or discrete frequency data as `list(x=counts,y=counts,vals=labels)`
#' or a three-column matrix (labels, x counts, y counts). For a list without
#' `vals`, x and y are interpreted as raw observations. Category labels can be
#' arbitrary finite numeric values. Adjacent cells are merged using pooled
#' observed counts, as in `test_disc_1D_2sample()`.
#'
#' @param rxy Function generating one two-sample dataset. Preferred signature
#'   is `function(n,m)` (or `function(n,m,xparam,yparam)` when parameters
#'   are supplied). Legacy zero-argument generators remain supported, with
#'   returned sample totals checked against `n` and `m`.
#' @param n,m Total observations in the first and second samples; inferred from the first generated dataset when omitted.
#' @param xparam,yparam Optional parameters passed to `rxy`.
#' @param alpha Significance level.
#' @param method `"analytic"`, `"simulation"`, or `"both"`.
#' @param B Number of simulation replications; not used by analytic power.
#' @param minexpcount Minimum pooled observed count per cell.
#' @param Range Optional numeric category limits.
#' @param nbins Optional vector of maximum numbers of categories; defaults to
#'   `Inf` (no cap). For example, `c(50,10)` gives large/small partitions.
#' @param maxbins Same as `nbins`, under the name used by the tests.
#' @param p.method Calibration of the simulated tests: 'chisq' or
#'   'permutation' (simulation only).
#' @param B.permutation Number of permutations per simulated test.
#' @return Data frame with estimated power and partition diagnostics. Analytic
#'   power averages the fixed-alternative approximation (scaled noncentral
#'   chi-square, or Satterthwaite when infeasible) over reference partitions,
#'   using bias-corrected estimated alternative category probabilities. A
#'   test with one final cell counts as a non-rejection.
#' @param family Named Cressie--Read member (default pearson); use custom for arbitrary lambda.
#' @param lambda Finite divergence parameter, required for family='custom'.
#' @param maxProcessor Maximum parallel workers; NULL selects automatically.
#' @param parallel.threshold Estimated sequential seconds before automatic parallelization.
#' @param seed Optional integer seed, reproducible across worker counts.
#' @param verbose Whether to display informational progress and timing messages; defaults to option RChiSquare.verbose.
#' @noRd
power_disc_1D_2sample <- function(rxy, n, m, xparam=NULL, yparam=NULL,
                                  alpha=.05, method=c("analytic","simulation","both"),
                                  B=1000, minexpcount=5,
                                  Range=NULL, nbins=Inf, family="pearson", lambda=NULL, maxProcessor=NULL, parallel.threshold=30, seed=NULL, verbose=getOption("RChiSquare.verbose", TRUE),
                                  maxbins=NULL, p.method=c("chisq","permutation"),
                                  B.permutation=999L) {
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
    scalar_power <- power_disc_1D_2sample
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
      inferred <- c(NROW(first_sample$x),NROW(first_sample$y))
    } else stop("Generator must return raw samples or a frequency table to infer n and m.")
    if (missing(n)) n <- inferred[1L]
    if (missing(m)) m <- inferred[2L]
  }
  # maxbins is the name used by the tests; nbins is kept for compatibility.
  if (!is.null(maxbins)) {
    if (!missing(nbins)) stop("Specify maxbins or nbins, not both.")
    nbins <- maxbins
  }
  if (identical(method[1L], "both")) {
    # Analytic and simulation results, one row each per maximum cell count.
    mc <- as.list(match.call(expand.dots=FALSE))[-1L]
    mc$method <- NULL; mc$maxbins <- NULL
    args <- lapply(mc, eval, envir=parent.frame())
    args$n <- n; args$m <- m; args$nbins <- nbins
    sim <- do.call(power_disc_1D_2sample, c(args, list(method="simulation")))
    args$p.method <- NULL; args$B.permutation <- NULL
    ana <- do.call(power_disc_1D_2sample, c(args, list(method="analytic")))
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
      alpha<=0 || alpha>=1) stop("'alpha' must lie in (0,1).")
  if (!is.numeric(minexpcount) || length(minexpcount)!=1L ||
      !is.finite(minexpcount) || minexpcount<=0)
    stop("'minexpcount' must be positive.")
  if (!is.numeric(nbins) || !length(nbins) || anyNA(nbins) ||
      any(nbins<2) || any(is.finite(nbins) & nbins!=floor(nbins)))
    stop("'nbins' must contain integers >= 2 or Inf.")
  if (!is.null(Range) && (!is.numeric(Range) || length(Range)!=2L ||
      anyNA(Range) || Range[1]>Range[2]))
    stop("'Range' must be ordered numeric limits.")

  # Prefer generators whose named n/m arguments control the actual sample sizes.
  # Keep the original zero-argument and (xparam,yparam) conventions.
  fml <- names(formals(rxy))
  takes_sizes <- all(c("n","m") %in% fml)
  gen <- function() {
    if (takes_sizes) {
      z <- .rcs_call_rxy(rxy,xparam,yparam,n,m,with_sizes=TRUE)
    } else {
      z <- .rcs_call_rxy(rxy,xparam,yparam)
    }
    check_sample(z)
    z
  }
  check_sample <- function(z) {
    if (is.list(z) && !is.data.frame(z) &&
        all(c("x","y","vals") %in% names(z))) {
      if (sum(z$x)!=n || sum(z$y)!=m)
        stop("Generator must return constant sample sizes (incorrect sample totals).")
    } else if (is.matrix(z) || is.data.frame(z)) {
      if (ncol(z)!=3L || sum(z[,2])!=n || sum(z[,3])!=m)
        stop("Generator must return constant sample sizes (incorrect sample totals).")
    } else if (is.list(z) && all(c("x","y") %in% names(z))) {
      if (length(z$x)!=n || length(z$y)!=m)
        stop("Generator must return constant sample sizes (incorrect raw sample sizes).")
    } else stop("Generator must return list(x,y), list(x,y,vals), or a three-column table.")
    invisible(TRUE)
  }
  call_test <- function(z,k,pm="chisq") {
    if (is.list(z) && !is.data.frame(z) &&
        all(c("x","y","vals") %in% names(z)))
      test_disc_1D_2sample(z,minexpcount=minexpcount,Range=Range,
                           alpha=alpha,maxbins=k,family=family,lambda=lambda,
                           p.method=pm,B=B.permutation)
    else if (is.matrix(z) || is.data.frame(z))
      test_disc_1D_2sample(z,minexpcount=minexpcount,Range=Range,
                           alpha=alpha,maxbins=k,family=family,lambda=lambda,
                           p.method=pm,B=B.permutation)
    else test_disc_1D_2sample(z$x,z$y,minexpcount=minexpcount,
                               Range=Range,alpha=alpha,maxbins=k,family=family,lambda=lambda,
                               p.method=pm,B=B.permutation)
  }
  if (method=="simulation") {
    rejected <- kval <- dfv <- matrix(NA_real_,nrow=B,ncol=length(nbins))
    task <- function(b) {
      z <- if (b==1L && !is.null(first_sample)) first_sample else gen()
      if (!is.null(first_sample) && b==1L) check_sample(z)
      v <- lapply(nbins,function(k) { t <- call_test(z,k,p.method); c(t[["reject"]],t[["K"]],t[["df"]]) })
      do.call(rbind,v)
    }
    ctx <- .rcs_power_context(B,task,maxProcessor,parallel.threshold,seed)
    on.exit(ctx$close(),add=TRUE)
    sims <- ctx$execute()
    for (b in seq_len(B)) {
      rejected[b,] <- sims[[b]][,1L]
      kval[b,] <- sims[[b]][,2L]
      dfv[b,] <- sims[[b]][,3L]
    }
    return(do.call(rbind,lapply(seq_along(nbins),function(j) {
      valid <- dfv[,j]>0
      data.frame(method=method,nbins=nbins[j],K=NA_integer_,df=NA_integer_,
                 mean_K=mean(kval[,j]),mean_df=mean(dfv[,j]),
                 power=mean(rejected[,j]),valid_fraction=mean(valid),
                 n_invalid=sum(!valid),
                 power_valid=if(any(valid)) mean(rejected[valid,j]) else NA_real_,
                 power_normal=NA_real_,power_scaled_ncx2=NA_real_)
    })))
  }

  # Analytic power. Reference probabilities are estimated from generated
  # data on the common ordered set of observed labels; the data-dependent
  # partitions of successive reference datasets are averaged over, rather
  # than treating the partition of mean reference counts as fixed.
  stream <- .rcs_reference_stream(function(b) {
    if (b==1L && !is.null(first_sample)) {
      check_sample(first_sample); first_sample
    } else gen()
  }, seed)
  unpack <- function(z) {
    if (is.list(z) && !is.data.frame(z) && !is.null(z$vals)) {
      v <- z$vals; cx <- z$x; cy <- z$y
    } else if (is.matrix(z) || is.data.frame(z)) {
      v <- z[,1]; cx <- z[,2]; cy <- z[,3]
    } else {
      v <- c(z$x,z$y)
      cx <- c(rep.int(1,length(z$x)),rep.int(0,length(z$y)))
      cy <- c(rep.int(0,length(z$x)),rep.int(1,length(z$y)))
    }
    v <- as.numeric(v); cx <- as.numeric(cx); cy <- as.numeric(cy)
    if (!length(v) || length(cx)!=length(v) || length(cy)!=length(v) ||
        any(!is.finite(v)) || any(!is.finite(cx)) || any(!is.finite(cy)) ||
        any(cx<0) || any(cy<0) || any(cx!=floor(cx)) || any(cy!=floor(cy)))
      stop("Invalid generator frequency data.")
    if (!is.null(Range) && any(v[cx+cy>0]<Range[1] | v[cx+cy>0]>Range[2]))
      stop("Generated values lie outside 'Range'.")
    list(v=v, x=cx, y=cy)
  }
  make_pool <- function(refs) {
    us <- lapply(refs, unpack)
    v <- unlist(lapply(us,`[[`,"v"), use.names=FALSE)
    cx <- unlist(lapply(us,`[[`,"x"), use.names=FALSE)
    cy <- unlist(lapply(us,`[[`,"y"), use.names=FALSE)
    keep <- cx+cy>0
    v <- v[keep]; cx <- cx[keep]; cy <- cy[keep]
    labels <- sort(unique(v))
    ix <- match(v, labels)
    R <- length(refs)
    q0 <- r0 <- numeric(length(labels))
    sx <- rowsum(cx,ix,reorder=TRUE); sy <- rowsum(cy,ix,reorder=TRUE)
    q0[as.integer(rownames(sx))] <- sx[,1L]/(R*n)
    r0[as.integer(rownames(sy))] <- sy[,1L]/(R*m)
    list(labels=labels, q0=q0, r0=r0, Mx=R*n, My=R*m)
  }
  cell_qr <- function(cells, pool) {
    # Allocate all reference support, including categories not observed
    # in this particular sample, to the nearest adjacent cell.
    cut <- if (nrow(cells)>1L)
      (head(cells$upper,-1L)+tail(cells$lower,-1L))/2 else numeric(0)
    idx <- findInterval(pool$labels,cut)+1L
    K <- nrow(cells)
    list(q=vapply(seq_len(K),function(i) sum(pool$q0[idx==i]),numeric(1)),
         r=vapply(seq_len(K),function(i) sum(pool$r0[idx==i]),numeric(1)))
  }
  out <- vector("list",length(nbins))
  for (j in seq_along(nbins)) {
    partition <- function(z) {
      cells <- attr(call_test(z,nbins[j]),"cells")
      list(cells=cells[,c("lower","upper"),drop=FALSE],
           sparse=any(pmin(cells$expected_x,cells$expected_y)<5))
    }
    probe <- function(part, pool) {
      qr <- cell_qr(part$cells, pool); .rcs_cell_variance(qr$q, qr$r)
    }
    evaluate_partition <- function(part, pool) {
      res <- matrix(NA_real_, 1L, 6L, dimnames=list(NULL,
                    c("power","normal","scaled","K","df","sparse")))
      qr <- cell_qr(part$cells, pool)
      core <- .rcs_twosample_core(qr$q,qr$r,n,m,alpha,Mx=pool$Mx,My=pool$My)
      res[1L,"K"] <- length(qr$q)
      res[1L,"df"] <- length(qr$q)-1L
      res[1L,"sparse"] <- part$sparse
      if (!is.null(core)) {
        res[1L,"power"] <- core$power
        res[1L,"normal"] <- core$power_normal
        res[1L,"scaled"] <- core$power_scaled_ncx2
      } else if (length(qr$q)==1L) {
        res[1L,c("power","normal","scaled")] <- 0
      }
      res
    }
    avg <- .rcs_reference_average(stream, min(n,m), make_pool, partition, probe, evaluate_partition)
    vals <- attr(avg,"values")
    sparse <- mean(vals[1L,"sparse",] > 0)
    if (sparse > 0) warning(sprintf(
      "Analytic power may be inaccurate: %.1f%% of reference partitions have expected counts below 5 in the smaller sample; consider method='simulation'.",
      100*sparse),call.=FALSE)
    out[[j]] <- data.frame(method=method,nbins=nbins[j],
                           K=NA_integer_,df=NA_integer_,
                           mean_K=mean(vals[1L,"K",]),mean_df=mean(vals[1L,"df",]),
                           power=unname(avg[1L,"power"]),
                           valid_fraction=unname(attr(avg,"valid")[1L]),
                           n_invalid=sum(!is.finite(vals[1L,"power",])),
                           power_valid=unname(avg[1L,"power"]),
                           power_normal=unname(avg[1L,"normal"]),
                           power_scaled_ncx2=unname(avg[1L,"scaled"]))
  }
  do.call(rbind,out)
}
