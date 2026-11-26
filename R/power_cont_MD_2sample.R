#' Power of multidimensional continuous two-sample Cressie--Read tests
#'
#' Simulation repeats the complete adaptive ES/EP test. Pearson analytic
#' power generates reference datasets of sizes n and m. Each supplies one
#' realization of the data-dependent merged partition; the alternative cell
#' probabilities of that partition are estimated from the pooled reference
#' data, and the fixed-alternative approximation of the one-dimensional
#' routines is averaged over the partitions. The amount of reference data and
#' the number of partitions are chosen automatically. The analytic method is
#' an approximation, especially for sparse cells.
#' @param rxy Generator returning list(x=n-by-d matrix,y=m-by-d matrix),
#'   called as rxy(n,m), or rxy(n,m,xparam,yparam) when parameters are supplied.
#' @param n,m Positive sample sizes (at least two each).
#' @param nbins Scalar or length-d initial grid sizes, a matrix with one grid
#'   per row, or a list of length-d vectors.
#'   The default matches `test_cont_MD_2sample()`: 5 bins per axis in 2D, 4 in 3D.
#' @param xparam,yparam Optional generator parameters.
#' @param alpha Significance level.
#' @param method "analytic" (Pearson only), "simulation", or "both".
#' @param B Number of simulation replications; not used by analytic power.
#' @param minexpcount Minimum expected count of the smaller sample used in merging.
#' @param Ranges Optional 2-by-d support bounds.
#' @param maxbins Maximum number of merged cells.
#' @param family Named Cressie--Read member; defaults to pearson.
#' @param lambda Finite divergence parameter; required for family='custom'.
#' @return Data frame with method, bins, mean_K, mean_df, power,
#'   power_normal and power_scaled_ncx2 (the last two are NA for simulation).
#' @param maxProcessor Maximum parallel workers; NULL selects automatically.
#' @param parallel.threshold Estimated sequential seconds before automatic parallelization.
#' @param seed Optional integer seed, reproducible across worker counts.
#' @param p.method Calibration of the simulated tests: 'chisq' or
#'   'permutation' (simulation only).
#' @param B.permutation Number of permutations per simulated test.
#' @param bins Optional list of custom cell boundaries, one vector per
#'   dimension, as in `test_cont_MD_2sample()`; overrides `nbins`.
#' @param verbose Whether to display informational progress and timing messages; defaults to option RChiSquare.verbose.
#' @noRd
power_cont_MD_2sample <- function(rxy,n,m,nbins=NULL,xparam=NULL,yparam=NULL,
                                  alpha=.05,method=c("analytic","simulation","both"),
                                  B=1000,minexpcount=5,Ranges=NULL,
                                  maxbins=Inf,family="pearson",lambda=NULL, maxProcessor=NULL, parallel.threshold=30, seed=NULL, verbose=getOption("RChiSquare.verbose", TRUE),
                                  p.method=c("chisq","permutation"), B.permutation=999L,
                                  bins=NULL) {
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
    scalar_power <- power_cont_MD_2sample
    evaluate <- function(xp,yp) {
      callargs <- args
      callargs$xparam <- xp
      callargs$yparam <- yp
      do.call(scalar_power, callargs)
    }
    return(.rcs_power_curve(xparam,yparam,evaluate,maxProcessor,parallel.threshold,seed))
  }
  first_sample <- NULL
  if (missing(n) || missing(m)) {
    first_sample <- .rcs_call_rxy(rxy,xparam,yparam)
    if (!is.list(first_sample) || is.null(first_sample$x) || is.null(first_sample$y))
      stop("Generator must return list(x,y) to infer sample sizes.")
    if (missing(n)) n <- NROW(first_sample$x)
    if (missing(m)) m <- NROW(first_sample$y)
  }
  if (identical(method[1L], "both")) {
    # Analytic and simulation results, one row each per partition type.
    mc <- as.list(match.call(expand.dots=FALSE))[-1L]
    mc$method <- NULL
    args <- lapply(mc, eval, envir=parent.frame())
    args$n <- n; args$m <- m
    sim <- do.call(power_cont_MD_2sample, c(args, list(method="simulation")))
    args$p.method <- NULL; args$B.permutation <- NULL
    ana <- do.call(power_cont_MD_2sample, c(args, list(method="analytic")))
    return(rbind(ana, sim))
  }
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  method <- match.arg(method)
  p.method <- match.arg(p.method)
  if (p.method=="permutation" && method!="simulation")
    stop("Permutation calibration is supported only for simulation power.")
  if (p.method=="permutation") .rcs_check_pmethod(p.method,B.permutation)
  if (method=="analytic" && lambda!=1)
    stop("Analytic power is currently supported only for Pearson (lambda=1); use method='simulation'.")
  if (!is.function(rxy)) stop("rxy must be a function.")
  if (any(!is.finite(c(n,m))) || any(c(n,m)<2) || any(c(n,m)!=floor(c(n,m))))
    stop("n and m must be integers >= 2.")
  if (length(B)!=1L || !is.finite(B) || B<1 || B!=floor(B))
    stop("B must be a positive integer.")
  gen <- function() {
     if (all(c("n","m") %in% names(formals(rxy))))
       .rcs_call_rxy(rxy,xparam,yparam,n,m,with_sizes=TRUE)
     else .rcs_call_rxy(rxy,xparam,yparam)
  }
  check <- function(z,d=NULL) {
    if (!is.list(z) || is.null(z$x) || is.null(z$y))
      stop("rxy must return list(x=...,y=...).")
    x <- as.matrix(z$x); y <- as.matrix(z$y)
    if (!is.numeric(x) || !is.numeric(y) || nrow(x)!=n || nrow(y)!=m ||
        (ncol(x)<2L || ncol(x)>3L) || ncol(x)!=ncol(y) || any(!is.finite(x)) ||
        any(!is.finite(y)) || (!is.null(d) && ncol(x)!=d))
      stop("Generator must return finite n-by-d and m-by-d matrices with dimension d=2 or 3.")
    list(x=x,y=y)
  }
  first <- check(if (!is.null(first_sample)) first_sample else gen()); d <- ncol(first$x)
  # Custom boundaries fix the initial grid; otherwise the same default grid
  # as test_cont_MD_2sample(): 5 bins per axis in 2D, 4 in 3D.
  if (!is.null(bins)) {
    if (!is.list(bins) || length(bins)!=d)
      stop("bins must be a list of d boundary vectors.")
    nbins <- list(lengths(bins)-1L)
  }
  if (is.null(nbins)) nbins <- list(rep(if (d==3L) 4L else 5L, d))
  if (is.list(nbins)) grids <- nbins
  else if (is.matrix(nbins)) grids <- lapply(seq_len(nrow(nbins)),function(i) nbins[i,])
  else if (length(nbins)==d && d>2L) grids <- list(nbins)
  else grids <- lapply(nbins,function(k) rep(k,d))
  if (!length(grids)) stop("nbins cannot be empty.")
  # Identical grids (e.g. nbins=c(5,5) in 2D) are evaluated once.
  grids <- grids[!duplicated(lapply(grids, as.integer))]
  grids <- lapply(grids,function(g) {
    if (!is.numeric(g) || length(g)!=d || any(!is.finite(g)) ||
        any(g<2) || any(g!=floor(g)) || prod(as.double(g))>5000)
      stop("Each grid must have d integer bin counts >=2, at most 5000 cells.")
    as.integer(g)
  })
  # A length-2 vector gives the same limits in every coordinate.
  if (!is.null(Ranges) && is.null(dim(Ranges)) && length(Ranges)==2L)
    Ranges <- rbind(rep(Ranges[1L],d),rep(Ranges[2L],d))
  if (is.null(Ranges)) Ranges <- rbind(rep(-Inf,d),rep(Inf,d))
  results <- vector("list",2L*length(grids)); outidx <- 0L
  if (method=="simulation") {
    task <- function(b) if (b==1L) first else check(gen(),d)
    ctx <- .rcs_power_context(B,task,maxProcessor,parallel.threshold,seed)
    on.exit(ctx$close(),add=TRUE)
    datasets <- ctx$execute()
    for (g in grids) {
      stat <- array(NA_real_,dim=c(B,2L,3L),
                    dimnames=list(NULL,c("ES","EP"),c("reject","K","df")))
      for (b in seq_len(B)) {
        z <- datasets[[b]]
        fit <- test_cont_MD_2sample(z$x,z$y,nbins=if (is.null(bins)) g else NULL,
            minexpcount=minexpcount,Ranges=Ranges,alpha=alpha,
            maxbins=maxbins,family=family,lambda=lambda,
            p.method=p.method,B=B.permutation,bins=bins)
        stat[b,,"reject"] <- fit[,"reject"]
        stat[b,,"K"] <- fit[,"K"]
        stat[b,,"df"] <- fit[,"df"]
      }
      for (j in seq_len(2L)) {
        outidx <- outidx+1L
        valid <- is.finite(stat[,j,"df"]) & stat[,j,"df"]>0
        results[[outidx]] <- data.frame(
          method=method,bins=c("ES","EP")[j],
          nbins=paste(g,collapse="x"),K=NA_integer_,df=NA_integer_,
          mean_K=mean(stat[,j,"K"]),mean_df=mean(stat[,j,"df"]),
          power=mean(stat[,j,"reject"],na.rm=TRUE),
          valid_fraction=mean(valid),n_invalid=sum(!valid),
          power_valid=if (any(valid)) mean(stat[valid,j,"reject"]) else NA_real_,
          power_normal=NA_real_,power_scaled_ncx2=NA_real_)
      }
    }
    return(do.call(rbind,results))
  }
  # Analytic power. Pooled reference data estimate the alternative cell
  # probabilities of every reference partition. Plugging each dataset's own
  # observed proportions into the noncentrality would add its sampling noise
  # (about df) to the noncentrality and grossly inflate power.
  stream <- .rcs_reference_stream(function(b) if (b==1L) first else check(gen(),d), seed)
  make_pool <- function(refs) list(X=do.call(rbind,lapply(refs,`[[`,"x")),
                                   Y=do.call(rbind,lapply(refs,`[[`,"y")))
  for (g in grids) {
    partition <- function(z) {
      fit <- test_cont_MD_2sample(z$x,z$y,nbins=if (is.null(bins)) g else NULL,
          minexpcount=minexpcount,Ranges=Ranges,alpha=alpha,
          maxbins=maxbins,family=family,lambda=lambda,p.method="chisq",bins=bins)
      attr(fit,"cells")
    }
    cell_qr <- function(cell, pool) {
      dims <- vapply(cell$breaks,function(z) length(z)-1L,integer(1))
      stride <- cumprod(c(1L,head(dims,-1L)))
      K <- length(cell$grid_members)
      id <- integer(prod(dims))
      for (k in seq_len(K)) id[cell$grid_members[[k]]] <- k
      merged_id <- function(Z) {
        ix <- vapply(seq_len(d),function(k)
          findInterval(Z[,k],cell$breaks[[k]],rightmost.closed=TRUE,
                       all.inside=TRUE),integer(nrow(Z)))
        ix <- matrix(ix,nrow=nrow(Z),ncol=d)
        id[1L+as.integer((ix-1L)%*%stride)]
      }
      list(q=tabulate(merged_id(pool$X),nbins=K)/nrow(pool$X),
           r=tabulate(merged_id(pool$Y),nbins=K)/nrow(pool$Y))
    }
    probe <- function(cells, pool) max(vapply(1:2, function(j) {
      qr <- cell_qr(cells[[j]], pool); .rcs_cell_variance(qr$q, qr$r)
    }, numeric(1)))
    evaluate_partition <- function(cells, pool) {
      res <- matrix(NA_real_, 2L, 6L, dimnames=list(c("ES","EP"),
                    c("power","normal","scaled","K","df","sparse")))
      for (j in seq_len(2L)) {
        cell <- cells[[j]]
        qr <- cell_qr(cell, pool)
        K <- length(qr$q)
        res[j,"K"] <- K; res[j,"df"] <- K-1L
        core <- .rcs_twosample_core(qr$q,qr$r,n,m,alpha,
                                    Mx=nrow(pool$X),My=nrow(pool$Y))
        if (!is.null(core)) {
          res[j,"power"] <- core$power
          res[j,"normal"] <- core$power_normal
          res[j,"scaled"] <- core$power_scaled_ncx2
        } else if (K<2L) res[j,c("power","normal","scaled")] <- 0
        # Sparse-cell diagnostic on the reference partition's own counts
        # (the quantity controlled by the merging rule).
        res[j,"sparse"] <- any(pmin(n,m)*(cell$x+cell$y)/(n+m)<5)
      }
      res
    }
    avg <- .rcs_reference_average(stream, min(n,m), make_pool, partition, probe, evaluate_partition)
    vals <- attr(avg,"values")
    for (j in seq_len(2L)) {
      outidx <- outidx+1L
      results[[outidx]] <- data.frame(
        method=method,bins=c("ES","EP")[j],
        nbins=paste(g,collapse="x"),K=NA_integer_,df=NA_integer_,
        mean_K=mean(vals[j,"K",]),mean_df=mean(vals[j,"df",]),
        power=unname(avg[j,"power"]),
        valid_fraction=unname(attr(avg,"valid")[j]),
        n_invalid=sum(!is.finite(vals[j,"power",])),
        power_valid=NA_real_,
        power_normal=unname(avg[j,"normal"]),
        power_scaled_ncx2=unname(avg[j,"scaled"]), row.names=NULL)
    }
    sparse <- mean(vals[,"sparse",] > 0)
    if (sparse > 0)
      warning(sprintf("Grid %s: %.1f%% of reference ES/EP partitions have expected counts below 5 in the smaller sample; analytic power may be inaccurate. Consider method='simulation'.",
                      paste(g,collapse="x"),100*sparse),call.=FALSE)
  }
  do.call(rbind,results)
}
