#' Power of the multidimensional Pearson goodness-of-fit test
#'
#' Estimates ES and EP power for multidimensional continuous goodness-of-fit
#' tests over requested initial grids, analytically or by simulation.
#' Analytic power averages, over the data-dependent merged partitions of
#' reference samples of size n, the same fixed-alternative approximation as
#' the one-dimensional routines, using pooled reference (or exact `alt_cdf`)
#' cell probabilities and, for composite nulls, the population
#' minimum-Pearson projection; simulation repeats the complete GOF test.
#' The amount of reference data and the number of averaged partitions are
#' chosen automatically (see `.rcs_reference_control()`).
#'
#' @param pnull Joint null CDF, as in `test_cont_MD_gof()`.
#' @param ralt Alternative generator returning an n-by-d numeric matrix.
#' @param n Test sample size.
#' @param nbins Vector of common per-dimension bin counts, a matrix with one
#'   grid per row, or a list of integer vectors (one per grid).
#'   The default matches `test_cont_MD_gof()`: 5 bins per axis in 2D, 4 in 3D.
#' @param phat Optional null-parameter estimator.
#' @param alt_cdf Optional joint alternative CDF. If NULL, analytic power
#'   estimates alternative cell probabilities from generated reference data.
#' @param alpha Test level.
#' @param method `"analytic"`, `"simulation"`, or `"both"`.
#' @param B Number of simulation replications; not used by analytic power.
#' @param minexpcount Minimum expected count per final region.
#' @param Ranges Known support, a 2-by-d matrix; NULL means infinite limits.
#' @param pstart Optional initial null-parameter vector; phat takes precedence.
#' @return Data frame of ES and EP results for each requested grid. The
#'   `nbins` column identifies the grid (e.g., `"3x3x3"`). Analytic `power`
#'   is the moment-matched scaled noncentral chi-square approximation
#'   (`power_scaled_ncx2`), or a Satterthwaite scaled central chi-square when
#'   moment matching is infeasible; `power_normal` is the normal approximation.
#'   Invalid simulation tests count as non-rejections in `power`.
#' @param bins Optional list of custom cell boundaries, one vector per
#'   dimension, as in `test_cont_MD_gof()`; overrides `nbins`.
#' @param family Named Cressie--Read member (default pearson); use custom for arbitrary lambda.
#' @param lambda Finite divergence parameter, required for family='custom'.
#' @param maxProcessor Maximum parallel workers; NULL selects automatically.
#' @param parallel.threshold Estimated sequential seconds before automatic parallelization.
#' @param seed Optional integer seed.
#' @noRd
power_cont_MD_gof <- function(pnull, ralt, n, nbins=NULL,
                            phat=NULL, alt_cdf=NULL, alpha=.05,
                            method=c("analytic","simulation","both"), B=1000, minexpcount=5, Ranges=NULL,
                            pstart=NULL, family="pearson", lambda=NULL, maxProcessor=NULL, parallel.threshold=30, seed=NULL, verbose=getOption("RChiSquare.verbose", TRUE),
                            bins=NULL) {
  .rcs_set_verbosity(verbose)
  if (identical(method[1L], "both")) {
    mc <- as.list(match.call(expand.dots=FALSE))[-1L]
    mc$method <- NULL
    args <- lapply(mc, eval, envir=parent.frame())
    
    fun <- power_cont_MD_gof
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
  if (!is.function(pnull) || !is.function(ralt))
    stop("'pnull' and 'ralt' must be functions.")
  if (!is.numeric(n) || length(n)!=1L || !is.finite(n) ||
      n<2 || n!=floor(n)) stop("'n' must be an integer >= 2.")
  if (!is.numeric(alpha) || length(alpha)!=1L || !is.finite(alpha) ||
      alpha<=0 || alpha>=1) stop("'alpha' must be between 0 and 1.")
  if (!is.numeric(B) || length(B)!=1L || !is.finite(B) ||
      B<1 || B!=floor(B)) stop("'B' must be a positive integer.")

  check_x <- function(x, nr) {
    if (!is.matrix(x) || !is.numeric(x) || nrow(x)!=nr ||
        (ncol(x)<2L || ncol(x)>3L) || any(!is.finite(x)))
      stop("'ralt' must return a finite numeric n-by-d matrix (d = 2 or 3).")
    x
  }
  first <- check_x(ralt(n), n)
  d <- ncol(first)
  # Custom boundaries fix the initial grid; otherwise the same default grid
  # as test_cont_MD_gof(): 5 bins per axis in 2D, 4 in 3D.
  if (!is.null(bins)) {
    if (!is.list(bins) || length(bins)!=d)
      stop("bins must be a list of d boundary vectors.")
    nbins <- list(lengths(bins)-1L)
  }
  if (is.null(nbins)) nbins <- list(rep(if (d==3L) 4L else 5L, d))
  # A length-2 vector gives the same limits in every coordinate.
  if (!is.null(Ranges) && is.null(dim(Ranges)) && length(Ranges)==2L)
    Ranges <- rbind(rep(Ranges[1L],d),rep(Ranges[2L],d))
  if (is.null(Ranges)) Ranges <- rbind(rep(-Inf,d),rep(Inf,d))
  if (!is.matrix(Ranges) || !identical(dim(Ranges),c(2L,as.integer(d))) ||
      anyNA(Ranges) || any(Ranges[1L,]>=Ranges[2L,]))
    stop("'Ranges' must be a 2-by-d matrix with increasing endpoints.")
  validate_x <- function(x) {
    if (ncol(x)!=d || any(sweep(x,2L,Ranges[1L,],`<`)) ||
        any(sweep(x,2L,Ranges[2L,],`>`)))
      stop("Alternative observations outside 'Ranges' or wrong dimension.")
    x
  }
  validate_x(first)
  if (is.list(nbins)) {
    grids <- nbins
  } else if (is.matrix(nbins)) {
    grids <- lapply(seq_len(nrow(nbins)),function(i) nbins[i,])
  } else {
    grids <- lapply(nbins,function(k) rep(k,d))
  }
  if (!length(grids)) stop("'nbins' cannot be empty.")
  # Identical grids (e.g. nbins=c(5,5) in 2D) are evaluated once.
  grids <- grids[!duplicated(lapply(grids, as.integer))]
  grids <- lapply(grids,function(k) {
    if (!is.numeric(k) || length(k)!=d || any(!is.finite(k)) ||
        any(k<2) || any(k!=floor(k)) || prod(as.double(k))>5000)
      stop("Each grid must have d integer bin counts >= 2 and <= 5000 cells.")
    as.integer(k)
  })
  # One automatically sized reference stream is shared by all analytic grids.
  if (method=="analytic") {
    stream <- .rcs_reference_stream(function(b) {
      if (b==1L) first else validate_x(check_x(ralt(n),n))
    }, seed)
    ctl <- .rcs_reference_control()
    use_empirical_alt <- is.null(alt_cdf)
    pref <- if (!is.null(phat))
      phat(do.call(rbind, stream$get(max(ctl$Pmin, ceiling(ctl$M0/n))))) else pstart
    r <- if (is.null(pref)) 0L else length(unlist(pref))
    phref <- if (is.null(pref)) NULL else function(x) pref
  }
  # Joint CDF probability for every elementary rectangular cell.
  rect_probs <- function(cdf, br, grid) {
    # Evaluate each distinct grid vertex once. Repeated stochastic CDF
    # evaluations at shared vertices otherwise spoil cancellation when
    # adjacent rectangular cell probabilities are summed.
    vertex_index <- as.matrix(do.call(expand.grid,
      lapply(br, seq_along)))
    vertex_cdf <- apply(vertex_index, 1L, function(index) {
      z <- vapply(seq_len(d), function(j) br[[j]][index[j]], numeric(1))
      if (any(z == -Inf)) return(0)
      as.numeric(cdf(z))[1L]
    })
    cdf_array <- array(vertex_cdf, dim = lengths(br))

    corners <- as.matrix(do.call(expand.grid, rep(list(0:1), d)))
    weights <- (-1)^(d - rowSums(corners))
    ans <- numeric(nrow(grid))
    for (k in seq_len(nrow(corners))) {
      indices <- sweep(grid, 2L, corners[k, ], `+`)
      ans <- ans + weights[k] * cdf_array[indices]
    }
    if (any(!is.finite(ans)) || any(ans < -1e-8) ||
        abs(sum(ans) - 1) > 1e-6)
      stop("Alternative CDF yields invalid cell probabilities.")
    pmax(ans, 0) / sum(pmax(ans, 0))
  }
  out <- vector("list",2L*length(grids)); idx <- 0L
  if (method=="simulation") {
    task <- function(b) {
      x <- if (b==1L) first else validate_x(check_x(ralt(n),n))
      # test_cont_MD_gof has no pstart argument. A fixed starting
      # parameter is supplied through its supported phat interface.
      ph_sim <- if (!is.null(phat)) phat else if (!is.null(pstart))
        function(data) pstart else NULL
      lapply(grids,function(g) test_cont_MD_gof(x,pnull,phat=ph_sim,
        nbins=if (is.null(bins)) g else NULL,bins=bins,
        minexpcount=minexpcount,Ranges=Ranges,alpha=alpha,family=family,lambda=lambda))
    }
    ctx <- .rcs_power_context(B,task,maxProcessor,parallel.threshold,seed)
    on.exit(ctx$close(),add=TRUE)
    simulations <- ctx$execute()
  }
  for (grid_bins in grids) {
    label <- paste(grid_bins,collapse="x")
    if (method=="simulation") {
      rej <- matrix(0,B,2L); kval <- dfv <- matrix(NA_real_,B,2L)
      for (b in seq_len(B)) {
        z <- simulations[[b]][[match(paste(grid_bins,collapse="x"),vapply(grids,paste,character(1),collapse="x"))]]
        rej[b,] <- z[c("ES","EP"),"reject"]
        kval[b,] <- z[c("ES","EP"),"K"]
        dfv[b,] <- z[c("ES","EP"),"df"]
      }
      for (j in 1:2) {
        valid <- is.finite(dfv[,j]) & dfv[,j]>0
        idx <- idx+1L
        out[[idx]] <- data.frame(method=method,bins=c("ES","EP")[j],
          nbins=label,K=NA_integer_,df=NA_integer_,
          mean_K=mean(kval[,j]),mean_df=mean(dfv[,j]),
          power=mean(rej[,j]),valid_fraction=mean(valid),
          n_invalid=sum(!valid),
          power_valid=if(any(valid)) mean(rej[valid,j]) else NA_real_,
          power_normal=NA_real_,power_scaled_ncx2=NA_real_)
      }
    } else {
      # The ES/EP partitions are data dependent. Each reference dataset of
      # size n supplies one realization of the merged partition actually
      # used by the test; the fixed-alternative power of that partition is
      # computed from pooled reference (or exact alt_cdf) probabilities and
      # the population minimum-Pearson projection theta*, and the results
      # are averaged over the partitions.
      partition <- function(x) attr(test_cont_MD_gof(x,pnull,phat=phref,
          nbins=if (is.null(bins)) grid_bins else NULL,bins=bins,
          minexpcount=minexpcount,Ranges=Ranges,alpha=alpha),"cells")
      make_pool <- function(refs) if (use_empirical_alt) do.call(rbind,refs) else NULL
      cell_q <- function(cell, xpool) {
        dims <- vapply(cell$breaks, function(z) length(z)-1L, integer(1))
        if (use_empirical_alt) {
          ix <- vapply(seq_len(d), function(k) {
            findInterval(xpool[,k], cell$breaks[[k]],
                         rightmost.closed=TRUE, all.inside=TRUE)
          }, integer(nrow(xpool)))
          ix <- matrix(ix, nrow=nrow(xpool), ncol=d)
          key <- 1L + as.integer((ix-1L) %*%
                   cumprod(c(1L, head(dims,-1L))))
          q <- tabulate(key, nbins=prod(dims)) / nrow(xpool)
        } else {
          q <- rect_probs(alt_cdf,cell$breaks,cell$grid)
        }
        as.numeric(rowsum(q,cell$groups,reorder=TRUE))
      }
      probe <- function(cells, xpool) {
        if (!use_empirical_alt) return(0)
        max(vapply(c("ES","EP"), function(j)
          .rcs_cell_variance(cell_q(cells[[j]], xpool)), numeric(1)))
      }
      evaluate_partition <- function(cells, xpool) {
        res <- matrix(NA_real_, 2L, 5L, dimnames=list(c("ES","EP"),
                      c("power","normal","scaled","K","df")))
        for (j in 1:2) {
          cell <- cells[[c("ES","EP")[j]]]
          qg <- cell_q(cell, xpool)
          null_group_probs <- function(theta) {
            cdf <- if (is.null(theta)) function(z) pnull(z) else function(z) pnull(z,theta)
            as.numeric(rowsum(rect_probs(cdf,cell$breaks,cell$grid),
                              cell$groups,reorder=TRUE))
          }
          theta_star <- if (r==0L) NULL else .rcs_minpearson(pref, function(theta) {
            pg <- tryCatch(null_group_probs(theta), error=function(e) NULL)
            if (is.null(pg) || any(!is.finite(pg)) || any(pg<=0)) return(1e100)
            sum((qg-pg)^2/pg)
          })
          pg <- tryCatch(null_group_probs(theta_star), error=function(e) NULL)
          K <- length(qg); df <- K-1L-r
          res[j,"K"] <- K; res[j,"df"] <- df
          if (df<=0L) {
            # The test does not reject when it has no degrees of freedom.
            res[j,c("power","normal","scaled")] <- 0
          } else if (!is.null(pg) && all(is.finite(pg)) && all(pg>0)) {
            # Estimated (pooled reference) alternative probabilities are
            # corrected for their first-order estimation bias.
            fp <- .rcs_gof_moments(qg, pg, df, n, alpha,
                    M=if (use_empirical_alt) nrow(xpool) else Inf, r=r)
            res[j,"power"] <- fp$power
            res[j,"normal"] <- fp$power_normal
            res[j,"scaled"] <- fp$power_scaled_ncx2
          }
        }
        res
      }
      avg <- .rcs_reference_average(stream, n, make_pool, partition, probe, evaluate_partition)
      P <- attr(avg,"partitions"); vals <- attr(avg,"values")
      for (j in 1:2) {
        idx <- idx+1L
        out[[idx]] <- data.frame(method=method,bins=c("ES","EP")[j],nbins=label,
          K=if (P==1L) as.integer(avg[j,"K"]) else NA_integer_,
          df=if (P==1L) as.integer(avg[j,"df"]) else NA_integer_,
          mean_K=mean(vals[j,"K",]),mean_df=mean(vals[j,"df",]),
          power=unname(avg[j,"power"]),
          valid_fraction=unname(attr(avg,"valid")[j]),
          n_invalid=sum(!is.finite(vals[j,"power",])),power_valid=NA_real_,
          power_normal=unname(avg[j,"normal"]),
          power_scaled_ncx2=unname(avg[j,"scaled"]), row.names=NULL)
      }
    }
  }
  do.call(rbind,out)
}
