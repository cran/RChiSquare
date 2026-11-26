#' Power of the multidimensional discrete Pearson goodness-of-fit test
#'
#' Estimates power under a joint discrete alternative, either by repeating
#' the full test or analytically. Analytic power averages, over the merged
#' partitions of reference samples, the fixed-alternative approximation of
#' the one-dimensional routines; composite nulls use the population
#' minimum-Pearson projection on each partition. Analytic power is
#' approximate, especially when the observed support or merging vary
#' appreciably. The amount of reference data and the number of partitions
#' are chosen automatically.
#'
#' @param pnull Joint null CDF, as in `test_disc_MD_gof()`.
#' @param ralt Alternative generator, returning an n-by-d numeric matrix or
#'   a list of d aligned numeric vectors.
#' @param n Sample size.
#' @param phat Optional null-parameter starting estimator.
#' @param alt_cdf Joint alternative CDF for analytic power. Without `alt_cdf`
#'   and `pmalt`, alternative probabilities are estimated from automatically
#'   sized reference samples, with a first-order bias correction.
#' @param alpha Test level.
#' @param method Either "analytic" or "simulation".
#' @param B Number of simulation replications; not used by analytic power.
#' @param minexpcount Minimum expected count in each retained region.
#' @param pstart Optional initial null parameters; phat takes precedence.
#' @param pdf Optional vectorized joint null PMF. Overrides pnull and pmnull;
#'   requires complete support.
#' @param pmnull Optional vectorized joint null PMF (see test_disc_MD_gof).
#' @param pmalt Optional vectorized joint alternative PMF for analytic power.
#' @param support Full finite joint support matrix for PMF evaluation.
#' @return A data frame with power and diagnostics. Analytic `power` is the
#'   average fixed-alternative approximation (scaled noncentral chi-square,
#'   or Satterthwaite when moment matching is infeasible) across reference
#'   partitions; `power_normal` and `power_scaled_ncx2` are the averages of
#'   the normal and scaled noncentral chi-square approximations. Simulation `power` counts
#'   invalid tests as non-rejections.
#' @param family Named Cressie--Read member (default pearson); use custom for arbitrary lambda.
#' @param lambda Finite divergence parameter, required for family='custom'.
#' @param maxProcessor Maximum parallel workers; NULL selects automatically.
#' @param parallel.threshold Estimated sequential seconds before automatic parallelization.
#' @param seed Optional integer seed.
#' @noRd
power_disc_MD_gof <- function(pnull=NULL, ralt, n, phat=NULL, alt_cdf=NULL,
                             alpha=.05, method=c("analytic","simulation","both"),
                             B=1000, minexpcount=5, pstart=NULL,
                             pmnull=NULL, pmalt=NULL, support=NULL, pdf=NULL, family="pearson", lambda=NULL, maxProcessor=NULL, parallel.threshold=30, seed=NULL, verbose=getOption("RChiSquare.verbose", TRUE)) {
  .rcs_set_verbosity(verbose)
  if (identical(method[1L], "both")) {
    mc <- as.list(match.call(expand.dots=FALSE))[-1L]
    mc$method <- NULL
    args <- lapply(mc, eval, envir=parent.frame())
    
    fun <- power_disc_MD_gof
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
  if (!is.null(pdf)) {
    if (!is.function(pdf)) stop("pdf must be a function.")
    pmnull <- pdf
  }
  if ((is.null(pmnull) && !is.function(pnull)) || !is.function(ralt))
    stop("Supply pnull (joint CDF) or pdf (joint PMF), and ralt.")
  if (!is.null(phat) && !is.function(phat))
    stop("'phat' must be NULL or a function.")
  if (length(n)!=1L || !is.numeric(n) || !is.finite(n) ||
      n<2 || n!=floor(n)) stop("'n' must be an integer >= 2.")
  if (length(alpha)!=1L || !is.numeric(alpha) || !is.finite(alpha) ||
      alpha<=0 || alpha>=1) stop("'alpha' must be between 0 and 1.")
  if (length(minexpcount)!=1L || !is.numeric(minexpcount) ||
      !is.finite(minexpcount) || minexpcount<=0)
    stop("'minexpcount' must be positive.")
  if (length(B)!=1L || !is.numeric(B) || !is.finite(B) ||
      B<1 || B!=floor(B))
    stop("'B' must be a positive integer.")
  # Without alt_cdf/pmalt the alternative probabilities are estimated from
  # the pooled reference samples (bias-corrected).
  estimate_alt <- !is.function(alt_cdf) && !is.function(pmalt)
  if (!is.null(pmalt) && (!is.function(pmalt) || is.null(support)))
    stop("pmalt requires a function and a complete support matrix.")

  check_x <- function(x, d=NULL) {
    freq_d <- .rcs_frequency_dimension(x)
    if (!is.null(freq_d) && freq_d>1L) {
      z <- as.matrix(x)
      if (sum(z[,ncol(z)])!=n || (!is.null(d) && freq_d!=d))
        stop("'ralt' frequency counts must sum to n and retain the same dimension.")
      return(z)
    }
    if (is.list(x) && !is.data.frame(x)) {
      if (length(x)<2L || !all(vapply(x,is.numeric,logical(1))) ||
          length(unique(lengths(x)))!=1L)
        stop("'ralt' must return aligned numeric coordinates.")
      x <- do.call(cbind,x)
    }
    x <- as.matrix(x)
    if (!is.numeric(x) || nrow(x)!=n || (ncol(x)<2L || ncol(x)>3L) ||
        any(!is.finite(x)) || (!is.null(d) && ncol(x)!=d))
      stop("'ralt' must return a finite numeric n-by-d matrix (d=2 or 3).")
    x
  }

  first <- check_x(ralt(n))
  if (!is.null(support)) {
    support <- as.matrix(support)
    if (!is.numeric(support) || ncol(support)!=ncol(first) ||
        any(!is.finite(support))) stop("Invalid support matrix.")
  }
  d <- if (!is.null(.rcs_frequency_dimension(first)))
    .rcs_frequency_dimension(first) else ncol(first)
  # Evaluate each distinct vertex once, and use inclusion-exclusion to
  # recover all elementary alternative probabilities.
  rect_probs <- function(br, grid, cdf=alt_cdf, label="alt_cdf") {
    dims <- vapply(br,function(b) length(b)-1L,integer(1))
    vdims <- dims+1L
    strides <- cumprod(c(1L,head(vdims,-1L)))
    vertices <- as.matrix(do.call(expand.grid,lapply(vdims,seq_len)))
    active <- which(rowSums(vertices==1L)==0L)
    values <- numeric(nrow(vertices))
    for (i in active) {
      z <- vapply(seq_len(d),function(j) br[[j]][vertices[i,j]],numeric(1))
      val <- cdf(z)
      if (!is.numeric(val) || length(val)!=1L || !is.finite(val) ||
          val < -1e-8 || val > 1+1e-8)
        stop("'",label,"' must return a valid scalar joint CDF value.")
      values[i] <- val
    }
    corners <- as.matrix(do.call(expand.grid,rep(list(0:1),d)))
    q <- numeric(nrow(grid))
    for (k in seq_len(nrow(corners))) {
      ix <- sweep(grid,2L,corners[k,],`+`)
      vi <- 1L+as.integer((ix-1L) %*% strides)
      q <- q+(-1)^(d-sum(corners[k,]))*values[vi]
    }
    if (any(!is.finite(q)) || any(q < -1e-8))
      stop("'",label,"' yields invalid cell probabilities.")
    q <- pmax(q,0)
    if (abs(sum(q)-1)>1e-6)
      stop("'",label,"' cell probabilities do not sum to one.")
    q/sum(q)
  }
  # Elementary-cell null probabilities of a reference partition at theta,
  # from the joint PMF on the support or from the joint CDF.
  null_elementary_probs <- function(cell, theta) {
    if (!is.null(pmnull)) {
      pp <- if (is.null(theta)) pmnull(support) else pmnull(support,theta)
      if (!is.numeric(pp) || length(pp)!=nrow(support) ||
          any(!is.finite(pp)) || any(pp < -1e-12) || abs(sum(pp)-1)>1e-6)
        stop("pmnull must return a normalized nonnegative PMF on support.")
      pp <- pmax(pp,0)
      dims <- vapply(cell$breaks,function(z) length(z)-1L,integer(1))
      strides <- cumprod(c(1L,head(dims,-1L)))
      ix <- sapply(seq_len(d),function(j)
        findInterval(support[,j],cell$breaks[[j]],left.open=TRUE,all.inside=TRUE))
      ix <- matrix(ix,nrow=nrow(support),ncol=d)
      key <- 1L+as.integer((ix-1L)%*%strides)
      out <- numeric(nrow(cell$grid))
      sums <- rowsum(pp,key,reorder=TRUE)
      out[as.integer(rownames(sums))] <- sums[,1L]
      out/sum(out)
    } else {
      f <- if (is.null(theta)) function(z) pnull(z) else function(z) pnull(z,theta)
      rect_probs(cell$breaks,cell$grid,cdf=f,label="pnull")
    }
  }

  if (method=="simulation") {
    power <- rep(NA_real_,B); kval <- dfval <- rep(NA_real_,B)
    valid <- logical(B)
    task <- function(b) {
      x <- if (b==1L) first else check_x(ralt(n),d)
      fit <- test_disc_MD_gof(x,pnull,phat=if (is.null(phat)) NULL else local({
        original <- x; estimator <- phat
        function(z) estimator(original)
      }),
        minexpcount=minexpcount,alpha=alpha,pstart=pstart,family="custom",lambda=lambda,
        pmnull=pmnull,support=support)
      df <- fit[["df"]]
      ok <- is.finite(fit[["p.value"]]) &&
        (fit[["statistic"]]==Inf || (is.finite(df) && df>0))
      c(power=as.numeric(ok && fit[["p.value"]]<alpha),
        K=fit[["K"]],df=df,valid=as.numeric(ok))
    }
    ctx <- .rcs_power_context(B,task,maxProcessor,parallel.threshold,seed)
    on.exit(ctx$close(),add=TRUE)
    simulations <- ctx$execute()
    for (b in seq_len(B)) {
      power[b] <- simulations[[b]][1L]; kval[b] <- simulations[[b]][2L]
      dfval[b] <- simulations[[b]][3L]; valid[b] <- as.logical(simulations[[b]][4L])
    }
  }
  if (method!="simulation") {
    stream <- .rcs_reference_stream(function(b) {
      if (b==1L) first else check_x(ralt(n),d)
    }, seed)
    # Without alt_cdf/pmalt, pool all reference observations as distinct
    # points with counts.
    make_pool <- function(refs) {
      if (!estimate_alt) return(NULL)
      pieces <- lapply(refs, function(x) {
        fd <- .rcs_frequency_dimension(x)
        if (!is.null(fd) && fd>1L) {
          z <- as.matrix(x)
          list(v=z[,seq_len(d),drop=FALSE], w=as.numeric(z[,d+1L]))
        } else list(v=as.matrix(x), w=rep(1, nrow(x)))
      })
      pool_v <- do.call(rbind, lapply(pieces, `[[`, "v"))
      pool_w <- unlist(lapply(pieces, `[[`, "w"), use.names=FALSE)
      pool_key <- do.call(paste, c(as.data.frame(pool_v), sep="\r"))
      first_row <- !duplicated(pool_key)
      pool_w <- as.numeric(rowsum(pool_w, match(pool_key, pool_key[first_row]),
                                  reorder=TRUE)[,1L])
      list(v=pool_v[first_row,,drop=FALSE], w=pool_w, M=sum(pool_w))
    }
    partition <- function(x) {
      fit <- test_disc_MD_gof(x,pnull,phat=if (is.null(phat)) NULL else local({
          original <- x; estimator <- phat
          function(z) estimator(original)
        }),
        minexpcount=minexpcount,alpha=alpha,pstart=pstart,family="custom",lambda=lambda,
        pmnull=pmnull,support=support)
      list(K=fit[["K"]], df=fit[["df"]],
           valid=is.finite(fit[["p.value"]]) &&
             (fit[["statistic"]]==Inf || (is.finite(fit[["df"]]) && fit[["df"]]>0)),
           cell=attr(fit,"cells"))
    }
    # Elementary-cell alternative probabilities of a partition.
    cell_q <- function(cell, pool) {
      dims <- vapply(cell$breaks,function(z) length(z)-1L,integer(1))
      strides <- cumprod(c(1L,head(dims,-1L)))
      assign_points <- function(points, weights) {
        ix <- sapply(seq_len(d),function(j)
          findInterval(points[,j],cell$breaks[[j]],left.open=TRUE,all.inside=TRUE))
        ix <- matrix(ix,nrow=nrow(points),ncol=d)
        key <- 1L+as.integer((ix-1L)%*%strides)
        q <- numeric(nrow(cell$grid))
        sums <- rowsum(weights,key,reorder=TRUE)
        q[as.integer(rownames(sums))] <- sums[,1L]
        q
      }
      if (!is.null(pmalt)) {
        qpoint <- pmalt(support)
        if (!is.numeric(qpoint) || length(qpoint)!=nrow(support) ||
            any(!is.finite(qpoint)) || any(qpoint < -1e-12) ||
            abs(sum(qpoint)-1)>1e-6)
          stop("pmalt must return a normalized nonnegative PMF on support.")
        assign_points(support, qpoint)
      } else if (estimate_alt) {
        assign_points(pool$v, pool$w)/pool$M
      } else rect_probs(cell$breaks,cell$grid)
    }
    probe <- function(part, pool) {
      if (!estimate_alt || !part$valid || isTRUE(part$cell$automatic_rejection)) return(0)
      cell <- part$cell
      q <- cell_q(cell, pool)
      zero <- cell$groups==0L
      .rcs_cell_variance(as.numeric(rowsum(q[!zero],cell$groups[!zero],reorder=TRUE)))
    }
    evaluate_partition <- function(part, pool) {
      res <- matrix(NA_real_, 1L, 5L, dimnames=list(NULL,
                    c("power","normal","scaled","K","df")))
      res[1L,"K"] <- part$K; res[1L,"df"] <- part$df
      if (!part$valid || isTRUE(part$cell$automatic_rejection)) return(res)
      cell <- part$cell
      q <- cell_q(cell, pool)
      alt_M <- if (estimate_alt) pool$M else Inf
      zero <- cell$groups==0L
      qzero <- sum(q[zero])
      if (qzero>=1) {
        res[1L,c("power","normal","scaled")] <- 1
        return(res)
      }
      qg <- as.numeric(rowsum(q[!zero],cell$groups[!zero],reorder=TRUE))
      # Alternative distribution given no impossible observation.
      qc <- qg/(1-qzero)
      r <- as.integer(part$K-1-part$df)
      if (r==0L) {
        pg <- cell$expected/n
      } else {
        # Composite null: population minimum-Pearson projection theta* on
        # this partition, started from the reference sample's fitted value.
        # Using the reference sample's own fit instead would add its
        # estimation noise to the noncentrality (power above alpha under
        # the null).
        null_group_probs <- function(theta) {
          pe <- null_elementary_probs(cell,theta)
          as.numeric(rowsum(pe[!zero],cell$groups[!zero],reorder=TRUE))
        }
        theta_star <- .rcs_minpearson(cell$parameters, function(theta) {
          pp <- tryCatch(suppressWarnings(null_group_probs(theta)),
                         error=function(e) NULL)
          if (is.null(pp) || any(!is.finite(pp)) || any(pp<=0)) return(1e100)
          sum((qc-pp)^2/pp)
        })
        pg <- tryCatch(null_group_probs(theta_star), error=function(e) NULL)
        if (is.null(pg)) return(res)
      }
      if (any(!is.finite(pg)) || any(pg<=0)) return(res)
      fp <- .rcs_gof_moments(qc, pg, part$df, n, alpha,
                             M=alt_M*(1-qzero), r=r)
      # Probability of at least one impossible observation, plus the
      # fixed-alternative rejection probability otherwise.
      survive <- (1-qzero)^n
      res[1L,"power"] <- 1-survive*(1-fp$power)
      res[1L,"normal"] <- 1-survive*(1-fp$power_normal)
      res[1L,"scaled"] <- if (is.finite(fp$power_scaled_ncx2))
        1-survive*(1-fp$power_scaled_ncx2) else NA_real_
      res
    }
    avg <- .rcs_reference_average(stream, n, make_pool, partition, probe, evaluate_partition)
    vals <- attr(avg,"values"); P <- attr(avg,"partitions")
    return(data.frame(method=method,
      K=if (P==1L) as.integer(avg[1L,"K"]) else NA_integer_,
      df=if (P==1L) as.integer(avg[1L,"df"]) else NA_integer_,
      mean_K=mean(vals[1L,"K",]),mean_df=mean(vals[1L,"df",]),
      power=unname(avg[1L,"power"]),
      valid_fraction=unname(attr(avg,"valid")[1L]),
      n_invalid=sum(!is.finite(vals[1L,"power",])),power_valid=NA_real_,
      power_normal=unname(avg[1L,"normal"]),
      power_scaled_ncx2=unname(avg[1L,"scaled"])))
  }
  data.frame(method=method,K=NA_integer_,df=NA_integer_,
    mean_K=mean(kval),mean_df=mean(dfval),power=mean(power),
    valid_fraction=mean(valid),n_invalid=sum(!valid),
    power_valid=if (any(valid)) mean(power[valid]) else NA_real_,
    power_normal=NA_real_,power_scaled_ncx2=NA_real_)
}
