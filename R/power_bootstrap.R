# Simulated power of goodness-of-fit tests calibrated by the parametric
# bootstrap (chi_power(..., method = "simulation", p_method = "bootstrap")).
#
# Repeating a bootstrap test in every replication would need B^2 tests.
# Instead the null distribution of the statistic is simulated once:
#   1. B samples of size n from the null (for a composite null, from the
#      member closest to the alternative: the minimum-divergence fit to a
#      large pooled alternative sample, separately for ES and EP);
#   2. B samples of size n from the alternative.
# A test on an alternative sample rejects when its bootstrap p-value
# (1 + #{T0 >= T}) / (1 + B0) is at most alpha, where T0 are the B0 null
# statistics. This needs 2B complete tests (per distinct fitted null). For a
# composite null it approximates the bootstrap test, whose null samples come
# from each sample's own fit; the two agree as the fit converges.

# Generator of samples of size k for one scenario (par1/par2 values).
.rcs_scenario_generator <- function(rxy, xp=NULL, yp=NULL) {
  fml <- setdiff(names(formals(rxy)), "...")
  if ("n" %in% fml) {
    proxy <- rxy
    formals(proxy) <- formals(rxy)[setdiff(names(formals(rxy)), "n")]
    fixed <- if (is.null(xp) && is.null(yp)) list() else
      .rcs_match_generator_args(proxy, xp, yp)
    function(k) do.call(rxy, c(list(n=k), fixed))
  } else {
    fixed <- if (is.null(xp) && is.null(yp)) list() else
      .rcs_match_generator_args(rxy, xp, yp)
    function(k) do.call(rxy, fixed)
  }
}

# Pool several samples into one data set of the same form.
.rcs_pool_samples <- function(refs) {
  if (is.matrix(refs[[1L]]) || is.data.frame(refs[[1L]]))
    return(do.call(rbind, lapply(refs, as.matrix)))
  if (inherits(refs[[1L]], "table"))
    return(unlist(lapply(refs, function(z) rep(as.numeric(names(z)), z)), use.names=FALSE))
  unlist(refs, use.names=FALSE)
}

# Grids to evaluate, with the same meaning of nbins as the power routines.
.rcs_power_grids <- function(nbins, type, dimension, d) {
  if (is.null(nbins) || type == "discrete") return(list(NULL))
  if (dimension == "1D") return(as.list(as.integer(nbins)))
  if (is.list(nbins)) return(lapply(nbins, as.integer))
  if (is.matrix(nbins)) return(lapply(seq_len(nrow(nbins)), function(i) as.integer(nbins[i, ])))
  unique(lapply(nbins, function(k) rep(as.integer(k), d)))
}

.rcs_bootstrap_power <- function(gen, n, test_args, nbins, rnull=NULL, named=NULL,
                                 B=1000L, alpha=0.05, seed=NULL, cores=NULL,
                                 parallel_threshold=30, Range=c(-Inf, Inf)) {
  if (!is.numeric(B) || length(B)!=1L || !is.finite(B) || B < 1 || B != floor(B))
    stop("B must be a positive integer.", call.=FALSE)
  seed <- .rcs_resolve_seed(seed)
  run_test <- function(x, g) {
    a <- test_args
    if (!is.null(g)) a$nbins <- g
    a$x <- x
    do.call(.rcs_chi_test_core, a)
  }
  stream <- .rcs_reference_stream(function(b) gen(n), seed)
  x0 <- stream$get(1L)[[1L]]
  if (.rcs_generated_size(x0) != n)
    stop("rxy must return samples of size n.", call.=FALSE)
  fit0 <- run_test(x0, NULL)
  dsp <- attr(fit0, "chi_dispatch")
  test_args$type <- dsp$type; test_args$dimension <- dsp$dimension
  test_args$problem <- "gof"; test_args$verbose <- FALSE
  d <- if (dsp$dimension == "MD") NCOL(x0) else 1L
  grids <- .rcs_power_grids(nbins, dsp$type, dsp$dimension, d)
  rows_of <- function(res) {
    r <- unclass(res)
    if (is.matrix(r) && !is.null(rownames(r)) && all(rownames(r) %in% c("ES","EP")))
      rownames(r) else ""
  }
  composite <- length(unlist(attr(fit0, "parameters"))) > 0L
  # Null member closest to the alternative, per grid and partition.
  ctl <- .rcs_reference_control()
  pooled <- if (composite)
    .rcs_pool_samples(stream$get(max(2L, as.integer(ceiling(ctl$M0/n))))) else NULL
  plans <- lapply(grids, function(g) {
    fit <- if (composite) run_test(pooled, g) else run_test(x0, g)
    rows <- rows_of(fit)
    params <- attr(fit, "parameters")
    thetas <- lapply(rows, function(r) {
      if (!composite) return(NULL)
      p <- if (is.list(params)) (if (r %in% names(params)) params[[r]] else params[[1L]]) else params
      as.numeric(unlist(p))
    })
    key <- vapply(thetas, function(t) paste(format(t, digits=15), collapse=","), "")
    list(g=g, rows=rows, thetas=thetas,
         groups=split(seq_along(rows), factor(key, levels=unique(key))))
  })
  sampler <- .rcs_null_sampler(rnull=rnull, named=named, qnull=test_args$qnull,
    pnull=test_args$pnull, pdf=test_args$pdf, pmnull=test_args$pmnull,
    support=test_args$support, x=x0, type=dsp$type, dimension=dsp$dimension,
    Range=Range)
  pick <- function(res, rows, what) {
    if (is.null(res)) return(rep(NA_real_, length(rows)))
    r <- unclass(res)
    vapply(rows, function(row) {
      if (is.matrix(r)) { if (row %in% rownames(r)) r[row, what] else r[1L, what] }
      else r[[what]]
    }, numeric(1))
  }
  safe <- function(x, g) tryCatch(suppressWarnings(suppressMessages(run_test(x, g))),
                                  error=function(e) NULL)
  null_task <- function(b) lapply(plans, function(pl) {
    out <- rep(NA_real_, length(pl$rows))
    for (grp in pl$groups) {
      res <- safe(sampler(n, pl$thetas[[grp[1L]]]), pl$g)
      out[grp] <- pick(res, pl$rows, "statistic")[grp]
    }
    out
  })
  alt_task <- function(b) {
    x <- gen(n)
    lapply(plans, function(pl) {
      res <- safe(x, pl$g)
      rbind(statistic=pick(res, pl$rows, "statistic"), K=pick(res, pl$rows, "K"),
            df=pick(res, pl$rows, "df"))
    })
  }
  old <- options(RChiSquare.power.label="Bootstrap power (null)")
  on.exit(options(old), add=TRUE)
  ctx0 <- .rcs_power_context(B, null_task, cores, parallel_threshold, seed)
  null_stats <- ctx0$execute(); ctx0$close()
  options(RChiSquare.power.label="Bootstrap power (alternative)")
  ctx1 <- .rcs_power_context(B, alt_task, cores, parallel_threshold,
                             (seed %% (.Machine$integer.max - 1L)) + 1L)
  alt_stats <- ctx1$execute(); ctx1$close()
  out <- list()
  for (i in seq_along(plans)) {
    pl <- plans[[i]]
    T0 <- matrix(vapply(null_stats, function(z) z[[i]], numeric(length(pl$rows))),
                 nrow=length(pl$rows))
    A <- lapply(alt_stats, `[[`, i)
    for (j in seq_along(pl$rows)) {
      t0 <- T0[j, ]; t0 <- t0[!is.na(t0)]
      t1 <- vapply(A, function(a) a["statistic", j], numeric(1))
      kk <- vapply(A, function(a) a["K", j], numeric(1))
      df <- vapply(A, function(a) a["df", j], numeric(1))
      valid <- is.finite(t1) | (!is.na(t1) & t1 == Inf)
      pv <- vapply(t1, function(t) if (is.na(t)) NA_real_ else
        (1 + sum(t0 >= t - 1e-10*abs(t)))/(1 + length(t0)), numeric(1))
      rej <- !is.na(pv) & pv <= alpha
      crit <- if (length(t0)) {
        k <- floor(alpha*(length(t0)+1))
        if (k >= 1) sort(t0, decreasing=TRUE)[k] else Inf
      } else NA_real_
      row <- data.frame(method="simulation",
        bins=if (nzchar(pl$rows[j])) pl$rows[j] else NA_character_,
        nbins=if (is.null(pl$g)) NA_character_ else paste(pl$g, collapse="x"),
        K=NA_integer_, df=NA_integer_, mean_K=mean(kk, na.rm=TRUE),
        mean_df=mean(df, na.rm=TRUE), power=mean(rej),
        valid_fraction=mean(valid), n_invalid=sum(!valid),
        power_valid=if (any(valid)) mean(rej[valid]) else NA_real_,
        power_normal=NA_real_, power_scaled_ncx2=NA_real_,
        critical_value=crit, null_valid=length(t0), stringsAsFactors=FALSE)
      out[[length(out)+1L]] <- row
    }
  }
  ans <- do.call(rbind, out)
  if (all(is.na(ans$bins))) ans$bins <- NULL
  if (all(is.na(ans$nbins))) ans$nbins <- NULL
  else if (dsp$dimension == "1D") ans$nbins <- as.integer(ans$nbins)
  attr(ans, "chi_dispatch") <- list(problem="gof", type=dsp$type, dimension=dsp$dimension)
  attr(ans, "p.method") <- "bootstrap"
  class(ans) <- c("RChiSquare_power", "data.frame")
  ans
}

# Entry point from chi_power(): resolve sample size, scenarios and the test
# specification, then compute bootstrap-calibrated simulated power.
.rcs_chi_power_bootstrap <- function(rxy, n, test_args, nbins, par1, par2,
                                     rnull, named, B, alpha, seed, cores,
                                     parallel_threshold, Range) {
  scalar <- function(xp, yp, seed, cores) {
    gen <- .rcs_scenario_generator(rxy, xp, yp)
    k <- n
    if (is.null(k)) {
      fml <- formals(rxy)
      default_n <- if ("n" %in% names(fml) && !identical(fml$n, quote(expr=)))
        eval(fml$n) else NULL
      k <- .rcs_generated_size(gen(default_n))
    }
    .rcs_bootstrap_power(gen, k, test_args, nbins, rnull=rnull, named=named,
                         B=B, alpha=alpha, seed=seed, cores=cores,
                         parallel_threshold=parallel_threshold, Range=Range)
  }
  if (length(par1) > 1L || length(par2) > 1L)
    return(.rcs_power_curve(par1, par2, function(xp, yp) scalar(xp, yp, NULL, 1L),
                            cores, parallel_threshold, seed))
  scalar(par1, par2, seed, cores)
}
