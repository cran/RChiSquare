# Parametric bootstrap (Monte Carlo) p-values for goodness-of-fit tests.
#
# Samples of the observed size are drawn from the fitted null distribution
# and the complete test (parameter estimation, cell construction, merging and
# the minimum-divergence fit) is repeated on each. The p-value is
# (1 + #{T* >= T}) / (1 + B*), where B* is the number of bootstrap tests
# that returned a statistic. For a fully specified null the samples come from
# the null itself (a Monte Carlo test). For continuous data the ES and EP
# partitions have their own fitted parameters, so each is calibrated with
# samples from its own fitted null (one set of samples when they agree).

# Sampler from the null distribution: function(n, theta) returning raw data.
.rcs_null_sampler <- function(rnull=NULL, named=NULL, qnull=NULL, pnull=NULL,
                              pdf=NULL, pmnull=NULL, support=NULL, d=1L,
                              x=NULL, type="continuous", dimension="1D",
                              Range=c(-Inf, Inf)) {
  if (!is.null(rnull)) {
    if (!is.function(rnull)) stop("rnull must be a function.", call.=FALSE)
    takes_theta <- length(setdiff(names(formals(rnull)), "...")) >= 2L
    return(function(n, theta) {
      if (is.null(theta)) rnull(n)
      else if (takes_theta) rnull(n, theta)
      else stop("For a composite null, rnull must accept (n, theta).", call.=FALSE)
    })
  }
  if (!is.null(named)) {
    rfun <- tryCatch(get(paste0("r", named$base), mode="function"),
                     error=function(e) NULL)
    # Without an r<name> generator (e.g. a user-defined CDF) fall through to
    # the generic samplers below (inverse transform, PMF on a support).
    if (!is.null(rfun)) {
      fixed <- named$fixed; est <- named$est
      return(function(n, theta) {
        a <- fixed
        if (length(est)) a[est] <- as.list(unname(theta))
        do.call(rfun, c(list(n), a))
      })
    }
  }
  pmf <- if (!is.null(pmnull)) pmnull else pdf
  if (!is.null(pmf) && !is.null(support)) {
    # Sample support points with their null probabilities.
    return(function(n, theta) {
      p <- if (is.null(theta)) pmf(support) else pmf(support, theta)
      if (!is.numeric(p) || any(!is.finite(p)) || any(p < -1e-12))
        stop("The null PMF returned invalid probabilities.", call.=FALSE)
      i <- sample.int(NROW(support), n, replace=TRUE, prob=pmax(p, 0))
      if (is.matrix(support)) support[i, , drop=FALSE] else support[i]
    })
  }
  if (type == "continuous" && dimension == "1D" && is.function(qnull)) {
    # Inverse transform sampling.
    return(function(n, theta) {
      u <- stats::runif(n)
      if (is.null(theta)) qnull(u) else qnull(u, theta)
    })
  }
  if (type == "continuous" && dimension == "1D" && is.function(pnull)) {
    # Numerical inversion of the null CDF.
    xs <- as.numeric(x)
    return(function(n, theta) {
      .rcs_numeric_quantile(pnull, param=theta, Range=Range, sample=xs)(stats::runif(n))
    })
  }
  if (type == "discrete" && dimension == "1D" && is.function(pnull)) {
    # Integer support found from the CDF around the observed values.
    v <- .rcs_disc_input(x)$values
    if (any(v != floor(v)))
      stop("Bootstrap for non-integer categories needs pdf with support, or rnull.",
           call.=FALSE)
    return(function(n, theta) {
      Fz <- if (is.null(theta)) function(z) pnull(z) else function(z) pnull(z, theta)
      lo <- min(v); hi <- max(v); steps <- 0L
      while (Fz(lo - 1) > 1e-12 && steps < 10000L) { lo <- lo - 1; steps <- steps + 1L }
      steps <- 0L
      while (Fz(hi) < 1 - 1e-12 && steps < 100000L) { hi <- hi + 1; steps <- steps + 1L }
      k <- seq(lo, hi)
      p <- diff(c(Fz(lo - 1), Fz(k)))
      p <- pmax(p, 0)
      k[sample.int(length(k), n, replace=TRUE, prob=p)]
    })
  }
  stop("A parametric bootstrap needs a way to sample from the null: give the ",
       "null by name (e.g. \"pnorm\"), a PMF with support, a quantile function ",
       "(qnull, 1D continuous), or a generator rnull(n) / rnull(n, theta).",
       call.=FALSE)
}

# Replace the p-values of a goodness-of-fit result by bootstrap p-values.
#   run_test(x): the complete test on data x (same settings as the observed).
.rcs_gof_bootstrap <- function(ans, run_test, sampler, n, B=999L, seed=NULL,
                               cores=NULL, alpha=0.05, verbose=TRUE) {
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B < 1 || B != floor(B))
    stop("B must be a positive integer.", call.=FALSE)
  tab <- unclass(ans)
  rows <- if (is.matrix(tab)) rownames(tab) else ""
  if (is.null(rows)) rows <- as.character(seq_len(nrow(tab)))
  stat <- if (is.matrix(tab)) tab[, "statistic"] else tab[["statistic"]]
  params <- attr(ans, "parameters")
  theta_of <- function(r) {
    if (is.list(params)) {
      p <- if (r %in% names(params)) params[[r]] else params[[1L]]
    } else p <- params
    if (!length(p)) NULL else as.numeric(unlist(p))
  }
  thetas <- lapply(rows, theta_of)
  # Rows with the same fitted null share their bootstrap samples.
  key <- vapply(thetas, function(t) paste(format(t, digits=15), collapse=","), "")
  groups <- split(seq_along(rows), factor(key, levels=unique(key)))
  pick <- function(res, i) {
    if (is.null(res)) return(NA_real_)
    r <- unclass(res)
    if (is.matrix(r)) {
      if (rows[i] %in% rownames(r)) r[rows[i], "statistic"] else r[1L, "statistic"]
    } else r[["statistic"]]
  }
  task <- function(b) {
    out <- rep(NA_real_, length(rows))
    for (g in groups) {
      xs <- sampler(n, thetas[[g[1L]]])
      res <- tryCatch(suppressWarnings(suppressMessages(run_test(xs))),
                      error=function(e) NULL)
      for (i in g) out[i] <- pick(res, i)
    }
    out
  }
  old <- options(RChiSquare.power.label="Parametric bootstrap")
  on.exit(options(old), add=TRUE)
  ctx <- .rcs_power_context(B, task, cores, 30, seed)
  on.exit(ctx$close(), add=TRUE)
  sims <- do.call(rbind, ctx$execute())
  sims <- matrix(sims, nrow=B)
  valid <- colSums(!is.na(sims))
  pv <- vapply(seq_along(rows), function(i) {
    s <- sims[, i]; s <- s[!is.na(s)]
    if (!length(s)) return(NA_real_)
    (1 + sum(s >= stat[i] - 1e-10*abs(stat[i]))) / (1 + length(s))
  }, numeric(1))
  if (any(valid == 0))
    warning("No bootstrap test returned a statistic; check rnull and the null ",
            "specification.", call.=FALSE)
  if (is.matrix(tab)) {
    attr(ans, "asymptotic_p") <- stats::setNames(tab[, "p.value"], rows)
    ans[, "p.value"] <- pv
    ans[, "reject"] <- as.numeric(pv < alpha)
  } else {
    attr(ans, "asymptotic_p") <- tab[["p.value"]]
    ans[["p.value"]] <- pv
    ans[["reject"]] <- as.numeric(pv < alpha)
  }
  if (any(valid < B) && isTRUE(verbose))
    message("Parametric bootstrap: ", B - min(valid), " of ", B,
            " bootstrap tests did not return a statistic and were omitted.")
  attr(ans, "p.method") <- "bootstrap"
  attr(ans, "B") <- B
  attr(ans, "B_valid") <- stats::setNames(valid, rows)
  attr(ans, "bootstrap_statistics") <- sims
  ans
}
