# Automatically sized alternative reference data for analytic power.
#
# Analytic power needs the alternative cell probabilities. Without an
# alternative CDF/PMF they are estimated from data drawn from the generator.
# The amount of reference data is chosen automatically, by the same rule in
# every routine; B is reserved for simulation replications.
#
# * Cell probabilities: a pilot of at least M0 observations gives the largest
#   cell variance v = max q(1-q) on the relevant partitions; the reference
#   is then enlarged to M = max(M0, 1.25 v / acc^2) observations (per sample
#   for two-sample problems), so every cell probability has standard error
#   at most about acc.
# * Data-dependent partitions: routines whose partitions depend on the data
#   average the fixed-alternative power over the partitions of successive
#   reference data sets, from Pmin until the Monte Carlo standard error of
#   the average is below se_tol, or Pmax partitions.

.rcs_reference_control <- function() {
  list(acc=0.001, M0=10000, Mmax=500000, Pmin=20L, Pmax=200L, se_tol=0.002)
}

# Number of reference observations for cell variance v.
.rcs_reference_target <- function(v) {
  ctl <- .rcs_reference_control()
  if (!is.finite(v) || v <= 0) v <- 0.25
  min(ctl$Mmax, max(ctl$M0, ceiling(1.25*min(v, 0.25)/ctl$acc^2) + 1))
}

# Largest Bernoulli variance among cell probabilities.
.rcs_cell_variance <- function(...) {
  p <- unlist(list(...), use.names=FALSE)
  p <- p[is.finite(p)]
  if (!length(p)) return(0.25)
  max(p*(1-p))
}

# A lazily extended sequence of reference data sets. Data set i is generated
# from the i-th L'Ecuyer-CMRG stream of `seed`, so a data set does not depend
# on how many are drawn. The caller's random-number state is left unchanged.
.rcs_reference_stream <- function(generate, seed=NULL) {
  seed <- .rcs_resolve_seed(seed)
  env <- new.env(parent=emptyenv())
  env$data <- list()
  env$state <- NULL
  fetch <- function(k) {
    have <- length(env$data)
    if (k > have) {
      restore <- .rcs_save_rng()
      on.exit(restore(), add=TRUE)
      if (is.null(env$state)) {
        RNGkind("L'Ecuyer-CMRG")
        set.seed(seed)
        env$state <- get(".Random.seed", envir=.GlobalEnv)
      }
      for (i in seq.int(have+1L, k)) {
        assign(".Random.seed", env$state, envir=.GlobalEnv)
        env$data[[i]] <- generate(i)
        env$state <- parallel::nextRNGStream(env$state)
      }
    }
    env$data[seq_len(k)]
  }
  list(get=fetch, size=function() length(env$data))
}

# Reference for a single representative partition. `compute(refs)` returns
# list(value=..., v=largest cell variance). The pilot result is recomputed
# on the enlarged reference when more data are needed.
.rcs_reference_fixed <- function(stream, n_obs, compute) {
  ctl <- .rcs_reference_control()
  R0 <- max(1L, as.integer(ceiling(ctl$M0/n_obs)))
  res <- compute(stream$get(R0))
  R <- max(R0, as.integer(ceiling(.rcs_reference_target(res$v)/n_obs)))
  if (R > R0) res <- compute(stream$get(R))
  res$value
}

# Average over data-dependent partitions.
#   make_pool(refs): pooled reference information (probabilities);
#   partition(z): the partition(s) the test uses for reference data set z;
#   probe(part, pool): largest cell variance on that partition;
#   evaluate(part, pool): numeric matrix, one row per reported result, with
#     a "power" column (other columns are averaged as well).
# Returns the averaged matrix with attributes "partitions", "datasets" and
# "observations".
.rcs_reference_average <- function(stream, n_obs, make_pool, partition, probe, evaluate) {
  ctl <- .rcs_reference_control()
  R0 <- max(ctl$Pmin, as.integer(ceiling(ctl$M0/n_obs)))
  parts <- list()
  part_b <- function(b) {
    if (length(parts) < b || is.null(parts[[b]]))
      parts[[b]] <<- partition(stream$get(b)[[b]])
    parts[[b]]
  }
  pool <- make_pool(stream$get(R0))
  v <- max(vapply(seq_len(min(3L, R0)), function(b) probe(part_b(b), pool), numeric(1)))
  R <- max(R0, as.integer(ceiling(.rcs_reference_target(v)/n_obs)))
  if (R > R0) pool <- make_pool(stream$get(R))
  values <- list()
  b <- 0L
  repeat {
    b <- b + 1L
    values[[b]] <- evaluate(part_b(b), pool)
    if (b >= ctl$Pmax) break
    if (b >= ctl$Pmin) {
      pw <- vapply(values, function(z) z[, "power"], numeric(nrow(values[[1L]])))
      pw <- matrix(pw, nrow=nrow(values[[1L]]))
      se <- apply(pw, 1L, function(p) {
        p <- p[is.finite(p)]
        if (length(p) < 2L) 0 else stats::sd(p)/sqrt(length(p))
      })
      if (all(se < ctl$se_tol)) break
    }
  }
  arr <- simplify2array(values)
  if (is.null(dim(arr)) || length(dim(arr)) < 3L)
    arr <- array(arr, dim=c(dim(values[[1L]]), b))
  avg <- apply(arr, c(1L, 2L), function(x) if (all(!is.finite(x))) NA_real_ else mean(x[is.finite(x)]))
  avg <- matrix(avg, nrow=nrow(values[[1L]]), dimnames=dimnames(values[[1L]]))
  valid <- apply(arr[, "power", , drop=FALSE], 1L, function(x) mean(is.finite(x)))
  attr(avg, "valid") <- valid
  attr(avg, "partitions") <- b
  attr(avg, "datasets") <- R
  attr(avg, "observations") <- R*n_obs
  attr(avg, "values") <- arr
  avg
}
