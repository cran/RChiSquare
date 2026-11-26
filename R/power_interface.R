# Public power interface: snake_case argument names, null distributions by
# name, partition choice and compact printing.

# Public names of power arguments and the internal names used by the routines.
.rcs_power_names <- c(cores="maxProcessor", parallel_threshold="parallel.threshold",
                      p_method="p.method", B_permutation="B.permutation",
                      par1="xparam", par2="yparam")

# Translate public argument names in a named list to the internal names.
# Either name is accepted, but not both.
.rcs_translate_power_args <- function(args) {
  for (new in names(.rcs_power_names)) {
    old <- .rcs_power_names[[new]]
    if (!new %in% names(args)) next
    if (old %in% names(args) && !is.null(args[[old]]) && !is.null(args[[new]]))
      stop("Specify '", new, "' only once (", old, " is its former name).", call.=FALSE)
    val <- args[[new]]
    args[[new]] <- NULL
    if (!is.null(val)) args[old] <- list(val)
  }
  args
}

# Keep the requested partition in a power result or power curve.
.rcs_power_partition <- function(ans, partition) {
  if (partition == "both") return(ans)
  drop <- setdiff(c("ES","EP"), partition)
  one <- function(z) {
    if (is.data.frame(z) && "bins" %in% names(z) && any(z$bins %in% c("ES","EP"))) {
      at <- attributes(z)
      z <- z[!(z$bins %in% drop), , drop=FALSE]
      rownames(z) <- NULL
      for (nm in setdiff(names(at), c("names","row.names","class")))
        attr(z, nm) <- at[[nm]]
      class(z) <- at$class
    }
    z
  }
  if (inherits(ans, "RChiSquare_power_curve")) {
    ans$results <- lapply(ans$results, one)
    p <- ans$power
    if (is.matrix(p) && !is.null(colnames(p))) {
      keep <- !grepl(paste0("^", drop, "(_|$)"), colnames(p))
      if (any(keep)) ans$power <- p[, keep, drop=FALSE]
    }
    return(ans)
  }
  one(ans)
}

#' Automatically select a chi-square power routine
#'
#' @description Power of the chi-square tests of [chi_test()], by the
#'   analytic fixed-alternative approximation or by simulation, for a single
#'   alternative or a power curve over scenario parameters. Like
#'   [stats::power.t.test()], the result prints compactly; [summary()] and
#'   [chi_power_table()] give more detail.
#' @param rxy Alternative-data generator; for two-sample tests return list(x=...,y=...).
#' @param y For goodness-of-fit, the null CDF as a function or by name
#'   (`"pnorm"`); distribution parameters go in `...`.
#' @param ... Parameters of a null distribution given by name, the sample
#'   sizes `n` (and `m` for two-sample problems), or further arguments for the
#'   selected routine.
#' @param type Data type: auto, continuous, or discrete.
#' @param dimension Dimension: auto, 1D, or MD.
#' @param problem Problem: auto, gof, or 2sample.
#' @param alpha Significance level.
#' @param nbins Requested number of bins; default depends on the selected routine.
#' @param bins Custom continuous bin boundaries; requires selected power routine support.
#' @param minexpcount Minimum expected cell count for merging.
#' @param pnull Null cumulative distribution function for GOF; alternative to y.
#' @param qnull Null quantile function for continuous 1D GOF; not needed for
#'   a null given by name or a CDF from R passed as a function (see
#'   [chi_test()]).
#' @param phat Function estimating null parameters from data or, for a null
#'   given by name, the names of the parameters to estimate.
#' @param pstart Starting values for the null parameters of a composite GOF
#'   null; the final estimates minimize the divergence on the final cells.
#'   A null CDF/PMF with parameter arguments that have no default values
#'   requires `phat` or `pstart`.
#' @param pdf Null probability mass/density function for supported discrete GOF routines.
#' @param pmnull Null probability mass function for supported MD discrete GOF.
#' @param pmalt Alternative PMF for multidimensional discrete GOF.
#' @param support Discrete support specification for applicable GOF tests.
#' @param alt_cdf Alternative CDF for analytic power where supported.
#' @param alt_pdf Alternative PMF for discrete GOF where supported.
#' @param range Known support: `c(L, U)`, or a 2-by-d matrix for
#'   multidimensional data (a length-2 vector applies to every coordinate).
#' @param maxbins Maximum number of cells for routines that support it.
#' @param family Divergence statistic family.
#' @param lambda Power-divergence parameter for custom family.
#' @param method Power method: analytic, simulation, or both where supported.
#'   When omitted, the routine default (analytic) is used for
#'   family='pearson' and simulation for other families.
#' @param B Number of simulation replications (`method = "simulation"`).
#'   Analytic power does not use it: without `alt_cdf` (or `alt_pdf`,
#'   `pmalt`) the alternative cell probabilities are estimated from reference
#'   data whose size is chosen automatically, so that each cell probability
#'   has a standard error of about 0.001; data-dependent partitions are
#'   averaged until the Monte Carlo error of the average is below 0.002.
#' @param par1,par2 Scenario parameters, paired elementwise. They are passed
#'   in order to the alternative generator; a vector of values gives a power
#'   curve. `xparam`/`yparam` are accepted as former names.
#' @param p_method Calibration of the simulated tests: `"chisq"`
#'   (asymptotic), `"permutation"` (two-sample tests) or `"bootstrap"`
#'   (goodness-of-fit tests, see [chi_test()]). Bootstrap power needs `2B`
#'   tests rather than `B^2`: the null distribution of the statistic is
#'   simulated once, from the null member closest to the alternative (the
#'   minimum-divergence fit to a large alternative sample, separately for ES
#'   and EP), and each simulated test under the alternative rejects when its
#'   bootstrap p-value against these null statistics is at most `alpha`.
#'   The result reports the estimated critical value in `critical_value`.
#' @param rnull Generator of null samples for bootstrap power, as in
#'   [chi_test()]; not needed for a null given by name, a PMF with support,
#'   or one-dimensional data.
#' @param B_permutation Number of permutations per simulated test when
#'   `p_method = "permutation"`.
#' @param partition For continuous data, report `"both"` partitions, or only
#'   `"ES"` or `"EP"`.
#' @param cores Maximum number of worker processes.
#' @param parallel_threshold Estimated runtime in seconds above which the
#'   calculation runs in parallel.
#' @param seed Random seed for reproducibility.
#' @param verbose Whether to report ambiguous automatic classification.
#' @return A data frame of class `RChiSquare_power` (one row per method,
#'   partition and bin count), or for a vector of scenario parameters an
#'   `RChiSquare_power_curve`. Former argument names (`Range`, `Ranges`,
#'   `maxProcessor`, `parallel.threshold`, `p.method`, `B.permutation`,
#'   `xparam`, `yparam`) are still accepted.
#' @examples
#' # Analytic power (the default for Pearson's statistic): fitted normal
#' # null against a t distribution with 4 degrees of freedom.
#' chi_power(function(n) rt(n, 4), "pnorm", phat=c("mean","sd"),
#'   n=200, nbins=8, cores=1, seed=201)
#'
#' # With a known alternative CDF no reference samples are needed.
#' chi_power(function(n) rnorm(n, 0.3), "pnorm",
#'   alt_cdf=function(z) pnorm(z, 0.3), n=100, nbins=c(5, 8))
#'
#' # Discrete GOF: Poisson null with estimated rate, overdispersed data.
#' chi_power(function(n) rnbinom(n, size=5, mu=2.5), "ppois",
#'   phat="lambda", n=150, type="discrete", cores=1, seed=203)
#'
#' # Simulated power. B=50 only keeps the example fast.
#' chi_power(function(n, m) list(x=rnorm(n), y=rnorm(m, 0.3)),
#'   n=40, m=45, nbins=4, method="simulation", B=50, cores=1, seed=202)
#'
#' # Power curve over a location shift, analytic, EP partition only.
#' chi_power(function(n, shift) rnorm(n, shift), "pnorm", par1=c(0, .2, .4),
#'   n=100, nbins=6, partition="EP", cores=1, seed=204)
#' @export
chi_power <- function(rxy, y=NULL, ..., type=c("auto","continuous","discrete"),
                      dimension=c("auto","1D","MD"),
                      problem=c("auto","gof","2sample"),
                      alpha=.05, nbins=NULL, bins=NULL,
                      minexpcount=5, pnull=NULL, qnull=NULL, phat=NULL,
                      pstart=NULL, pdf=NULL, pmnull=NULL, pmalt=NULL,
                      support=NULL, alt_cdf=NULL, alt_pdf=NULL,
                      range=NULL, maxbins=NULL,
                      family="pearson", lambda=NULL, method=NULL, B=1000,
                      par1=NULL, par2=NULL, p_method=NULL, B_permutation=NULL,
                      rnull=NULL,
                      partition=c("both","ES","EP"),
                      cores=NULL, parallel_threshold=30, seed=NULL,
                      verbose=getOption("RChiSquare.verbose",TRUE)) {
  supplied <- setdiff(names(match.call(expand.dots=FALSE))[-1L], "...")
  partition <- .rcs_match_choice(partition, c("both","ES","EP"), "partition")
  dots <- list(...)
  lg <- .rcs_take_legacy(dots, list(range=range))
  dots <- lg$dots; range <- lg$current$range
  nn <- .rcs_named_null_args(y, pnull, dots, phat, pstart, lambda, family, qnull)
  if (!is.null(nn)) {
    y <- NULL; pnull <- nn$pnull; dots <- nn$dots; lambda <- nn$lambda
    phat <- nn$phat; pstart <- nn$pstart
    if (is.null(qnull) && !is.null(nn$qnull)) { qnull <- nn$qnull; supplied <- union(supplied, "qnull") }
    supplied <- setdiff(union(supplied, "pnull"), c("y","phat","pstart"))
    if (!is.null(phat)) supplied <- union(supplied, "phat")
    if (!is.null(pstart)) supplied <- union(supplied, "pstart")
    if (is.null(lambda)) supplied <- setdiff(supplied, "lambda")
    if (problem[1L]=="auto") problem <- "gof"
    if (type[1L]=="auto" && nn$discrete) type <- "discrete"
  }
  if (identical(p_method, "bootstrap")) {
    # Simulated power of the parametric-bootstrap goodness-of-fit test.
    if (!is.null(method) && !identical(method, "simulation"))
      stop("p_method = \"bootstrap\" is available only for method = \"simulation\".", call.=FALSE)
    if (is.function(y)) { if (!is.null(pnull)) stop("Specify pnull using y or pnull, not both.", call.=FALSE); pnull <- y }
    if (is.null(pnull) && is.null(pdf) && is.null(pmnull))
      stop("p_method = \"bootstrap\" is for goodness-of-fit power; use ",
           "\"permutation\" for two-sample power.", call.=FALSE)
    test_args <- list(alpha=alpha, minexpcount=minexpcount, pnull=pnull, qnull=qnull,
                      phat=phat, pstart=pstart, pdf=pdf, pmnull=pmnull,
                      support=support, bins=bins, maxbins=maxbins, range=range,
                      family=family, lambda=lambda,
                      type=.rcs_match_choice(type, c("auto","continuous","discrete"), "type"),
                      dimension=.rcs_match_choice(dimension, c("auto","1D","MD"), "dimension"),
                      problem="gof", verbose=FALSE)
    test_args <- test_args[!vapply(test_args, is.null, logical(1))]
    if (!"family" %in% supplied) test_args$family <- NULL
    if (!"minexpcount" %in% supplied) test_args$minexpcount <- NULL
    named <- if (!is.null(nn)) list(base=nn$base, fixed=nn$fixed, est=nn$est) else NULL
    ans <- .rcs_chi_power_bootstrap(rxy, dots$n, test_args, nbins, par1, par2,
      rnull, named, B, alpha, seed, cores, parallel_threshold,
      if (is.numeric(range) && length(range)==2L) range else c(-Inf, Inf))
    return(.rcs_power_partition(ans, partition))
  }
  if (is.null(qnull)) {
    known <- .rcs_known_quantile(if (is.function(y)) y else pnull)
    if (!is.null(known)) { qnull <- known; supplied <- union(supplied, "qnull") }
  }
  engine <- c("alpha","nbins","bins","minexpcount","pnull","qnull","phat",
              "pstart","pdf","pmnull","pmalt","support","alt_cdf","alt_pdf",
              "maxbins","family","lambda","method","B","seed")
  args <- list(rxy=rxy, y=y)
  for (nm in intersect(engine, supplied)) args[nm] <- list(get(nm))
  if (!is.null(range)) args$range <- range
  if (!is.null(par1)) args$par1 <- par1
  if (!is.null(par2)) args$par2 <- par2
  public <- list(p_method=p_method, B_permutation=B_permutation, cores=cores)
  if ("parallel_threshold" %in% supplied) public$parallel_threshold <- parallel_threshold
  args <- c(args, .rcs_translate_power_args(c(public, dots)))
  args <- c(args, list(type=type, dimension=dimension, problem=problem, verbose=verbose))
  ans <- do.call(.rcs_chi_power_core, args)
  .rcs_power_partition(ans, partition)
}

.rcs_power_header <- function(d) {
  if (is.null(d)) return("Chi-square power calculation")
  paste0("Chi-square ", if (identical(d$problem, "gof")) "goodness-of-fit" else
    "two-sample", " power calculation (", d$type, ", ", d$dimension, ")")
}

#' @exportS3Method print RChiSquare_power
print.RChiSquare_power <- function(x, digits=4, ...) {
  # A column subset (e.g. x[, "power", drop=FALSE]) prints as a data frame.
  if (!all(c("method","power") %in% names(x))) {
    print(as.data.frame(unclass(x), stringsAsFactors=FALSE), digits=digits, ...)
    return(invisible(x))
  }
  cat("\n     ", .rcs_power_header(attr(x, "chi_dispatch")), "\n\n", sep="")
  d <- as.data.frame(unclass(x), stringsAsFactors=FALSE)
  keys <- intersect(c("method","bins","nbins","K","df"), names(d))
  # One column of recommended power; simulated rows report their own estimate.
  shown <- d[, keys, drop=FALSE]
  shown$power <- signif(d$power, digits)
  if ("method" %in% names(d) && "power_valid" %in% names(d) &&
      any(d$method=="simulation" & is.finite(d$power_valid) & d$power_valid != d$power))
    shown$power_valid <- signif(d$power_valid, digits)
  for (nm in intersect(c("K","df"), names(shown)))
    if (all(is.na(shown[[nm]]))) shown[[nm]] <- NULL
  # Discrete routines without a bin count report nbins = Inf.
  if ("nbins" %in% names(shown) && is.numeric(shown$nbins) &&
      all(is.infinite(shown$nbins))) shown$nbins <- NULL
  names(shown)[names(shown)=="bins"] <- "partition"
  print(shown, row.names=FALSE, right=TRUE)
  if (any(d$method == "analytic"))
    cat("\nAnalytic: fixed-alternative approximation; summary() shows the alternatives.\n")
  else if (identical(attr(x, "p.method"), "bootstrap"))
    cat("\nSimulated: rejection rate of the parametric-bootstrap test (critical values from",
        max(x$null_valid), "null samples).\n")
  else cat("\nSimulated: rejection rate over the replications.\n")
  invisible(x)
}

#' @exportS3Method print RChiSquare_power_curve
print.RChiSquare_power_curve <- function(x, digits=4, ...) {
  d <- if (length(x$results)) attr(x$results[[1L]], "chi_dispatch") else NULL
  cat("\n     ", sub("calculation", "curve", .rcs_power_header(d)), "\n\n", sep="")
  p <- x$power
  if (is.null(p)) {
    cat("Results for", length(x$results), "alternatives; see x$results.\n")
    return(invisible(x))
  }
  print(signif(as.matrix(p), digits))
  invisible(x)
}
