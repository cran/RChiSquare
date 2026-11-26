# Public test interface: formula and probability-vector input, null
# distributions by name, missing values, partition choice and printing.

# Legacy argument names (before 1.1.0) accepted as aliases of the new ones.
.rcs_legacy_names <- c(Range="range", Ranges="range", p.method="p_method",
                       maxProcessor="cores", parallel.threshold="parallel_threshold",
                       target_power="power")

# Move legacy-named entries of `dots` to `current` (a named list of the new
# arguments, NULL when not supplied). Returns list(dots, current).
.rcs_take_legacy <- function(dots, current) {
  for (old in intersect(names(dots), names(.rcs_legacy_names))) {
    new <- .rcs_legacy_names[[old]]
    if (!new %in% names(current)) next
    if (!is.null(current[[new]]))
      stop("Specify '", new, "' only once (", old, " is its former name).", call.=FALSE)
    current[new] <- list(dots[[old]])
    dots[[old]] <- NULL
  }
  list(dots=dots, current=current)
}

# ---------------------------------------------------------------------------
# Null distributions given by name, e.g. "pnorm" or "norm".

.rcs_dist_info <- function(name) {
  if (!is.character(name) || length(name)!=1L || is.na(name))
    stop("A named null distribution must be a single character string.", call.=FALSE)
  base <- sub("^p", "", name)
  cdf_name <- paste0("p", base)
  cdf <- tryCatch(get(cdf_name, mode="function"), error=function(e) NULL)
  if (is.null(cdf))
    stop("Cannot find the CDF '", cdf_name, "' for the named null distribution.", call.=FALSE)
  qf <- tryCatch(get(paste0("q", base), mode="function"), error=function(e) NULL)
  discrete <- base %in% c("pois","binom","nbinom","geom","hyper","signrank","wilcox")
  fm <- formals(cdf)
  params <- setdiff(names(fm)[-1L], c("lower.tail","log.p","..."))
  list(name=cdf_name, base=base, cdf=cdf, qf=if (discrete) NULL else qf,
       discrete=discrete, params=params, formals=fm)
}

# Quantile function matching a continuous CDF from R itself, when the null
# CDF is passed as a function (e.g. y = pnorm): qnorm, qgamma, ...
.rcs_known_quantile <- function(cdf) {
  if (!is.function(cdf)) return(NULL)
  for (base in c("norm","lnorm","exp","gamma","weibull","unif","beta","logis",
                 "cauchy","t","chisq","f")) {
    if (identical(cdf, get(paste0("p", base), envir=asNamespace("stats"))))
      return(get(paste0("q", base), envir=asNamespace("stats")))
  }
  NULL
}

# Observed values and weights from raw data or a 1D frequency table.
.rcs_weighted_values <- function(z) {
  if (inherits(z, "table") && length(dim(z)) <= 1L)
    return(list(v=as.numeric(names(z)), w=as.numeric(z)))
  if ((is.matrix(z) || is.data.frame(z)) && ncol(z)==2L &&
      identical(colnames(z), c("vals","x")))
    return(list(v=as.numeric(z[,1L]), w=as.numeric(z[,2L])))
  z <- as.numeric(unlist(z))
  list(v=z, w=rep(1, length(z)))
}

# Rough (moment) starting values for estimated parameters of common families.
# They only start the minimum-divergence fit on the final cells.
.rcs_moment_start <- function(info, est, z, fixed) {
  vw <- .rcs_weighted_values(z)
  v <- vw$v; w <- vw$w; W <- sum(w)
  m <- sum(w*v)/W
  s2 <- if (W > 1) sum(w*(v-m)^2)/(W-1) else 1
  if (!is.finite(s2) || s2 <= 0) s2 <- max(1e-8, abs(m)*1e-3)
  pos <- v > 0
  lm <- if (any(pos)) sum(w[pos]*log(v[pos]))/sum(w[pos]) else 0
  ls <- if (sum(w[pos]) > 1) sqrt(sum(w[pos]*(log(v[pos])-lm)^2)/(sum(w[pos])-1)) else 1
  if (!is.finite(ls) || ls <= 0) ls <- 1
  size <- if (!is.null(fixed$size)) fixed$size else NA_real_
  guess <- switch(info$base,
    norm=c(mean=m, sd=sqrt(s2)),
    lnorm=c(meanlog=lm, sdlog=ls),
    exp=c(rate=1/m),
    gamma=c(shape=m^2/s2, rate=m/s2, scale=s2/m),
    weibull={ k <- 1.2825/ls; c(shape=k, scale=exp(lm + 0.5772/k)) },
    unif=c(min=min(v), max=max(v)),
    beta={ cc <- m*(1-m)/s2 - 1; c(shape1=m*cc, shape2=(1-m)*cc) },
    logis=c(location=m, scale=sqrt(3*s2)/pi),
    cauchy=c(location=stats::median(rep(v, times=pmax(0, round(w)))),
             scale=max(1e-8, stats::IQR(rep(v, times=pmax(0, round(w))))/2)),
    t=c(df=if (s2 > 1) 2*s2/(s2-1) else 5),
    chisq=c(df=m),
    pois=c(lambda=m),
    binom={ if (is.finite(size)) c(prob=m/size) else {
      n0 <- if (m > s2) max(1, round(m^2/(m-s2))) else max(v)
      c(size=n0, prob=m/n0) } },
    nbinom=c(size=if (s2 > m) m^2/(s2-m) else 10, prob=min(1-1e-6, m/s2), mu=m),
    geom=c(prob=1/(1+m)),
    c())
  missing_start <- setdiff(est, names(guess))
  if (length(missing_start))
    stop("No automatic starting value for parameter(s) ",
         paste(missing_start, collapse=", "), " of ", info$name,
         "; supply pstart, e.g. pstart=c(", missing_start[1L], "=1).", call.=FALSE)
  out <- guess[est]
  out[!is.finite(out)] <- 1
  out
}

# Build pnull/qnull/phat from a named distribution. `fixed` holds parameter
# values given through `...`; `est` names the estimated parameters.
.rcs_named_null <- function(info, fixed, est, pstart) {
  unknown <- setdiff(c(names(fixed), est), info$params)
  if (length(unknown))
    stop("'", paste(unknown, collapse="', '"), "' ",
         if (length(unknown)==1L) "is not a parameter" else "are not parameters",
         " of ", info$name, ".", call.=FALSE)
  if (length(intersect(names(fixed), est)))
    stop("A parameter cannot be both fixed and estimated: ",
         paste(intersect(names(fixed), est), collapse=", "), call.=FALSE)
  required <- info$params[vapply(info$formals[info$params],
    function(a) identical(a, quote(expr=)), logical(1))]
  # Alternative parametrizations: pnbinom takes prob or mu.
  if (info$base == "nbinom" && "mu" %in% c(names(fixed), est)) {
    if ("prob" %in% c(names(fixed), est))
      stop("Give either prob or mu for ", info$name, ", not both.", call.=FALSE)
    required <- setdiff(required, "prob")
  }
  unset <- setdiff(required, c(names(fixed), est))
  if (length(unset))
    stop(info$name, " needs parameter(s) ", paste(unset, collapse=", "),
         ": give values through '...' (e.g. ", unset[1L], "=1) or estimate them ",
         "with phat=c(\"", unset[1L], "\").", call.=FALSE)
  cdf <- info$cdf; qf <- info$qf
  if (!length(est)) {
    return(list(pnull=function(z) do.call(cdf, c(list(z), fixed)),
                qnull=if (is.null(qf)) NULL else function(u) do.call(qf, c(list(u), fixed)),
                phat=NULL, pstart=NULL))
  }
  with_theta <- function(f) function(z, theta) {
    a <- fixed
    a[est] <- as.list(unname(theta))
    do.call(f, c(list(z), a))
  }
  phat <- if (is.null(pstart)) local({
    i <- info; e <- est; fx <- fixed
    function(z) .rcs_moment_start(i, e, z, fx)
  }) else NULL
  list(pnull=with_theta(cdf), qnull=if (is.null(qf)) NULL else with_theta(qf),
       phat=phat, pstart=if (is.null(pstart)) NULL else unname(pstart[est]))
}

# Resolve a null distribution given by name (in y or pnull). Returns NULL
# when the null is not given by name. Distribution parameters are taken from
# `dots`; for distributions with a `lambda` parameter (e.g. ppois), `lambda`
# is that parameter unless family = "custom".
.rcs_named_null_args <- function(y, pnull, dots, phat, pstart, lambda, family, qnull=NULL) {
  named <- NULL
  if (is.character(y) && length(y)==1L) {
    if (!is.null(pnull)) stop("Specify the null CDF using y or pnull, not both.", call.=FALSE)
    named <- y
  } else if (is.character(pnull) && length(pnull)==1L) named <- pnull
  if (is.null(named)) {
    if (is.character(phat))
      stop("phat may name parameters only for a null distribution given by name.", call.=FALSE)
    return(NULL)
  }
  info <- .rcs_dist_info(named)
  fixed <- dots[intersect(names(dots), info$params)]
  dots <- dots[setdiff(names(dots), info$params)]
  if ("lambda" %in% info$params && !is.null(lambda) && !identical(family, "custom")) {
    if (!is.null(fixed$lambda)) stop("lambda supplied twice.", call.=FALSE)
    fixed$lambda <- lambda; lambda <- NULL
  }
  est <- if (is.character(phat)) phat else
    if (!is.null(pstart) && !is.null(names(pstart))) names(pstart) else character()
  if (!is.null(phat) && !is.character(phat))
    stop("For a null given by name, phat names the estimated parameters, e.g. phat=c(\"mean\",\"sd\").", call.=FALSE)
  if (!is.null(pstart)) {
    if (is.null(names(pstart)) && !is.character(phat))
      stop("For a null given by name, name pstart by parameter, e.g. pstart=c(mean=0).", call.=FALSE)
    if (!is.null(names(pstart))) {
      if (!setequal(names(pstart), est))
        stop("The names of pstart must match the estimated parameters.", call.=FALSE)
      pstart <- pstart[est]
    } else if (length(pstart) != length(est))
      stop("pstart must have one value per estimated parameter.", call.=FALSE)
    pstart <- stats::setNames(as.numeric(pstart), est)
  }
  nn <- .rcs_named_null(info, fixed, est, pstart)
  nn$dots <- dots; nn$lambda <- lambda; nn$discrete <- info$discrete; nn$est <- est
  nn$base <- info$base; nn$fixed <- fixed
  nn
}

# Name of a data argument for printing; data passed by value (do.call) or
# long expressions are shown by the argument name.
.rcs_arg_name <- function(expr, default) {
  if (!is.call(expr) && !is.name(expr)) return(default)
  txt <- deparse(expr, width.cutoff=60L)
  if (length(txt) > 1L || nchar(txt) > 60L) default else txt
}

# ---------------------------------------------------------------------------
# Missing values and formula input.

.rcs_drop_missing <- function(z, label, verbose) {
  if (is.null(z) || is.function(z) || is.character(z) && length(z)==1L) return(z)
  if (!is.null(.rcs_frequency_dimension(z)) || inherits(z, "table")) return(z)
  if (is.list(z) && !is.data.frame(z)) return(z)
  if (is.matrix(z) || is.data.frame(z)) {
    keep <- stats::complete.cases(z)
    if (!all(keep)) {
      if (isTRUE(verbose)) message("Removed ", sum(!keep), " row(s) with missing values from ", label, ".")
      z <- z[keep, , drop=FALSE]
    }
    return(z)
  }
  if (anyNA(z)) {
    if (isTRUE(verbose)) message("Removed ", sum(is.na(z)), " missing value(s) from ", label, ".")
    z <- z[!is.na(z)]
  }
  z
}

.rcs_formula_samples <- function(formula, data) {
  if (length(formula) != 3L)
    stop("The formula needs a response and a grouping variable: response ~ group.", call.=FALSE)
  mf <- stats::model.frame(formula, data=if (is.null(data)) parent.frame(2) else data,
                           na.action=stats::na.omit)
  if (ncol(mf) != 2L)
    stop("The formula must have exactly one grouping variable on the right-hand side.", call.=FALSE)
  response <- mf[[1L]]
  group <- factor(mf[[2L]])
  lv <- levels(droplevels(group))
  if (length(lv) != 2L)
    stop("The grouping variable must have exactly two levels; it has ", length(lv), ".", call.=FALSE)
  pick <- function(level) {
    keep <- group == level
    if (is.matrix(response)) response[keep, , drop=FALSE] else response[keep]
  }
  list(x=pick(lv[1L]), y=pick(lv[2L]), levels=lv,
       data.name=paste(deparse(formula[[2L]]), "by", deparse(formula[[3L]])))
}

# ---------------------------------------------------------------------------

.rcs_family_label <- function(family, lambda) {
  lam <- .rcs_family(family, lambda)
  switch(if (family=="custom") "custom" else family,
    pearson="Pearson", likelihood="likelihood-ratio",
    "freeman-tukey"="Freeman-Tukey", "modified-likelihood"="modified likelihood-ratio",
    "cressie-read"="Cressie-Read", neyman="Neyman",
    custom=paste0("power-divergence (lambda = ", format(lam), ")"))
}

.rcs_statistic_name <- function(family) {
  switch(family, pearson="X-squared", likelihood="G-squared", "T")
}

# Keep the requested partition rows (and their cell tables) of a test result.
.rcs_select_partition <- function(ans, partition) {
  if (partition=="both" || !is.matrix(ans) || !all(c("ES","EP") %in% rownames(ans)))
    return(ans)
  keep <- attributes(ans)
  keep <- keep[setdiff(names(keep), c("dim","dimnames","class"))]
  out <- unclass(ans)[partition, , drop=FALSE]
  for (nm in names(keep)) attr(out, nm) <- keep[[nm]]
  # Per-partition attributes (cell tables, fitted parameters, ...).
  for (nm in names(keep)) {
    a <- keep[[nm]]
    if (is.list(a) && !is.data.frame(a) && setequal(names(a), c("ES","EP")))
      attr(out, nm) <- a[partition]
  }
  class(out) <- class(ans)
  out
}

#' Chi-square goodness-of-fit and two-sample tests
#'
#' @description One interface to Cressie--Read power-divergence tests for
#'   discrete and continuous data in one, two or three dimensions. The test is
#'   selected from the data; `problem`, `type` and `dimension` override the
#'   automatic choice. Options not applicable to the selected test produce a
#'   clear error.
#'
#'   Goodness-of-fit nulls can be given as a CDF function, by name
#'   (`chi_test(x, "pnorm", mean=0, sd=2)`, as in [stats::ks.test()]), or for
#'   categorical data as a vector of category probabilities `p` (as in
#'   [stats::chisq.test()]). Two samples can be given as `x` and `y` or with a
#'   formula `response ~ group`.
#'
#' @param x Observed data: a numeric vector, matrix or data frame (rows are
#'   observations), a factor or character vector (with `p`), a one-, two- or
#'   three-way frequency [table()] with numeric category labels, another
#'   supported frequency format, or a formula `response ~ group` (with `data`) for a
#'   two-sample test. For a formula, `x` is the first level of `group` and `y`
#'   the second; use `cbind(a, b, c) ~ group` for multidimensional responses.
#' @param y Second sample for two-sample tests; for goodness-of-fit, the null
#'   CDF as a function or by name (`"pnorm"` or `"norm"`).
#' @param ... Parameters of a null distribution given by name (e.g.
#'   `mean=0, sd=2`), or further arguments for the selected routine.
#' @param data Data frame for the formula interface.
#' @param type Data type: auto, continuous, or discrete.
#' @param dimension Dimension: auto, 1D, or MD.
#' @param problem Problem: auto, gof, or 2sample.
#' @param alpha Significance level for the `reject` indicator.
#' @param nbins Requested number of bins; default depends on the selected routine.
#' @param bins Custom continuous boundaries: numeric vector (1D) or list of vectors (MD).
#' @param minexpcount Minimum expected cell count for merging.
#' @param pnull Null CDF for goodness-of-fit (function or name); alternative to `y`.
#' @param qnull Null quantile function for continuous 1D goodness-of-fit,
#'   used to build the equal-probability cells. It is not needed for a null
#'   given by name (`"pnorm"` uses `qnorm`) or for a CDF from R passed as a
#'   function (`y = pnorm`); otherwise the CDF is inverted numerically.
#' @param phat Function estimating the null parameters from the data, or, for a
#'   null given by name, the names of the parameters to estimate
#'   (`phat=c("mean","sd")`).
#' @param pstart Starting values for the null parameters of a composite null;
#'   the final estimates minimize the divergence on the final cells. For a
#'   null given by name, a named vector also marks those parameters as
#'   estimated. A null CDF/PMF with parameter arguments that have no default
#'   values requires `phat` or `pstart`.
#' @param pdf Null probability mass function for discrete goodness-of-fit.
#' @param pmnull Null probability mass function (alias of `pdf` for multidimensional data).
#' @param p Null category probabilities for categorical goodness-of-fit, as
#'   in [stats::chisq.test()]: named by category, or in the order of the
#'   sorted distinct values of `x`. `x` may be a vector of categories or a table.
#' @param support Discrete support specification for applicable goodness-of-fit tests.
#' @param values Explicit discrete categories for applicable 1D tests.
#' @param range Known support: `c(L, U)` (either may be infinite), or a 2-by-d
#'   matrix of lower and upper limits for multidimensional data. A length-2
#'   vector applies the same limits to every coordinate.
#' @param maxbins Maximum number of final cells for routines that support it.
#' @param family Divergence statistic family.
#' @param lambda Power-divergence parameter for custom family. For a null
#'   given by name with a `lambda` parameter (`"ppois"`), `lambda` is that
#'   distribution parameter unless `family = "custom"`.
#' @param p_method How p-values are computed: `"chisq"` (default, the
#'   asymptotic chi-square distribution), `"permutation"` (two-sample tests:
#'   random relabellings of the pooled data), or `"bootstrap"`
#'   (goodness-of-fit tests: parametric bootstrap). The bootstrap draws
#'   samples of the observed size from the fitted null distribution and
#'   repeats the complete test on each, including parameter estimation, cell
#'   construction and merging, so it does not rely on the chi-square
#'   approximation or on its degrees of freedom. For a fully specified null
#'   it is a Monte Carlo test. With continuous data the ES and EP tests are
#'   each calibrated under their own fitted null. The p-value is
#'   `(1 + #{T* >= T}) / (1 + B)`; the asymptotic p-values are kept in
#'   `attr(result, "asymptotic_p")`.
#' @param B Number of permutations (`"permutation"`) or bootstrap samples
#'   (`"bootstrap"`, default 999).
#' @param rnull Generator of null samples for `p_method = "bootstrap"`:
#'   `function(n)` for a fully specified null, `function(n, theta)` for a
#'   composite null, returning data in the same form as `x`. It is not needed
#'   for a null given by name (`"pnorm"` uses `rnorm`), a PMF with `support`
#'   or `p`, or one-dimensional continuous data with `qnull` or `pnull`
#'   (inverse-transform sampling), or one-dimensional integer data with a CDF.
#' @param cores Maximum number of worker processes for the bootstrap.
#' @param partition For continuous data, report `"both"` partitions, or only
#'   `"ES"` or `"EP"`. Choose the partition in advance: selecting the one with
#'   the smaller p-value after seeing both inflates the Type I error.
#' @param seed Optional nonnegative integer seed for the permutations or
#'   bootstrap samples; the caller's random-number state is restored
#'   afterwards. With `NULL` (default) the current random-number stream is
#'   used, so `set.seed()` beforehand also makes the result reproducible.
#'   Asymptotic tests involve no randomness and ignore it.
#' @param verbose Whether to report messages, such as removed missing values
#'   or an ambiguous automatic classification.
#' @return An object of class `RChiSquare_test`: a matrix with rows `ES` and
#'   `EP` (continuous data) or a named vector (discrete data) with columns
#'   `statistic`, `p.value`, `df`, `K` (final cells) and `reject`. Printing
#'   gives a compact report; [summary()] adds fitted parameters,
#'   [chi_cells()] the cell-level counts and contributions, and [as_htest()]
#'   a standard `htest` object. Missing values are removed with a message.
#'   Former argument names (`Range`, `Ranges`, `p.method`) are still accepted.
#' @examples
#' set.seed(101)
#' x <- rnorm(80, mean=0.5, sd=1.2)
#' # Fully specified normal null, by name.
#' chi_test(x, "pnorm", mean=0.5, sd=1.2)
#' # Composite null: estimate mean and sd.
#' chi_test(x, "pnorm", phat=c("mean","sd"), nbins=6)
#'
#' # Categorical goodness-of-fit with category probabilities.
#' colour <- sample(c("red","green","blue"), 200, replace=TRUE, prob=c(.5,.3,.2))
#' chi_test(colour, p=c(red=.5, green=.3, blue=.2))
#'
#' # Two-sample tests, with and without a formula.
#' chi_test(rnorm(50), rnorm(55, mean=0.3), nbins=4)
#' chi_test(cbind(long, lat, depth) ~ mag >= median(mag), data=datasets::quakes,
#'          nbins=c(4, 4, 4), family="likelihood")
#'
#' # Real data: are yearly counts of great discoveries Poisson?
#' fit <- chi_test(as.numeric(datasets::discoveries), "ppois", phat="lambda")
#' fit
#' summary(fit)       # adds the fitted rate and the cells
#' chi_cells(fit)     # cell counts, residuals and contributions
#' # Parametric bootstrap p-value: no chi-square approximation needed.
#' chi_test(as.numeric(datasets::discoveries), "ppois", phat="lambda",
#'          p_method="bootstrap", B=99, seed=1)
#'
#' # Likelihood-ratio statistic and permutation p-values (two samples).
#' chi_test(rnorm(60), rnorm(60, mean=0.5), nbins=4, family="likelihood",
#'          p_method="permutation", B=199, seed=1)
#'
#' # Two-dimensional goodness-of-fit: the joint null CDF takes a vector.
#' z <- cbind(rnorm(200), rnorm(200))
#' chi_test(z, function(u) pnorm(u[1])*pnorm(u[2]), nbins=c(3, 3))
#' @export
chi_test <- function(x, y=NULL, ..., data=NULL,
                     type=c("auto","continuous","discrete"),
                     dimension=c("auto","1D","MD"),
                     problem=c("auto","gof","2sample"),
                     alpha=.05, nbins=NULL, bins=NULL, minexpcount=5,
                     pnull=NULL, qnull=NULL, phat=NULL, pstart=NULL,
                     pdf=NULL, pmnull=NULL, p=NULL, support=NULL, values=NULL,
                     rnull=NULL,
                     range=NULL, maxbins=NULL,
                     family="pearson", lambda=NULL, p_method=NULL, B=NULL,
                     partition=c("both","ES","EP"), seed=NULL, cores=NULL,
                     verbose=getOption("RChiSquare.verbose",TRUE)) {
  supplied <- setdiff(names(match.call(expand.dots=FALSE))[-1L], "...")
  partition <- .rcs_match_choice(partition, c("both","ES","EP"), "partition")
  dots <- list(...)
  lg <- .rcs_take_legacy(dots, list(range=range, p_method=p_method))
  dots <- lg$dots; range <- lg$current$range; p_method <- lg$current$p_method

  # Data and its name.
  if (inherits(x, "formula")) {
    if (!is.null(y)) stop("With a formula, give the samples through the formula, not y.", call.=FALSE)
    fs <- .rcs_formula_samples(x, data)
    x <- fs$x; y <- fs$y; data.name <- fs$data.name
    problem <- "2sample"
  } else {
    xname <- .rcs_arg_name(substitute(x), "x")
    data.name <- if (!is.null(y) && !is.function(y) && !is.character(y))
      paste(xname, "and", .rcs_arg_name(substitute(y), "y")) else xname
  }
  # Two- and three-way frequency tables become coordinate-count records.
  if (inherits(x, "table") && length(dim(x)) %in% 2:3) x <- sq2rec(x)
  if (inherits(y, "table") && length(dim(y)) %in% 2:3) y <- sq2rec(y)
  x <- .rcs_drop_missing(x, "x", verbose)
  y <- .rcs_drop_missing(y, "y", verbose)

  # Categorical goodness-of-fit with category probabilities, as chisq.test().
  categories <- NULL
  if (!is.null(p)) {
    if (!is.null(y) || !is.null(pnull) || !is.null(pdf) || !is.null(pmnull) ||
        !is.null(phat) || !is.null(pstart))
      stop("With p, do not also supply y, pnull, pdf, pmnull, phat or pstart.", call.=FALSE)
    if (!is.numeric(p) || anyNA(p) || any(p < 0) || abs(sum(p)-1) > 1e-8)
      stop("p must contain nonnegative probabilities summing to one.", call.=FALSE)
    if (inherits(x, "table") && length(dim(x)) <= 1L) {
      counts <- as.numeric(x); obs_cat <- names(x)
    } else {
      obs <- as.character(x)
      obs_cat <- sort(unique(x)); obs_cat <- as.character(obs_cat)
      counts <- NULL
    }
    categories <- if (!is.null(names(p))) names(p) else {
      if (length(obs_cat) != length(p))
        stop("Unnamed p must have one probability per distinct value of x (",
             length(obs_cat), "); otherwise name p by category.", call.=FALSE)
      obs_cat
    }
    if (anyDuplicated(categories)) stop("Categories in p must be distinct.", call.=FALSE)
    if (is.null(counts)) {
      code <- match(obs, categories)
      if (anyNA(code))
        stop("Value(s) of x not among the categories of p: ",
             paste(utils::head(unique(obs[is.na(code)]), 5L), collapse=", "), call.=FALSE)
      counts <- tabulate(code, length(categories))
    } else {
      code <- match(obs_cat, categories)
      if (anyNA(code)) stop("Table categories not among the names of p.", call.=FALSE)
      full <- numeric(length(categories)); full[code] <- counts; counts <- full
    }
    probs <- as.numeric(p)
    x <- cbind(vals=seq_along(categories), x=counts)
    pdf <- function(k) probs[k]
    support <- seq_along(categories)
    supplied <- union(setdiff(supplied, "p"), c("pdf","support"))
    type <- "discrete"; dimension <- "1D"; problem <- "gof"
  }

  # Null distribution given by name.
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

  # A continuous CDF from R passed as a function: use its quantile function.
  if (is.null(qnull)) {
    known <- .rcs_known_quantile(if (is.function(y)) y else pnull)
    if (!is.null(known)) { qnull <- known; supplied <- union(supplied, "qnull") }
  }
  # Call the engine with the arguments actually supplied.
  engine <- c("alpha","nbins","bins","minexpcount","pnull","qnull","phat",
              "pstart","pdf","pmnull","support","values","maxbins","family",
              "lambda","B","seed")
  args <- list(x=x, y=y)
  for (nm in intersect(engine, supplied)) args[nm] <- list(get(nm))
  if (!is.null(range)) args$range <- range
  bootstrap <- identical(p_method, "bootstrap")
  if (!is.null(p_method) && !bootstrap) args$p.method <- p_method
  if (bootstrap) { args$B <- NULL; args$seed <- NULL }
  args <- c(args, dots, list(type=type, dimension=dimension, problem=problem,
                             verbose=verbose))
  ans <- do.call(.rcs_chi_test_core, args)

  # Category names for probability-vector input.
  if (!is.null(categories) && !is.null(attr(ans, "cells"))) {
    cl <- attr(ans, "cells")
    tab <- attr(ans, "cell_table")
    K <- length(categories)
    lo <- pmax(1, pmin(K, cl$lower)); hi <- pmax(1, pmin(K, cl$upper))
    tab$cell <- vapply(seq_along(lo), function(j)
      paste(categories[seq(lo[j], hi[j])], collapse="+"), "")
    attr(ans, "cell_table") <- tab
    attr(ans, "categories") <- categories
  }
  # Name the fitted parameters of a null given by name.
  if (!is.null(nn) && length(nn$est)) {
    pr <- attr(ans, "parameters")
    nm1 <- function(v) if (length(v) == length(nn$est)) stats::setNames(as.numeric(v), nn$est) else v
    if (is.list(pr)) pr <- lapply(pr, nm1) else if (length(pr)) pr <- nm1(pr)
    attr(ans, "parameters") <- pr
    if (!is.null(attr(ans, "estimate"))) attr(ans, "estimate") <- nm1(attr(ans, "estimate"))
  }
  ans <- .rcs_select_partition(ans, partition)
  if (bootstrap) {
    dsp <- attr(ans, "chi_dispatch")
    if (!identical(dsp$problem, "gof"))
      stop("p_method = \"bootstrap\" is for goodness-of-fit tests; use ",
           "\"permutation\" for two-sample tests.", call.=FALSE)
    test_args <- args
    test_args$type <- dsp$type; test_args$dimension <- dsp$dimension
    test_args$problem <- "gof"; test_args$verbose <- FALSE
    run_test <- function(xs) { a <- test_args; a$x <- xs; do.call(.rcs_chi_test_core, a) }
    sampler <- .rcs_null_sampler(rnull=rnull,
      named=if (!is.null(nn)) list(base=nn$base, fixed=nn$fixed, est=nn$est),
      qnull=qnull, pnull=if (is.function(args$pnull)) args$pnull else args$y,
      pdf=args$pdf, pmnull=args$pmnull,
      support=args$support, x=x, type=dsp$type, dimension=dsp$dimension,
      Range=if (is.numeric(range) && length(range)==2L) range else c(-Inf, Inf))
    ans <- .rcs_gof_bootstrap(ans, run_test, sampler, .rcs_generated_size(x),
                              B=if (is.null(B)) 999L else B, seed=seed,
                              cores=cores, alpha=alpha, verbose=verbose)
  } else if (!is.null(rnull)) {
    warning("rnull is used only with p_method = \"bootstrap\".", call.=FALSE)
  }
  attr(ans, "data.name") <- data.name
  attr(ans, "family") <- if (missing(family) && !is.null(lambda)) "custom" else family
  label <- .rcs_family_label(attr(ans, "family"), lambda)
  label <- paste0(toupper(substring(label, 1L, 1L)), substring(label, 2L))
  attr(ans, "method") <- paste0(label, " ",
    if (attr(ans, "chi_dispatch")$problem=="gof") "goodness-of-fit" else "two-sample",
    " test (", attr(ans, "chi_dispatch")$type, ", ",
    attr(ans, "chi_dispatch")$dimension, ")")
  ans
}

# Line describing how the p-values were obtained (empty for asymptotic).
.rcs_pvalue_note <- function(x) {
  B <- attr(x, "B")
  switch(as.character(attr(x, "p.method"))[1L],
    permutation=paste0("p-values from ", B, " label permutations.\n"),
    bootstrap=paste0("p-values from ", B, " parametric bootstrap samples",
                     if (length(unlist(attr(x, "parameters")))) " from the fitted null" else
                       " from the null", ".\n"),
    "")
}

#' @exportS3Method print RChiSquare_test
print.RChiSquare_test <- function(x, digits=4, ...) {
  d <- attr(x, "chi_dispatch")
  method <- attr(x, "method")
  if (is.null(method)) method <- paste("Chi-square",
    if (identical(d$problem, "gof")) "goodness-of-fit" else "two-sample", "test")
  cat("\n\t", method, "\n\n", sep="")
  if (!is.null(attr(x, "data.name"))) cat("data:  ", attr(x, "data.name"), "\n", sep="")
  tab <- unclass(x)
  if (is.null(dim(tab))) tab <- matrix(tab, nrow=1L, dimnames=list("", names(tab)))
  shown <- data.frame(
    statistic=.rcs_fmt4(tab[, "statistic"]),
    df=format(tab[, "df"]),
    p.value=format.pval(tab[, "p.value"], digits=digits),
    cells=format(tab[, "K"]),
    row.names=rownames(tab), check.names=FALSE)
  print(shown, right=TRUE)
  cat(.rcs_pvalue_note(x))
  if (nrow(tab) == 2L && all(c("ES","EP") %in% rownames(tab)))
    cat("ES = equal-space, EP = equal-probability partition; choose one in advance.\n")
  .rcs_print_parameters(attr(x, "parameters"))
  invisible(x)
}

#' Convert a chi-square test result to a standard htest object
#'
#' @param object A result of [chi_test()].
#' @param partition For continuous data, `"EP"` or `"ES"`.
#' @return An object of class `htest`, as returned by [stats::chisq.test()],
#'   for use with code that expects standard test results.
#' @examples
#' set.seed(1)
#' as_htest(chi_test(rnorm(100), "pnorm"), "EP")
#' @export
as_htest <- function(object, partition=c("EP","ES")) {
  if (!inherits(object, "RChiSquare_test")) stop("object must be a result of chi_test().")
  tab <- unclass(object)
  if (is.matrix(tab) && nrow(tab) > 1L) {
    partition <- match.arg(partition)
    row <- tab[partition, ]
  } else {
    row <- if (is.matrix(tab)) tab[1L, ] else tab
    partition <- NULL
  }
  family <- attr(object, "family"); if (is.null(family)) family <- "pearson"
  ans <- list(statistic=stats::setNames(unname(row["statistic"]), .rcs_statistic_name(family)),
              parameter=c(df=unname(row["df"])),
              p.value=unname(row["p.value"]),
              method=paste0(attr(object, "method"),
                            if (!is.null(partition)) paste0(", ", partition, " partition") else "",
                            switch(as.character(attr(object, "p.method"))[1L],
                                   permutation=", permutation p-value",
                                   bootstrap=", parametric bootstrap p-value", "")),
              data.name=attr(object, "data.name"))
  class(ans) <- "htest"
  ans
}
