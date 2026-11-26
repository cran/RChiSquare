# Report which dispatch argument has an invalid choice.
.rcs_match_choice <- function(value, choices, arg) {
  tryCatch(match.arg(value, choices), error=function(e)
    stop(sprintf("Invalid '%s': %s", arg, conditionMessage(e)), call.=FALSE))
}

# Recognize labelled discrete frequency matrices in one, two or three dimensions.
.rcs_frequency_dimension <- function(x) {
  if (!(is.matrix(x) || is.data.frame(x))) return(NULL)
  labels <- list(c("vals", "x"), c("vals_x", "vals_y", "counts"),
                 c("vals_x", "vals_y", "vals_z", "counts"))
  d <- match(TRUE, vapply(labels, function(z) identical(colnames(x), z), logical(1)))
  if (is.na(d)) return(NULL)
  z <- suppressWarnings(as.matrix(x))
  if (!is.numeric(z) || any(!is.finite(z))) return(NULL)
  counts <- z[, ncol(z)]
  if (any(counts < 0 | counts != floor(counts))) return(NULL)
  d
}

.rcs_frequency_as_aggregated <- function(x) {
  d <- .rcs_frequency_dimension(x)
  if (is.null(d) || d == 1L) return(x)
  z <- as.matrix(x)
  list(vals=z[, seq_len(d), drop=FALSE], counts=as.numeric(z[, d+1L]))
}

# Sample size of one generated GOF dataset, for every supported data format:
# raw vectors, n-by-d matrices/data frames, coordinate lists, 1D value/count
# tables (vals, x), tables, and labelled 2D/3D frequency matrices.
.rcs_generated_size <- function(z) {
  if ((is.matrix(z) || is.data.frame(z)) && ncol(z)==2L &&
      identical(colnames(z),c("vals","x")))
    return(.rcs_disc_input(z)$n)
  fd <- .rcs_frequency_dimension(z)
  if (!is.null(fd) && fd>1L) return(sum(z[, ncol(z)]))
  if (inherits(z,"table") && length(dim(z))<=1L) return(sum(z))
  if (is.matrix(z) || is.data.frame(z)) return(nrow(z))
  if (is.list(z) && !is.null(z$vals) && !is.null(z$counts))
    return(sum(z$counts))
  if (is.list(z) && !is.null(z$x) && length(z)==1L) return(.rcs_generated_size(z$x))
  if (is.list(z) && length(z)>1L && all(vapply(z,is.numeric,logical(1))) &&
      length(unique(lengths(z)))==1L) return(length(z[[1L]]))
  length(z)
}

# Equivalent argument names used by different routines: the discrete 1D
# routines call a PMF pdf/alt_pdf, the multidimensional ones pmnull/pmalt.
.rcs_arg_aliases <- c(pmnull="pdf", pdf="pmnull", pmalt="alt_pdf", alt_pdf="pmalt")

# Rename supplied arguments that the routine knows under an alias.
.rcs_apply_aliases <- function(args, allowed) {
  for (nm in names(.rcs_arg_aliases)) {
    to <- .rcs_arg_aliases[[nm]]
    if (!is.null(args[[nm]]) && !nm %in% allowed && to %in% allowed &&
        is.null(args[[to]])) {
      args[to] <- list(args[[nm]])
      args[[nm]] <- NULL
    }
  }
  args
}

# Null-model parameters. A parameterized null CDF/PMF (one with required
# arguments after the first) needs phat or pstart. Routines without a pstart
# argument receive pstart as a constant phat; the final estimate is then the
# minimum-divergence fit started from pstart.
.rcs_null_parameters <- function(nulls, phat, pstart, allowed) {
  nulls <- nulls[!is.na(names(nulls))]
  if (is.null(phat) && is.null(pstart)) {
    for (nm in names(nulls)) {
      f <- nulls[[nm]]
      if (!is.function(f)) next
      fm <- formals(f)
      args <- setdiff(names(fm), "...")
      required <- args[vapply(fm[args], function(a) identical(a, quote(expr=)), logical(1))]
      required <- setdiff(required, args[1L])
      if (length(required))
        stop("The null distribution '", nm, "' has parameter argument(s) ",
             paste(required, collapse=", "), " without default values. ",
             "Supply phat (a function estimating the parameters from the data) ",
             "or pstart (starting values), or give the argument(s) default ",
             "values for a fully specified null.", call.=FALSE)
    }
  }
  if (!is.null(pstart) && !"pstart" %in% allowed && "phat" %in% allowed) {
    if (is.null(phat)) phat <- local({ start <- pstart; function(x) start })
    pstart <- NULL
  }
  list(phat=phat, pstart=pstart)
}

# Automatic dispatch for chi-square tests and power calculations.
# Explicit overrides take precedence over observation-based classification.
.rcs_master_dimension <- function(x, dimension="auto") {
  dimension <- match.arg(dimension, c("auto", "1D", "MD"))
  if (dimension != "auto") return(dimension)
  if (!is.null(.rcs_frequency_dimension(x)))
    return(if (.rcs_frequency_dimension(x)==1L) "1D" else "MD")
  if (is.data.frame(x) || is.matrix(x)) return(if (ncol(x)>1L) "MD" else "1D")
  if (is.list(x) && !is.data.frame(x) && !is.null(x$vals))
    return(if (is.matrix(x$vals) && ncol(x$vals)>1L) "MD" else "1D")
  if (is.list(x) && !is.data.frame(x) && length(x)>1L &&
      all(vapply(x, is.atomic, logical(1))) && is.null(names(x))) return("MD")
  "1D"
}

.rcs_master_type <- function(x, type="auto", verbose=TRUE) {
  type <- match.arg(type, c("auto", "continuous", "discrete"))
  if (type != "auto") return(type)
  if (!is.null(.rcs_frequency_dimension(x))) return("discrete")
  if (is.list(x) && !is.data.frame(x) && !is.null(x$vals)) x <- x$vals
  if (is.list(x) && !is.data.frame(x)) x <- do.call(cbind,x)
  if (is.data.frame(x)) {
    if (any(vapply(x, function(z) is.factor(z) || is.character(z) || is.logical(z), logical(1))))
      return("discrete")
    x <- as.matrix(x)
  }
  if (is.factor(x) || is.character(x) || is.logical(x)) return("discrete")
  if (!is.numeric(x)) stop("Cannot infer continuous/discrete from this input; specify type explicitly.")
  z <- if (is.matrix(x)) lapply(seq_len(ncol(x)), function(j) x[,j]) else list(x)
  ratio <- vapply(z, function(v) {
    v <- v[!is.na(v)]
    if (!length(v)) return(NA_real_)
    length(unique(v))/length(v)
  }, numeric(1))
  if (anyNA(ratio)) stop("Cannot classify an empty/all-missing variable.")
  # Per-coordinate ratios prevent a high-dimensional discrete sample from
  # looking continuous just because almost every complete row is distinct.
  if (all(ratio<=0.10)) return("discrete")
  if (all(ratio>=0.90)) return("continuous")
  # Mixed or intermediate uniqueness: choose the majority evidence, but make
  # the uncertainty visible and explain the explicit override.
  choice <- if (median(ratio)<0.5) "discrete" else "continuous"
  if (isTRUE(verbose)) message("Ambiguous continuous/discrete classification (unique-value ratios: ",
      paste(format(round(ratio,3),trim=TRUE),collapse=", "),
      "). Assuming ",choice,". Override with type=\"continuous\" or type=\"discrete\".")
  choice
}

.rcs_master_routine <- function(prefix, problem, type, dimension) {
  name <- paste(prefix, if (type=="continuous") "cont" else "disc", dimension,
                problem, sep="_")
  get(name, mode="function", envir=asNamespace("RChiSquare"))
}

# Dispatching test engine behind chi_test(); uses the internal argument names.
.rcs_chi_test_core <- function(x, y=NULL, ..., type=c("auto","continuous","discrete"),
                     dimension=c("auto","1D","MD"),
                     problem=c("auto","gof","2sample"),
                     alpha=.05, nbins=NULL, bins=NULL, minexpcount=5,
                     pnull=NULL, qnull=NULL, phat=NULL, pstart=NULL,
                     pdf=NULL, pmnull=NULL, support=NULL, values=NULL,
                     Range=NULL, Ranges=NULL, maxbins=NULL,
                     family="pearson", lambda=NULL, p.method=NULL, B=NULL,
                     seed=NULL, range=NULL,
                     verbose=getOption("RChiSquare.verbose",TRUE)) {
  type <- .rcs_match_choice(type, c("auto","continuous","discrete"), "type")
  dimension <- .rcs_match_choice(dimension, c("auto","1D","MD"), "dimension")
  problem <- .rcs_match_choice(problem, c("auto","gof","2sample"), "problem")
  dots <- list(...)
  explicit <- list(alpha=alpha, nbins=nbins, minexpcount=minexpcount,
                   pnull=pnull, qnull=qnull, phat=phat, pstart=pstart,
                   pdf=pdf, pmnull=pmnull, support=support, values=values,
                   Range=Range, Ranges=Ranges, maxbins=maxbins,
                   family=family, lambda=lambda, p.method=p.method, B=B)
  supplied <- c(alpha=!missing(alpha), nbins=!missing(nbins),
                minexpcount=!missing(minexpcount), pnull=!missing(pnull),
                qnull=!missing(qnull), phat=!missing(phat),
                pstart=!missing(pstart), pdf=!missing(pdf),
                pmnull=!missing(pmnull), support=!missing(support),
                values=!missing(values), Range=!missing(Range),
                Ranges=!missing(Ranges), maxbins=!missing(maxbins),
                family=!missing(family), lambda=!missing(lambda),
                p.method=!missing(p.method), B=!missing(B))
  if (problem=="auto") {
    if (is.function(y) || is.function(pnull) || is.function(pdf) ||
        is.function(pmnull)) problem <- "gof"
    else if (!is.null(y)) problem <- "2sample"
    else stop("Supply y (second sample or null CDF), or specify a GOF null distribution.")
  }
  frequency_dimension <- .rcs_frequency_dimension(x)
  dim <- if (dimension == "auto" && !is.null(frequency_dimension))
    if (frequency_dimension==1L) "1D" else "MD"
  else .rcs_master_dimension(x, dimension)
  kind <- if (type == "auto" && !is.null(frequency_dimension)) "discrete" else
    .rcs_master_type(x, type, verbose)
  # Preserve the caller's original frequency matrix for phat.  The
  # selected MD GOF routine performs its own normalization internally.
  if (!is.null(bins) && kind!="continuous")
    stop("bins is supported only for continuous tests.")
  if (problem=="gof") {
    if (!is.null(y) && !is.function(y)) stop("For GOF, y must be a null CDF function.")
    if (is.function(y)) {
      if (!is.null(pnull)) stop("Specify the null CDF using y or pnull, not both.")
      explicit$pnull <- y
      supplied["pnull"] <- TRUE
    }
  } else {
    if (is.null(y) || is.function(y)) stop("Two-sample testing requires a second dataset y.")
    if (.rcs_master_dimension(y,"auto")!=dim)
      stop("x and y have different dimensions; specify compatible samples.")
  }
  fun <- .rcs_master_routine("test",problem,kind,dim)
  allowed <- names(formals(fun))
  # One public 'range' argument: a length-2 vector (1D, or the same limits in
  # every coordinate) or a 2-by-d matrix (MD).
  if (!is.null(range)) {
    if (!is.null(Range) || !is.null(Ranges))
      stop("Specify range only once (range, Range or Ranges).")
    if ("Range" %in% allowed) {
      explicit["Range"] <- list(range); supplied["Range"] <- TRUE
    } else if ("Ranges" %in% allowed) {
      if (is.null(dim(range)) && length(range)==2L) {
        d <- NCOL(if (is.list(x) && !is.data.frame(x) && !is.null(x$vals)) x$vals else x)
        range <- rbind(rep(range[1L],d), rep(range[2L],d))
      }
      explicit["Ranges"] <- list(range); supplied["Ranges"] <- TRUE
    } else stop("range is not applicable to ",kind," ",dim," ",problem," tests.")
  }
  # pdf/pmnull are the same input under the names used by 1D and MD routines.
  for (nm in intersect(names(.rcs_arg_aliases), names(supplied))) {
    to <- .rcs_arg_aliases[[nm]]
    if (supplied[nm] && !nm %in% allowed && to %in% allowed &&
        to %in% names(supplied) && !supplied[to]) {
      explicit[to] <- explicit[nm]; supplied[to] <- TRUE; supplied[nm] <- FALSE
    }
  }
  if (problem=="gof") {
    np <- .rcs_null_parameters(explicit[c("pnull","pdf","pmnull")],
                               explicit$phat, explicit$pstart, allowed)
    if (!is.null(np$phat) && is.null(explicit$phat)) {
      explicit["phat"] <- list(np$phat); supplied["phat"] <- TRUE
    }
    if (is.null(np$pstart)) supplied["pstart"] <- FALSE
  }
  for (name in names(explicit)[supplied]) {
    if (!name %in% allowed)
      stop("Argument '",name,"' is not applicable to ",kind," ",dim," ",problem," tests.")
    if (name %in% names(dots)) stop("Argument '",name,"' supplied twice.")
    dots[name] <- explicit[name]
  }
  if (!is.null(bins)) {
    if (!"bins" %in% allowed) stop("Custom bins are unavailable for this routine.")
    dots$bins <- bins
  }
  if (length(setdiff(names(dots),allowed)))
    stop("Unsupported argument(s) for this test: ",paste(setdiff(names(dots),allowed),collapse=", "))
  args <- if (problem=="gof") c(list(x=x),dots) else c(list(x=x,y=y),dots)
  if (!is.null(seed)) {
    # Seed only this test (the permutations); leave the caller's RNG intact.
    .rcs_check_seed(seed)
    restore_rng <- .rcs_save_rng()
    on.exit(restore_rng(), add=TRUE)
    set.seed(as.integer(seed))
  }
  ans <- do.call(fun,args)
  attr(ans,"chi_dispatch") <- list(problem=problem,type=kind,dimension=dim)
  if (is.data.frame(ans) || is.matrix(ans) ||
      (is.numeric(ans) && !is.null(names(ans))))
    class(ans) <- c("RChiSquare_test", class(ans))
  ans
}

# Resolve dispatch once, before a power curve creates any worker processes.
# This helper is shared by chi_power() and compare_power(chi_power, ...).
.rcs_resolve_chi_power <- function(rxy, y=NULL, dots=list(),
                                   type="auto", dimension="auto", problem="auto",
                                   verbose=getOption("RChiSquare.verbose",TRUE), bins=NULL) {
  type <- .rcs_match_choice(type, c("auto","continuous","discrete"), "type")
  dimension <- .rcs_match_choice(dimension, c("auto","1D","MD"), "dimension")
  problem <- .rcs_match_choice(problem, c("auto","gof","2sample"), "problem")
  if (!is.function(rxy)) stop("rxy must be a generator function.")
  if (problem=="auto") {
    if (is.function(y) || !is.null(dots$pnull) || !is.null(dots$pdf) ||
        !is.null(dots$pmnull)) problem <- "gof"
    else problem <- "2sample"
  }
  if (problem=="gof") {
    if (is.function(y)) {
      if (!is.null(dots$pnull)) stop("Specify pnull using y or pnull, not both.")
      dots$pnull <- y
    }
    if (is.null(dots$pnull) && is.null(dots$pdf) && is.null(dots$pmnull))
      stop("GOF power requires a null CDF (y or pnull), pdf, or pmnull.")
  } else if (!is.null(y))
    stop("For two-sample power, supply one rxy generator returning list(x=...,y=...); y is reserved for GOF null distributions.")
  if (type=="auto" || dimension=="auto") {
    xp <- if (length(dots$xparam)) dots$xparam[[1L]] else NULL
    yp <- if (length(dots$yparam)) dots$yparam[[1L]] else NULL
    n <- dots[["n", exact=TRUE]]; m <- dots[["m", exact=TRUE]]
    if (problem=="2sample") {
      probe <- if (!is.null(n) && !is.null(m))
        .rcs_call_rxy(rxy,xp,yp,n,m,with_sizes=TRUE)
      else .rcs_call_rxy(rxy,xp,yp)
      if (!is.list(probe) || is.null(probe$x) || is.null(probe$y))
        stop("Two-sample generator must return list(x=..., y=...).")
      sample <- probe$x
    } else {
      fml <- names(formals(rxy))
      supplied <- list()
      if (!is.null(n) && "n" %in% fml) supplied$n <- n
      if (!is.null(xp) && "xparam" %in% fml) supplied$xparam <- xp
      if (!is.null(yp) && "yparam" %in% fml) supplied$yparam <- yp
      probe <- tryCatch(do.call(rxy,supplied),error=function(e)
        stop("Cannot probe the GOF generator; specify type and dimension explicitly: ",conditionMessage(e)))
      sample <- if (is.list(probe) && !is.null(probe$x)) probe$x else probe
    }
    dim <- .rcs_master_dimension(sample,dimension)
    kind <- .rcs_master_type(sample,type,verbose)
  } else { dim <- dimension; kind <- type }
  if (!is.null(bins)) {
    if (kind != "continuous") stop("bins is supported only for continuous power calculations.")
    dots$bins <- bins
  }
  if (problem=="gof") {
    dots$ralt <- rxy
  } else dots$rxy <- rxy
  dots$verbose <- verbose
  fun <- .rcs_master_routine("power",problem,kind,dim)
  dots <- .rcs_apply_aliases(dots, names(formals(fun)))
  if (!is.null(dots$range)) {
    allowed <- names(formals(fun))
    if (!is.null(dots$Range) || !is.null(dots$Ranges))
      stop("Specify range only once (range, Range or Ranges).")
    if ("Range" %in% allowed) dots$Range <- dots$range
    else if ("Ranges" %in% allowed) dots$Ranges <- dots$range
    else stop("range is not applicable to ",kind," ",dim," ",problem," power calculations.")
    dots$range <- NULL
  }
  if (problem=="gof") {
    np <- .rcs_null_parameters(dots[c("pnull","pdf","pmnull")], dots$phat,
                               dots$pstart, names(formals(fun)))
    dots["phat"] <- list(np$phat); dots["pstart"] <- list(np$pstart)
    if (is.null(dots$phat)) dots$phat <- NULL
    if (is.null(dots$pstart)) dots$pstart <- NULL
  }
  list(fun=fun, args=dots,
       dispatch=list(problem=problem,type=kind,dimension=dim))
}

# Power engine behind chi_power(); uses the internal argument names.
.rcs_chi_power_core <- function(rxy, y=NULL, ..., type=c("auto","continuous","discrete"),
                      dimension=c("auto","1D","MD"),
                      problem=c("auto","gof","2sample"),
                      alpha=.05, nbins=NULL, bins=NULL,
                      minexpcount=5, pnull=NULL, qnull=NULL, phat=NULL,
                      pstart=NULL, pdf=NULL, pmnull=NULL, pmalt=NULL,
                      support=NULL, alt_cdf=NULL, alt_pdf=NULL,
                      Range=NULL, Ranges=NULL, maxbins=NULL,
                      family="pearson", lambda=NULL, method=NULL, B=1000,
                      xparam=NULL, yparam=NULL, par1=NULL, par2=NULL, maxProcessor=NULL,
                      parallel.threshold=30, seed=NULL,
                      verbose=getOption("RChiSquare.verbose",TRUE)) {
  dots <- list(...)
  # Backward-compatible two-sample parameter names (e.g. px/py).
  # Do not forward them as unsupported arguments to the power routine.
  if (!is.null(dots$px)) {
    if (!is.null(xparam) || !is.null(par1)) stop("Specify px or xparam/par1, not both.")
    xparam <- dots$px
    dots$px <- NULL
  }
  if (!is.null(dots$py)) {
    if (!is.null(yparam) || !is.null(par2)) stop("Specify py or yparam/par2, not both.")
    yparam <- dots$py
    dots$py <- NULL
  }
  n <- dots[["n"]]
  m <- dots[["m"]]
  if (!is.function(rxy)) stop("rxy must be a generator function.")
  if (!missing(par1) && !is.null(par1)) {
    if (!missing(xparam) && !is.null(xparam)) stop("Specify par1 or xparam, not both.")
    xparam <- par1
  }
  if (!missing(par2) && !is.null(par2)) {
    if (!missing(yparam) && !is.null(yparam)) stop("Specify par2 or yparam, not both.")
    yparam <- par2
  }
  # Scenario parameters are matched to rxy's formals by name (par1, xparam,
  # px / par2, yparam, py, or a name attached to a scalar) and otherwise by
  # position. Positional matching is ambiguous when several free formals exist.
  if (!is.null(xparam) || !is.null(yparam)) {
    free <- setdiff(names(formals(rxy)), c("...", "n", "m",
      "par1", "xparam", "px", "par2", "yparam", "py"))
    if (length(free) > 2L)
      warning("rxy has more than two free formal arguments (",
              paste(free, collapse=", "), "). Unnamed par1/par2 values are ",
              "matched by position (excluding n and m of two-sample ",
              "generators); name the formals par1/par2 to be explicit.",
              call.=FALSE)
  }
  # Analytic power is available only for Pearson's statistic. When no method
  # is requested for another family, use simulation instead of failing.
  if (missing(method) || is.null(method)) {
    fam <- if (missing(family) && !is.null(lambda)) "custom" else family
    if (.rcs_family(fam, lambda) != 1) {
      method <- "simulation"
      .rcs_info("Analytic power is available only for family='pearson'; using method='simulation'.")
    }
  }
  explicit <- list(alpha=alpha,nbins=nbins,minexpcount=minexpcount,
                   pnull=pnull,qnull=qnull,phat=phat,pstart=pstart,
                   pdf=pdf,pmnull=pmnull,pmalt=pmalt,support=support,
                   alt_cdf=alt_cdf,alt_pdf=alt_pdf,Range=Range,Ranges=Ranges,
                   maxbins=maxbins,family=family,lambda=lambda,method=method,
                   B=B,xparam=xparam,yparam=yparam,maxProcessor=maxProcessor,
                   parallel.threshold=parallel.threshold,seed=seed)
  supplied <- c(alpha=!missing(alpha),
                nbins=!missing(nbins),minexpcount=!missing(minexpcount),
                pnull=!missing(pnull),qnull=!missing(qnull),phat=!missing(phat),
                pstart=!missing(pstart),pdf=!missing(pdf),pmnull=!missing(pmnull),
                pmalt=!missing(pmalt),support=!missing(support),
                alt_cdf=!missing(alt_cdf),alt_pdf=!missing(alt_pdf),
                Range=!missing(Range),Ranges=!missing(Ranges),
                maxbins=!missing(maxbins),family=!missing(family),
                lambda=!missing(lambda),method=!is.null(method),B=!missing(B),
                xparam=(!is.null(xparam) || !is.null(par1)),
                yparam=(!is.null(yparam) || !is.null(par2)),
                maxProcessor=!missing(maxProcessor),
                parallel.threshold=!missing(parallel.threshold),seed=!missing(seed))
  for (name in names(explicit)[supplied]) {
    if (name %in% names(dots)) stop("Argument '",name,"' supplied twice.")
    dots[name] <- explicit[name]
  }
  # GOF alternatives can be evaluated over paired parameter vectors, just as
  # two-sample power curves are. Bind each scalar to the alternative functions,
  # not to the fitted null CDF or null parameter estimator.
  gof <- identical(problem[1L], "gof") ||
    (identical(problem[1L], "auto") && (is.function(y) || is.function(pnull) ||
                                        is.function(pdf) || is.function(pmnull)))
  # A generator with a default n already defines its sample size.  Reject
  # conflicting explicit sizing at the public GOF interface.
  if (gof && !is.null(n) && is.function(rxy) &&
      !isTRUE(attr(rxy, ".rcs_sample_size_generator")) &&
      "n" %in% names(formals(rxy)) &&
      !identical(formals(rxy)[["n"]], alist(n=)[[1L]]))
    stop("For a GOF generator with a default sample size, omit n and m from chi_power().")
  # A scalar call (not a power curve) is seeded here, before generator
  # probing: the probe and any first sample drawn outside the replication
  # streams consume random numbers. A scalar GOF call then uses the same
  # initial stream as the first point of a GOF power curve. Two-sample
  # curves (a parameter vector of length > 1) are seeded by the routine.
  scalar <- if (gof) !length(xparam) && !length(yparam) else
    length(xparam) <= 1L && length(yparam) <= 1L
  if (scalar && !is.null(seed)) {
    if (length(seed)!=1L || !is.numeric(seed) || !is.finite(seed) ||
        seed<0 || seed!=floor(seed) || seed>.Machine$integer.max)
      stop("seed must be a nonnegative integer.")
    oldkind <- RNGkind()
    hadseed <- exists(".Random.seed", .GlobalEnv, inherits=FALSE)
    if (hadseed) oldseed <- get(".Random.seed", .GlobalEnv)
    on.exit({
      do.call(RNGkind, as.list(oldkind))
      if (hadseed) assign(".Random.seed", oldseed, .GlobalEnv)
      else if (exists(".Random.seed", .GlobalEnv, inherits=FALSE))
        rm(".Random.seed", envir=.GlobalEnv)
    }, add=TRUE)
    RNGkind("L'Ecuyer-CMRG")
    set.seed(as.integer(seed))
  }
  if (gof && (length(xparam)>0L || length(yparam)>0L)) {
    curve_args <- dots
    curve_args$xparam <- NULL
    curve_args$yparam <- NULL
    evaluate <- function(xp, yp) {
      a <- curve_args
      if (is.null(a[["n", exact=TRUE]])) {
        # Freeze the scenario arguments before building a generator closure.
        # In particular, never reuse the sample-size argument passed by the
        # internal power routine as a scenario parameter.
        fixed_args <- .rcs_match_generator_args(rxy, xp, yp)
        scenario_targets <- attr(fixed_args, "targets")
        fixed_rxy <- rxy
        probe <- do.call(fixed_rxy, fixed_args)
        a[["n"]] <- .rcs_generated_size(probe)
        if (length(a[["n", exact=TRUE]]) != 1L || !is.finite(a[["n", exact=TRUE]]) || a[["n", exact=TRUE]] < 2L)
          stop("Cannot infer a valid sample size from rxy (at least two observations required).")
        a$rxy <- local({
          args <- fixed_args
          fun <- fixed_rxy
          expected_n <- a[["n", exact=TRUE]]
          force(args); force(fun); force(expected_n)
          function(n) {
            z <- do.call(fun, args)
            observed_n <- .rcs_generated_size(z)
            if (observed_n != expected_n)
              stop("Generator returned a sample size different from its inferred scenario size.")
            z
          }
        })
      } else {
        # Generator arguments receiving the scenario parameters (n excluded).
        target_proxy <- rxy
        formals(target_proxy) <- formals(rxy)[setdiff(names(formals(rxy)), c("n","..."))]
        scenario_targets <- attr(.rcs_match_generator_args(target_proxy, xp, yp), "targets")
        a$rxy <- local({
          fun <- rxy
          # For GOF, n is the sample-size argument, not an alternative
          # parameter slot. Match alternative parameters against the other
          # formals so function(n, df=5) maps xparam to df.
          fml <- setdiff(names(formals(fun)), c("n", "..."))
          alt_formals <- formals(fun)[fml]
          # Match against a proxy with the original non-size formals.
          proxy <- fun
          formals(proxy) <- alt_formals
          fixed <- .rcs_match_generator_args(proxy, xp, yp)
          force(fun); force(fixed)
          function(n) {
            # The internal GOF routine supplies n. Forward it to generators
            # that declare n, including function(n, df=5).
            if ("n" %in% names(formals(fun))) {
              if ("n" %in% names(fixed))
                stop("Generator parameter conflicts with explicit n.")
              return(do.call(fun, c(list(n=n), fixed)))
            }
            do.call(fun, fixed)
          }
        })
      }
      for (nm in c("alt_cdf","alt_pdf","pmalt"))
        if (is.function(a[[nm]])) a[[nm]] <- .rcs_bind_alternative(a[[nm]],xp,yp,
          targets=scenario_targets)
      a$y <- y
      a$type <- type; a$dimension <- dimension; a$problem <- problem
      # Replication-level parallelism when the curve scheduler requests it
      # (fewer alternatives than workers); otherwise sequential.
      a$maxProcessor <- getOption("RChiSquare.curve.inner.maxProcessor", 1L)
      if (is.null(a[["n", exact=TRUE]])) stop("Power scenario has no inferred sample size.")
      # Resolve the scenario directly: avoid a second public chi_power() call,
      # which can drop the inferred n while reconstructing supplied arguments.
      scenario_n <- a[["n", exact=TRUE]]
      scenario_rxy <- a$rxy
      scenario_y <- a$y
      scenario_type <- a$type
      scenario_dimension <- a$dimension
      scenario_problem <- a$problem
      a$rxy <- NULL
      a$y <- NULL
      a$type <- NULL
      a$dimension <- NULL
      a$problem <- NULL
      resolved <- .rcs_resolve_chi_power(
        scenario_rxy, scenario_y, a,
        scenario_type, scenario_dimension, scenario_problem,
        verbose=verbose, bins=bins)
      resolved$args[["n"]] <- scenario_n
      allowed <- names(formals(resolved$fun))
      bad <- setdiff(names(resolved$args), allowed)
      if (length(bad)) stop("Unsupported argument(s) for selected power routine: ",
                            paste(bad, collapse=", "))
      ans <- do.call(resolved$fun, resolved$args)
      attr(ans,"chi_dispatch") <- resolved$dispatch
      if (is.data.frame(ans)) class(ans) <- c("RChiSquare_power",class(ans))
      ans
    }
    return(.rcs_power_curve(xparam,yparam,evaluate,maxProcessor,parallel.threshold,seed))
  }
  # For GOF, infer the sample size from a generator with a default n.
  # Do not pass a missing n through to the internal power task.
  if (gof && is.null(n)) {
    generator_formals <- formals(rxy)
    if ("n" %in% names(generator_formals) &&
        identical(generator_formals[["n"]], alist(n=)[[1L]])) {
      stop("Cannot infer n: the GOF generator must have a default sample size or n must be supplied.")
    }
    probe <- rxy()
    inferred_n <- .rcs_generated_size(probe)
    if (length(inferred_n)!=1L || !is.finite(inferred_n) || inferred_n<2L)
      stop("Cannot infer a valid sample size from the GOF generator.")
    dots$n <- inferred_n
    original_generator <- rxy
    expected_size <- inferred_n
    rxy <- local({
      fun <- original_generator
      expected <- expected_size
      function(n) {
        z <- fun()
        observed <- .rcs_generated_size(z)
        if (observed != expected)
          stop("Generator returned a different sample size from the inferred n.")
        z
      }
    })
  }
  # Infer two-sample sizes from the generated data when not supplied.
  # A single probe supports both raw samples and frequency tables.
  if (!gof && (is.null(n) || is.null(m))) {
    xp <- if (length(xparam)) xparam[[1L]] else NULL
    yp <- if (length(yparam)) yparam[[1L]] else NULL
    fml <- formals(rxy)
    required <- function(a) a %in% names(fml) && identical(fml[[a]], alist(x=)[[1L]])
    if ((is.null(n) && required("n")) || (is.null(m) && required("m"))) {
      stop("Cannot infer n and m from a generator requiring n and m; supply sample sizes explicitly.")
    }
    probe <- .rcs_call_rxy(rxy, xp, yp)
    if (is.list(probe) && all(c("x", "y", "vals") %in% names(probe))) {
      inferred <- c(sum(probe$x), sum(probe$y))
    } else if ((is.matrix(probe) || is.data.frame(probe)) && ncol(probe)==3L) {
      inferred <- c(sum(probe[, 2L]), sum(probe[, 3L]))
    } else if (is.list(probe) && all(c("x", "y") %in% names(probe))) {
      inferred <- c(if (is.list(probe$x)) length(probe$x[[1L]]) else NROW(probe$x),
                    if (is.list(probe$y)) length(probe$y[[1L]]) else NROW(probe$y))
    } else {
      stop("Cannot infer n and m: rxy must return list(x,y), list(x,y,vals), or a three-column frequency table.")
    }
    if (length(inferred)!=2L || any(!is.finite(inferred)) || any(inferred<2L))
      stop("Cannot infer valid sample sizes from rxy.")
    if (is.null(n)) dots$n <- inferred[1L]
    if (is.null(m)) dots$m <- inferred[2L]
  }
  # Preserve explicitly supplied sample sizes through dispatch.
  if (!is.null(n)) dots$n <- n
  if (!is.null(m)) dots$m <- m
  resolved <- .rcs_resolve_chi_power(rxy,y,dots,type,dimension,problem,
                                     bins=bins,verbose=verbose)
  allowed <- names(formals(resolved$fun))
  bad <- setdiff(names(resolved$args),allowed)
  if (length(bad)) stop("Unsupported argument(s) for selected power routine: ",
                        paste(bad,collapse=", "))
  ans <- do.call(resolved$fun,resolved$args)
  attr(ans,"chi_dispatch") <- resolved$dispatch
  if (is.data.frame(ans)) class(ans) <- c("RChiSquare_power",class(ans))
  ans
}
