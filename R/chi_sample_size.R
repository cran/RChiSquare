#' Find a sample size attaining a target chi-square test power
#'
#' Searches on a two-significant-digit sample-size grid. Analytic power
#' supplies the initial estimate; method="simulation" then searches outward
#' from that estimate using simulated power (from `n_min` when no analytic
#' estimate is available, e.g. for non-Pearson families). Missing alternative
#' CDFs are estimated from the alternative generator by the analytic GOF
#' power routines. Simulation noise can violate monotonicity; increase B to
#' verify a design.
#'
#' @param rxy Alternative generator. It must take the sample size as an
#'   argument named `n` (for two-sample tests, `n` and `m`, returning
#'   `list(x=..., y=...)`), or as its first argument(s) without default values.
#' @param y Null CDF for GOF (a function or a name such as `"pnorm"`), or
#'   `NULL` for two-sample power.
#' @param power Desired power, strictly between zero and one (formerly
#'   `target_power`, which is still accepted).
#' @param n_min,n_max Lower and upper bounds on the first sample size.
#' @param ratio Two-sample allocation ratio `m/n` (ignored for GOF).
#' @param method `"analytic"` returns the analytic estimate; `"simulation"`
#'   refines the analytic estimate using simulation.
#' @param B Number of simulation replications; ignored by analytic power.
#' @param partition For continuous-data power, select `"ES"` or `"EP"`.
#'   Defaults to `"EP"` when continuous power returns both ES and EP.
#'   Specify `"ES"` to use equal-size bins instead. (Formerly `bin_type`,
#'   which is still accepted.)
#' @param seed Seed forwarded to power routines and held constant across
#'   candidate sizes (common random numbers keep the search monotone). If
#'   `NULL` (default), one seed is drawn from the current RNG stream, so the
#'   search is reproducible after `set.seed()`.
#' @param verbose Show evaluation progress.
#' @param ... Other arguments passed to [chi_power()], such as `pnull`,
#'   `nbins`, `alpha`, `type`, `dimension`, and `problem`. Supply a single
#'   bin configuration when determining sample size.
#' @return An object of class `chi_sample_size`: a list with `n`, `m`,
#'   `power` (attained), `target_power`, `reached`,
#'   `evaluations` (a data frame), and the requested design settings.
#' @examples
#' # Analytic search; a known alternative CDF makes it fast.
#' chi_sample_size(function(n) rnorm(n, mean=0.5), "pnorm",
#'   alt_cdf=function(z) pnorm(z, mean=0.5), power=0.8,
#'   method="analytic", nbins=5, partition="EP", seed=206)
#'
#' # Simulation refines the analytic estimate. B=5 only keeps the example
#' # fast; use B=1000 or more in practice.
#' chi_sample_size(function(n) rnorm(n, mean=0.5), "pnorm",
#'   alt_cdf=function(z) pnorm(z, mean=0.5), power=0.8,
#'   method="simulation", B=5, partition="EP", nbins=5,
#'   cores=1, seed=206)
#' @export
chi_sample_size <- function(rxy, y=NULL, power=0.8,
                            n_min=20L, n_max=100000L, ratio=1,
                            method=c("simulation","analytic"), B=1000L,
                            partition=NULL, seed=NULL, verbose=FALSE, ...) {
  method <- match.arg(method)
  dots <- list(...)
  # Former argument names.
  if (!is.null(dots$target_power)) {
    if (!missing(power)) stop("Specify 'power' only once (target_power is its former name).")
    power <- dots$target_power
  }
  if (!is.null(dots$bin_type)) {
    if (!is.null(partition)) stop("Specify 'partition' only once (bin_type is its former name).")
    partition <- dots$bin_type
  }
  dots$target_power <- NULL; dots$bin_type <- NULL
  target_power <- power
  bin_type <- partition
  if (!is.function(rxy)) stop("'rxy' must be a generator function.")
  if (!is.numeric(target_power) || length(target_power)!=1L ||
      !is.finite(target_power) || target_power<=0 || target_power>=1)
    stop("'power' must lie strictly between 0 and 1.")
  if (any(!is.finite(c(n_min,n_max))) || n_min<2 || n_max<n_min ||
      n_min!=floor(n_min) || n_max!=floor(n_max))
    stop("'n_min' and 'n_max' must be integers, 2 <= n_min <= n_max.")
  if (!is.numeric(ratio) || length(ratio)!=1L || !is.finite(ratio) || ratio<=0)
    stop("'ratio' must be a positive finite number.")
  if (method=="simulation" &&
      (!is.numeric(B) || length(B)!=1L || !is.finite(B) || B<1 || B!=floor(B)))
    stop("'B' must be a positive integer for simulation.")
  if (!is.null(bin_type)) bin_type <- match.arg(bin_type,c("ES","EP"))
  # One seed for the whole search: every candidate size uses the same random
  # numbers. Without a seed it is drawn from the caller's RNG stream.
  seed <- .rcs_resolve_seed(seed)
  forbidden <- intersect(names(dots),c("rxy","y","n","m","method","B","seed","verbose"))
  if (length(forbidden)) stop("Do not supply these arguments through ...: ",paste(forbidden,collapse=", "))
  problem <- if ("problem" %in% names(dots) && dots$problem!="auto")
    dots$problem else if (is.function(y) || is.character(y) || !is.null(dots$pnull) ||
                          !is.null(dots$pdf) || !is.null(dots$pmnull)) "gof" else "2sample"
  if (!problem %in% c("gof","2sample")) stop("'problem' must be 'gof' or '2sample'.")
  if (problem=="gof" && !is.function(y) && !is.character(y) && is.null(dots$pnull) &&
      is.null(dots$pdf) && is.null(dots$pmnull))
    stop("GOF requires a null CDF through y or pnull, pdf, or pmnull.")
  # The search changes the sample size, so rxy must receive it: through
  # arguments named n (and m), or through its first argument(s) when these
  # have no default values. Never pass a size to an argument such as p=0.1.
  size_args <- .rcs_size_arguments(rxy, if (problem=="gof") 1L else 2L)
  if (is.null(size_args)) {
    if (problem=="gof")
      stop("chi_sample_size() varies the sample size, so 'rxy' must take it as an ",
           "argument: name it n, e.g. function(n) rnorm(n, 0.1), or make it the ",
           "first argument without a default value.", call.=FALSE)
    stop("chi_sample_size() varies the sample sizes, so 'rxy' must take them as ",
         "arguments: name them n and m, e.g. function(n, m) list(x=rnorm(n), ",
         "y=rnorm(m, 0.3)), or make them the first two arguments without ",
         "default values.", call.=FALSE)
  }
  # Candidate sizes are encoded in a zero-argument generator. This avoids
  # passing n/m through chi_power() and works with default and required sizes.
  original_rxy <- rxy
  cache <- new.env(parent=emptyenv())
  evaluations <- list()
  evaluate <- function(n, stage) {
    key <- paste(stage,n,sep=":")
    if (exists(key,envir=cache,inherits=FALSE)) return(get(key,envir=cache))
    m <- if (problem=="2sample") max(2L,as.integer(ceiling(n*ratio))) else NA_integer_
    if (problem=="gof") {
      generator <- local({
        fun <- original_rxy; size <- as.integer(n); arg <- size_args
        force(fun); force(size); force(arg)
        function() {
          z <- do.call(fun, stats::setNames(list(size), arg))
          got <- .rcs_generated_size(z)
          if (!isTRUE(all.equal(as.numeric(got), as.numeric(size))))
            stop("rxy returned ", got, " observations when asked for n=", size,
                 "; it must generate exactly n observations.", call.=FALSE)
          z
        }
      })
    } else {
      generator <- local({
        fun <- original_rxy; size1 <- as.integer(n); size2 <- m; arg <- size_args
        force(fun); force(size1); force(size2); force(arg)
        function() do.call(fun, stats::setNames(list(size1,size2), arg))
      })
    }
    args <- c(list(rxy=generator,y=y,method=stage,
                   B=if (stage=="simulation") as.integer(B) else 1000L,
                   seed=seed,verbose=FALSE), dots)
    # Analytic reference draws must be reproducible across independent calls.
    # Preserve the caller's RNG state, and use the same seed for each candidate.
    run_power <- function() tryCatch(do.call(chi_power, args), error=function(e) {
      msg <- conditionMessage(e)
      if (grepl("Nonpositive degrees of freedom|non.positive degrees of freedom", msg, ignore.case=TRUE))
        return(structure(list(message=msg), class="rcs_inadmissible_size"))
      stop(e)
    })
    if (stage == "analytic" && !is.null(seed)) {
      fit <- local({
        had_seed <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
        if (had_seed) old_seed <- get(".Random.seed", envir=.GlobalEnv)
        on.exit({
          if (had_seed) assign(".Random.seed", old_seed, envir=.GlobalEnv)
          else if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE))
            rm(".Random.seed", envir=.GlobalEnv)
        }, add=TRUE)
        set.seed(seed)
        run_power()
      })
    } else {
      fit <- run_power()
    }
    if (inherits(fit,"rcs_inadmissible_size")) {
      entry <- data.frame(n=as.integer(n),m=m,power=NA_real_,stage=stage)
      evaluations[[length(evaluations)+1L]] <<- entry
      assign(key,-Inf,envir=cache)
      if (isTRUE(verbose)) message(stage,": n=",n,": inadmissible (",fit$message,")")
      return(-Inf)
    }
    if (is.data.frame(fit)) {
      selected <- fit
      # A single nbins value can produce both ES and EP results. Use EP by
      # default, so callers need not specify bin_type for ordinary GOF cases.
      effective_bin_type <- bin_type
      if (is.null(effective_bin_type) && "bins" %in% names(fit) &&
          nrow(fit) == 2L && setequal(as.character(fit$bins), c("ES", "EP")))
        effective_bin_type <- "EP"
      if (!is.null(effective_bin_type)) {
        if (!"bins" %in% names(fit))
          stop("The selected power routine does not return ES/EP partitions; omit 'partition'.")
        selected <- fit[as.character(fit$bins)==effective_bin_type,,drop=FALSE]
      }
      powers <- selected$power
    } else if (is.matrix(fit) && is.numeric(fit)) {
      selected <- fit
      effective_bin_type <- bin_type
      if (is.null(effective_bin_type) && ncol(fit) == 2L &&
          !is.null(colnames(fit)) &&
          setequal(sub("_.*$", "", colnames(fit)), c("ES", "EP")))
        effective_bin_type <- "EP"
      if (!is.null(effective_bin_type)) {
        matching <- grep(paste0("^",effective_bin_type,"(?:_|$)"),
                         colnames(fit), perl=TRUE)
        if (!length(matching)) stop("Cannot find the requested partition in the power matrix.")
        selected <- fit[,matching,drop=FALSE]
      }
      powers <- as.numeric(selected)
    } else stop("Unexpected output from chi_power(); expected a data frame or numeric matrix.")
    if (!length(powers) || any(!is.finite(powers)) || any(powers<0 | powers>1))
      stop("Power is not finite and between 0 and 1 at n=",n," (",stage,").")
    if (length(powers)!=1L)
      stop("Power output has ",length(powers)," values at n=",n,
           "; specify a single nbins configuration (for example nbins=7, ",
           "or one grid in two or three dimensions) ",
           "and, if relevant, partition='ES' or 'EP'.")
    p <- as.numeric(powers)
    entry <- data.frame(n=as.integer(n),m=m,power=p,stage=stage)
    evaluations[[length(evaluations)+1L]] <<- entry
    assign(key,p,envir=cache)
    if (isTRUE(verbose)) message(stage,": n=",n,
      if (!is.na(m)) paste0(", m=",m) else "",
      ": power=",format(round(p,4),nsmall=4))
    p
  }
  # All candidates have at most two significant decimal digits. For example,
  # 2209 is represented by 2200, not by a misleading four-digit estimate.
  step_at <- function(n) 10^max(0L,floor(log10(max(1,n)))-1L)
  round_grid <- function(n) as.integer(round(n/step_at(n))*step_at(n))
  grid <- integer()
  cursor <- as.integer(n_min)
  while (cursor <= n_max) {
    if (cursor == n_min || cursor == n_max || cursor == round_grid(cursor))
      grid <- c(grid,cursor)
    next_cursor <- as.integer((floor(cursor/step_at(cursor))+1)*step_at(cursor))
    if (next_cursor<=cursor) next_cursor <- cursor+1L
    if (next_cursor>n_max && cursor<n_max) next_cursor <- as.integer(n_max)
    if (next_cursor==cursor) break
    cursor <- next_cursor
  }
  grid <- sort(unique(c(grid,as.integer(n_max))))
  # Search a monotone approximation on the precision grid. Use analytic power
  # first even when the final requested method is simulation.
  # Smallest grid size with power >= target, assuming monotone power.
  # The search brackets outward from `guess` (an analytic estimate on the
  # grid, or n_min) by doubling steps, then bisects.
  find_size <- function(stage, guess=NA_integer_) {
    L <- length(grid)
    ok <- function(i) evaluate(grid[i],stage) >= target_power
    g <- if (is.na(guess)) 1L else {
      i <- match(as.integer(guess), grid)
      if (is.na(i)) 1L else i
    }
    if (ok(g)) {
      if (g==1L) return(grid[1L])
      hi <- g; step <- 1L
      repeat {
        lo <- hi-step
        if (lo<1L) { lo <- 0L; break }
        if (!ok(lo)) break
        hi <- lo; step <- 2L*step
      }
    } else {
      lo <- g; step <- 1L
      repeat {
        hi <- lo+step
        if (hi>=L) {
          hi <- L
          if (hi==lo || !ok(hi)) return(NA_integer_)
          break
        }
        if (ok(hi)) break
        lo <- hi; step <- 2L*step
      }
    }
    # Invariant: ok(hi), and lo==0 or !ok(lo).
    while (hi-lo>1L) {
      mid <- (hi+lo)%/%2L
      if (ok(mid)) hi <- mid else lo <- mid
    }
    grid[hi]
  }
  # Analytic power is an approximation used to locate the search; for a
  # simulation search an unavailable analytic method (e.g. a non-Pearson
  # family) is not fatal.
  analytic_error <- NULL
  analytic_n <- if (method=="analytic") find_size("analytic") else
    tryCatch(find_size("analytic"), error=function(e) {
      analytic_error <<- conditionMessage(e)
      NA_integer_
    })
  analytic_entries <- Filter(function(z) identical(z$stage,"analytic"), evaluations)
  if (is.null(analytic_error) && length(analytic_entries) &&
      all(vapply(analytic_entries, function(z) is.na(z$power), logical(1))))
    stop("No admissible sample size in [",n_min,", ",n_max,
         "]: all evaluated candidates had nonpositive degrees of freedom. ",
         "Increase n_min/n_max or adjust the binning and fitted parameters.")
  if (!is.null(analytic_error) && isTRUE(verbose))
    message("Analytic estimate unavailable (", analytic_error,
            "); simulation search starts at n_min.")
  if (method=="analytic") {
    answer <- analytic_n
  } else {
    answer <- find_size("simulation", analytic_n)
  }
  history <- do.call(rbind,evaluations)
  history <- history[order(history$stage,history$n),,drop=FALSE]
  rownames(history) <- NULL
  reached <- !is.na(answer)
  structure(list(n=answer,
                 m=if (reached && problem=="2sample") max(2L,as.integer(ceiling(answer*ratio))) else NA_integer_,
                 power=if (reached) evaluate(answer,method) else NA_real_,
                 analytic_n=analytic_n,
                 target_power=target_power,reached=reached,
                 evaluations=history,method=method,B=if (method=="simulation") as.integer(B) else NA_integer_,
                 bin_type=bin_type,ratio=if (problem=="2sample") ratio else NULL),
            class="chi_sample_size")
}

#' @exportS3Method print chi_sample_size
print.chi_sample_size <- function(x, ...) {
  cat("\n     Chi-square sample size calculation\n\n")
  rows <- list(n=if (x$reached) x$n else "not reached within [n_min, n_max]")
  if (x$reached && !is.na(x$m)) rows$m <- x$m
  rows$power <- if (x$reached) format(x$power, digits=4) else NA
  rows$target <- format(x$target_power, digits=4)
  rows$method <- if (identical(x$method, "simulation"))
    paste0("simulation (B = ", x$B, ")") else x$method
  if (!is.null(x$bin_type)) rows$partition <- x$bin_type
  w <- max(nchar(names(rows)))
  for (nm in names(rows))
    cat(formatC(nm, width=w + 5L), " = ", format(rows[[nm]]), "\n", sep="")
  cat("\n")
  invisible(x)
}


#' Detailed summary of a chi-square sample-size search
#'
#' @param object Result from chi_sample_size().
#' @param ... Unused.
#' @return Invisibly returns object.
#' @export
summary.chi_sample_size <- function(object, ...) {
  fmt <- function(x) if (length(x) == 0L || is.na(x)) "not reached" else format(x, trim = TRUE)
  ev <- object$evaluations
  cat("Chi-square sample-size analysis\n")
  cat("Target power: ", format(object$target_power, digits = 4), "\n", sep = "")
  if (!is.null(object$bin_type)) cat("Bin type: ", object$bin_type, "\n", sep = "")
  cat("Method: ", object$method, "\n\n", sep = "")
  stages <- if (identical(object$method, "simulation")) c("analytic", "simulation") else "analytic"
  results <- lapply(stages, function(stage) {
    stage_ev <- if (is.data.frame(ev) && all(c("stage", "n", "power") %in% names(ev)))
      ev[!is.na(ev$stage) & ev$stage == stage, , drop = FALSE]
    else data.frame(n = numeric(), power = numeric())
    n <- if (stage == "analytic") object$analytic_n else object$n
    if (is.null(n) || !length(n) || is.na(n)) n <- NA_integer_
    power <- NA_real_
    if (stage == "simulation" && isTRUE(object$reached)) power <- object$power
    if (stage == "analytic" && !is.na(n) && nrow(stage_ev)) {
      hit <- which(!is.na(stage_ev$n) & stage_ev$n == n & is.finite(stage_ev$power))
      if (length(hit)) power <- stage_ev$power[tail(hit, 1L)]
    }
    data.frame(stage = stage, n = as.integer(n),
               power = as.numeric(power), evaluations = nrow(stage_ev))
  })
  tab <- do.call(rbind, results)
  tab$n <- vapply(tab$n, fmt, character(1))
  tab$power <- ifelse(is.na(tab$power), "NA", sprintf("%.4f", tab$power))
  names(tab) <- c("Stage", "Sample size (n)", "Estimated power", "Evaluations")
  print(tab, row.names = FALSE, right = FALSE)
  if (identical(object$method, "simulation") && !is.null(object$B))
    cat("\nSimulation replications (B): ", fmt(object$B), "\n", sep = "")
  if (isTRUE(object$reached)) {
    if (!is.null(object$m) && length(object$m) && !is.na(object$m))
      cat("Final second-sample size (m): ", fmt(object$m), "\n", sep = "")
  } else cat("\nTarget power not reached in the search range.\n")
  invisible(object)
}

# Formals receiving the sample size(s) of a generator: n (and m) by name, or
# otherwise the first k formals when they have no default values. NULL if
# neither applies.
.rcs_size_arguments <- function(fun, k) {
  fm <- formals(fun)
  nm <- setdiff(names(fm), "...")
  want <- c("n","m")[seq_len(k)]
  if (all(want %in% nm)) return(want)
  if (length(nm) < k) return(NULL)
  first <- nm[seq_len(k)]
  required <- vapply(fm[first], function(a) identical(a, quote(expr=)), logical(1))
  if (all(required)) first else NULL
}
