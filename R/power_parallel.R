# Silence informational messages while preserving warnings and errors.
.rcs_set_verbosity <- function(verbose) {
  if (length(verbose)!=1L || is.na(verbose) || !is.logical(verbose))
    stop("verbose must be TRUE or FALSE.")
  old <- options(RChiSquare.verbose=verbose)
  eval.parent(substitute(on.exit(options(OLD), add=TRUE), list(OLD=old)))
  invisible(verbose)
}

.rcs_info <- function(...) {
  if (isTRUE(getOption("RChiSquare.verbose", TRUE)) &&
      !isTRUE(getOption("RChiSquare.suppress.parallel.message", FALSE)))
    message(...)
  invisible(NULL)
}

# Report pilot estimates as ordinary R conditions from the main process.
# With an R Markdown chunk option message=NA, knitr forwards these messages
# to the live Knit/Render progress output instead of the finished document.
.rcs_console_estimate <- function(...) {
  .rcs_info(...)
}

# Initialize PSOCK workers for both installed and pkgload::load_all() sessions.
.rcs_initialize_workers <- function(cl) {
  pkg <- "RChiSquare"
  path <- tryCatch(getNamespaceInfo(pkg, "path"), error=function(e) NULL)
  ok <- parallel::clusterCall(cl, function(pkg, path) {
    if (requireNamespace(pkg, quietly=TRUE)) return(TRUE)
    if (!is.null(path) && file.exists(file.path(path, "DESCRIPTION")) &&
        requireNamespace("pkgload", quietly=TRUE)) {
      pkgload::load_all(path, quiet=TRUE)
      return(TRUE)
    }
    stop("RChiSquare is unavailable on this worker; install the package or install pkgload to use load_all() workers.")
  }, pkg, path)
  invisible(all(unlist(ok)))
}

# Save the global RNG state (kind and .Random.seed); return a restorer.
.rcs_save_rng <- function() {
  kind <- RNGkind()
  had <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  seed <- if (had) get(".Random.seed", envir=.GlobalEnv) else NULL
  function() {
    do.call(RNGkind, as.list(kind))
    if (had) assign(".Random.seed", seed, envir=.GlobalEnv)
    else if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE))
      rm(".Random.seed", envir=.GlobalEnv)
  }
}

.rcs_check_seed <- function(seed) {
  if (!is.null(seed) && (length(seed)!=1L || !is.numeric(seed) || !is.finite(seed) ||
      seed<0 || seed!=floor(seed) || seed>.Machine$integer.max))
    stop("seed must be a nonnegative integer.")
  invisible(seed)
}

# Without an explicit seed, draw one from the caller's RNG stream. Results are
# then reproducible after set.seed() and independent of the number of workers.
.rcs_resolve_seed <- function(seed) {
  .rcs_check_seed(seed)
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  as.integer(seed)
}

# L'Ecuyer-CMRG streams, one per index, generated without disturbing the
# caller's RNG state.
.rcs_rng_streams <- function(seed, count) {
  restore <- .rcs_save_rng()
  on.exit(restore(), add=TRUE)
  RNGkind("L'Ecuyer-CMRG"); set.seed(as.integer(seed))
  seeds <- vector("list", count)
  s <- get(".Random.seed", envir=.GlobalEnv)
  for (i in seq_len(count)) { seeds[[i]] <- s; s <- parallel::nextRNGStream(s) }
  seeds
}

# Internal shared simulation scheduler. A context is created once per power call.
.rcs_power_context <- function(B, task, maxProcessor=NULL, parallel.threshold=30, seed=NULL) {
  if (length(B)!=1L || !is.finite(B) || B<1 || B!=floor(B)) stop("B must be a positive integer.")
  if (length(parallel.threshold)!=1L || !is.finite(parallel.threshold) || parallel.threshold<0) stop("Invalid parallel.threshold.")
  if (!is.null(maxProcessor) && (length(maxProcessor)!=1L || !is.finite(maxProcessor) || maxProcessor<1 || maxProcessor!=floor(maxProcessor))) stop("Invalid maxProcessor.")
  # Replication-indexed seeds give the same simulated data irrespective of
  # scheduling. The caller's RNG state is restored after every use.
  seeds <- .rcs_rng_streams(.rcs_resolve_seed(seed), B)
  report <- isTRUE(getOption("RChiSquare.verbose", TRUE)) && !isTRUE(getOption("RChiSquare.suppress.parallel.message", FALSE))
  run <- function(i) {
    assign(".Random.seed",seeds[[i]],envir=.GlobalEnv)
    task(i)
  }
  run_restoring <- function(ids) {
    restore <- .rcs_save_rng()
    on.exit(restore(), add=TRUE)
    lapply(ids, run)
  }
  physical <- suppressWarnings(parallel::detectCores(logical=FALSE))
  # Never substitute logical-core counts when physical-core detection fails.
  if (length(physical)!=1L || is.na(physical) || physical<1L) physical <- 1L
  allowed <- max(1L, as.integer(physical) - if (physical>10L) 4L else 1L)
  workers <- if (is.null(maxProcessor)) allowed else as.integer(maxProcessor)
  workers <- max(1L, min(workers, allowed, B))
  # A real full replication, used for timing and kept as replication 1.
  elapsed <- system.time(first <- run_restoring(1L))[["elapsed"]]
  estimated <- elapsed*B
  if (is.null(maxProcessor) && estimated <= parallel.threshold) workers <- 1L
  if (B<2L) workers <- 1L
  cluster <- NULL
  if (workers>1L) {
    cluster <- tryCatch(parallel::makeCluster(workers),error=function(e) {
      warning("Could not start parallel workers; using sequential processing: ",conditionMessage(e),call.=FALSE)
      NULL
    })
  }
  if (!is.null(cluster)) {
    ok <- tryCatch({ .rcs_initialize_workers(cluster); TRUE }, error=function(e) {
      parallel::stopCluster(cluster)
      stop(e)
    })
  }
  if (report && estimated / (if (is.null(cluster)) 1 else workers) >= 60) {
    label <- getOption("RChiSquare.power.label", "Power simulation")
    if (is.null(cluster)) .rcs_info(label, ": sequential processing (1 worker).")
    else .rcs_info(label, ": parallel processing using ", workers, " physical-core workers.")
    .rcs_console_estimate("Estimated runtime (optimistic pilot estimate): ",
              round(estimated / (if (is.null(cluster)) 1 else workers), 1),
              " seconds; actual time may be longer due to parallel overhead.")
  }
  execute <- function() {
    result <- vector("list",B)
    result[1L] <- first
    if (B<2L) return(result)
    ids <- seq.int(2L,B)
    if (is.null(cluster)) {
      result[ids] <- run_restoring(ids)
      return(result)
    }
    # Static chunks, exact replication counts, one cluster for the whole call.
    groups <- split(ids, rep(seq_len(workers),length.out=length(ids)))
    blocks <- parallel::parLapply(cluster,groups,function(ii,fn) lapply(ii,fn),fn=run)
    for (j in seq_along(groups)) result[groups[[j]]] <- blocks[[j]]
    result
  }
  list(execute=execute,close=function() if (!is.null(cluster)) parallel::stopCluster(cluster),
       workers=if (is.null(cluster)) 1L else workers, estimated=estimated)
}

# Run a parameter grid within a single cluster, using independent streams per
# parameter. Each scalar power calculation uses sequential simulation internally.
.rcs_power_curve <- function(xparam, yparam, evaluate, maxProcessor=NULL,
                             parallel.threshold=30, seed=NULL) {
  curve_started <- proc.time()[["elapsed"]]
  completed <- FALSE
  on.exit(if (completed && proc.time()[["elapsed"]]-curve_started >= 60) .rcs_info("Power curve completed in ", round(proc.time()[["elapsed"]]-curve_started, 1), " seconds."), add=TRUE)
  lx <- if (is.null(xparam)) 1L else length(xparam)
  ly <- if (is.null(yparam)) 1L else length(yparam)
  L <- max(lx,ly)
  if (!L || (lx!=1L && lx!=L) || (ly!=1L && ly!=L))
    stop('xparam and yparam must have equal lengths, or one must be scalar/NULL.')
  xp <- if (is.null(xparam)) rep(list(NULL),L) else as.list(rep(xparam,length.out=L))
  yp <- if (is.null(yparam)) rep(list(NULL),L) else as.list(rep(yparam,length.out=L))
  # Independent per-alternative streams; without a seed, one is drawn from
  # the caller's RNG so that set.seed() makes curves reproducible.
  seeds <- .rcs_rng_streams(.rcs_resolve_seed(seed), L)
  restore_rng <- .rcs_save_rng()
  on.exit(restore_rng(), add=TRUE)
  work <- function(i) {
    inner <- getOption("RChiSquare.curve.inner.maxProcessor", 1L)
    oldopt <- options(RChiSquare.suppress.parallel.message=TRUE,
                      RChiSquare.inside.power.curve=(inner<=1L),
                      RChiSquare.verbose=FALSE)
    on.exit(options(oldopt), add=TRUE)
    assign('.Random.seed',seeds[[i]],.GlobalEnv)
    evaluate(xp[[i]],yp[[i]])
  }
  physical <- suppressWarnings(parallel::detectCores(logical=FALSE))
  # Never substitute logical-core counts when physical-core detection fails.
  if (length(physical)!=1L || is.na(physical) || physical<1L) physical <- 1L
  allowed <- max(1L, as.integer(physical) - if(physical>10L) 4L else 1L)
  workers <- if(is.null(maxProcessor)) allowed else as.integer(maxProcessor)
  if (!is.finite(workers) || workers<1L) stop('maxProcessor must be a positive integer.')
  workers <- max(1L, min(workers, allowed))
  # When the grid cannot occupy the available workers, parallelize the
  # replication work inside each scalar calculation instead.  Never create
  # nested clusters: the outer parameter scheduler remains sequential.
  inner_parallel <- (L < workers)
  if (inner_parallel) {
    old_inner <- options(RChiSquare.curve.inner.maxProcessor=workers)
    on.exit(options(old_inner), add=TRUE)
  }
  # Time one complete parameter point; cache it rather than repeating it.
  elapsed <- system.time(first <- work(1L))['elapsed']
  if (is.null(maxProcessor) && as.numeric(elapsed)*L <= parallel.threshold && !inner_parallel) workers <- 1L
  if (inner_parallel) workers <- 1L
  cl <- NULL
  if (workers>1L) cl <- tryCatch(parallel::makeCluster(workers),error=function(e) {
    warning('Parallel cluster unavailable; running sequentially: ',conditionMessage(e))
    NULL
  })
  if (!is.null(cl)) {
    on.exit(parallel::stopCluster(cl),add=TRUE)
    .rcs_initialize_workers(cl)
  }
  predicted <- if (inner_parallel) as.numeric(elapsed)*L else
    as.numeric(elapsed) * (1 + (L-1L) / if (is.null(cl)) 1 else workers)
  if (predicted >= 60) {
  if (inner_parallel) .rcs_info("Power curve: replication-level parallelism, up to ",
                                 getOption("RChiSquare.curve.inner.maxProcessor", 1L),
                                 " physical-core workers per alternative.")
  else if (is.null(cl)) .rcs_info("Power curve: sequential processing (1 worker).")
  else .rcs_info("Power curve: parallel processing using ", workers, " physical-core workers (one shared cluster).")
  # Always show a pre-run estimate: the idealized pilot estimate can severely
  # understate real elapsed time due to PSOCK startup, data transfer and contention.
  .rcs_console_estimate("Estimated runtime (optimistic pilot estimate): ",
            round(predicted, 1),
            " seconds; actual time may be substantially longer due to parallel overhead.")
  }
  results <- vector('list',L); results[[1L]] <- first
  if (L>1L) {
    ids <- seq.int(2L,L)
    if (is.null(cl)) results[ids] <- lapply(ids,work)
    else results[ids] <- parallel::parLapply(cl,ids,work)
  }
  # Label alternatives by all supplied parameters. Preserve the detailed results.
  xvals <- if (is.null(xparam)) NULL else rep(xparam,length.out=L)
  yvals <- if (is.null(yparam)) NULL else rep(yparam,length.out=L)
  labels <- if (!is.null(xvals) && !is.null(yvals)) {
    paste0("x=",format(xvals,trim=TRUE),", y=",format(yvals,trim=TRUE))
  } else if (!is.null(xvals)) {
    as.character(xvals)
  } else if (!is.null(yvals)) {
    as.character(yvals)
  } else as.character(seq_len(L))
  both <- all(vapply(results,function(z) is.data.frame(z) &&
    all(c("analytic","simulation") %in% z$method),logical(1)))
  if (both) {
    # A row per alternative, six columns per requested bin count.
    # For multiple nbins, suffix the six method labels with the bin count.
    bins <- unique(results[[1L]]$nbins)
    cols <- unlist(lapply(bins,function(k) {
      suffix <- if (length(bins)>1L) paste0("_",k) else ""
      paste0(c("ES_normal","EP_normal","ES_scaled_ncx2",
               "EP_scaled_ncx2","ES_simulation","EP_simulation"),suffix)
    }),use.names=FALSE)
    extract <- function(z) unlist(lapply(bins,function(k) {
      one <- z[z$nbins==k,,drop=FALSE]
      a <- one[one$method=="analytic",,drop=FALSE]
      b <- one[one$method=="simulation",,drop=FALSE]
      c(a$power_normal[match(c("ES","EP"),a$bins)],
        a$power_scaled_ncx2[match(c("ES","EP"),a$bins)],
        b$power[match(c("ES","EP"),b$bins)])
    }),use.names=FALSE)
    power <- do.call(rbind,lapply(results,extract))
    colnames(power) <- cols
  } else {
    power <- do.call(rbind,lapply(results,function(z) if (is.list(z) && all(c("analytic","simulation") %in% names(z))) NA_real_ else as.numeric(z$power)))
    if (all(vapply(results,function(z) is.data.frame(z) &&
      all(c("ES","EP") %in% z$bins),logical(1)))) {
      base <- results[[1L]]
      names <- paste0(base$bins,if(length(unique(base$nbins))>1L)
        paste0("_",base$nbins) else "")
      if(ncol(power)==length(names)) colnames(power) <- names
    }
  }
  rownames(power) <- make.unique(labels)
  completed <- TRUE
  structure(list(xparam=xvals,yparam=yvals,results=results,power=power,
                 workers=if(is.null(cl)) 1L else workers),
            class='RChiSquare_power_curve')
}

# Generate analytic reference replicates using the same physical-core scheduler.
# The curve scheduler already parallelizes across alternatives: avoid nested clusters.
.rcs_analytic_reference <- function(B, task, maxProcessor=NULL,
                                    parallel.threshold=30, seed=NULL) {
  if (isTRUE(getOption("RChiSquare.inside.power.curve", FALSE)))
    maxProcessor <- 1L
  old <- options(RChiSquare.power.label="Analytic reference")
  on.exit(options(old),add=TRUE)
  ctx <- .rcs_power_context(B, task, maxProcessor, parallel.threshold, seed)
  on.exit(ctx$close(), add=TRUE)
  ctx$execute()
}
