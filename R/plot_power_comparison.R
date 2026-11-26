#' Compare analytic and simulated power for any RChiSquare power routine
#'
#' Calls a power function once for each method, retaining its native results.
#' A single plotting interface covers continuous/discrete GOF and two-sample
#' tests in one or multiple dimensions. Base R graphics; no extra dependencies.
#' @param fun A power function (or its name as a string).
#' @param ... Arguments passed to fun, excluding method.
#' @param plot Whether to draw the comparison immediately.
#' @param x Optional numeric x coordinates for alternatives or bin counts.
#' @param verbose Should minor results be shown?
#' @return Invisibly, a list with analytic, simulation, and plot_data.
#' @examples
#' # Analytic and simulated power for a normal location shift.
#' cmp <- compare_power(chi_power, rxy=function(n) rnorm(n, mean=0.4),
#'   y="pnorm", alt_cdf=function(z) pnorm(z, mean=0.4),
#'   n=40, nbins=4, B=20, cores=1, seed=205, plot=FALSE, verbose=FALSE)
#' cmp$plot_data
#' @export
compare_power <- function(fun, ..., plot=TRUE, x=NULL, verbose=getOption("RChiSquare.verbose", TRUE)) {
  .rcs_set_verbosity(verbose)
  if (is.character(fun)) fun <- get(fun, mode="function", inherits=TRUE)
  if (!is.function(fun)) stop("'fun' must be a power function.")
  args <- list(...)
  args$verbose <- verbose
  if ("Bref" %in% names(args)) stop("Bref is not used: B sets the simulation replications, and the analytic reference size is chosen automatically.")
  args$method <- NULL
  # Public argument names (cores, p_method, par1, range, ...) and nulls by name.
  args <- .rcs_translate_power_args(args)
  if (identical(fun, chi_power)) {
    lg <- .rcs_take_legacy(args, list(range=args$range))
    args <- lg$dots; args$range <- lg$current$range
    rest <- args; rest$lambda <- NULL
    nn <- .rcs_named_null_args(args$y, args$pnull, rest, args$phat, args$pstart,
                               args$lambda, if (is.null(args$family)) "pearson" else args$family,
                               args$qnull)
    if (!is.null(nn)) {
      args <- nn$dots
      args$y <- NULL; args$pnull <- nn$pnull; args$lambda <- nn$lambda
      args$phat <- nn$phat; args$pstart <- nn$pstart
      if (is.null(args$qnull)) args$qnull <- nn$qnull
      if (is.null(args$problem)) args$problem <- "gof"
      if (is.null(args$type) && nn$discrete) args$type <- "discrete"
    }
  } else if (!is.null(args$range)) {
    to <- intersect(c("Range","Ranges"), names(formals(fun)))
    if (!length(to)) stop("range is not applicable to this power routine.")
    args[[to[1L]]] <- args$range; args$range <- NULL
  }
  # Resolve the master dispatcher exactly once on the master process. Workers
  # receive the selected concrete routine, never chi_power() or its probe.
  master_fun <- identical(fun, chi_power)
  gof_master <- master_fun && (is.function(args$y) || is.character(args$y) ||
    !is.null(args$pnull) || !is.null(args$pdf) || !is.null(args$pmnull) ||
    identical(args$problem, "gof"))
  if (gof_master && (length(args$xparam) || length(args$yparam))) {
    # GOF scenarios bind par1/par2 to the generator and to alt_cdf/alt_pdf/
    # pmalt inside chi_power(); use it for both methods.
    analytic <- do.call(chi_power, c(args, list(method="analytic")))
    simulation <- do.call(chi_power, c(args, list(method="simulation")))
    ans <- list(analytic=analytic, simulation=simulation)
    if (is.null(x) && inherits(analytic,"RChiSquare_power_curve")) {
      if (is.numeric(analytic$xparam) && length(analytic$xparam)==length(analytic$results))
        x <- analytic$xparam
      else if (is.numeric(analytic$yparam) && length(analytic$yparam)==length(analytic$results))
        x <- analytic$yparam
    }
    ans$plot_data <- .rcs_power_plot_data(analytic,simulation,x)
    class(ans) <- "RChiSquare_power_comparison"
    if (isTRUE(plot)) plot(ans)
    return(invisible(ans))
  }
  if (master_fun) {
    if (is.null(args$rxy)) stop("compare_power(chi_power, ...) requires rxy.")
    rxy <- args$rxy; args$rxy <- NULL
    y <- args$y; args$y <- NULL
    type <- if (is.null(args$type)) "auto" else args$type
    dimension <- if (is.null(args$dimension)) "auto" else args$dimension
    problem <- if (is.null(args$problem)) "auto" else args$problem
    args$type <- args$dimension <- args$problem <- NULL
    resolved <- .rcs_resolve_chi_power(rxy,y,args,type,dimension,problem,verbose)
    fun <- resolved$fun
    args <- resolved$args
  }
  xp <- args$xparam; yp <- args$yparam
  is_curve <- (length(xp)>1L || length(yp)>1L)
  if (is_curve) {
    # One curve scheduler and one PSOCK cluster. Each worker computes both
    # methods for its alternative; nested clusters are disabled.
    mp <- args$maxProcessor
    threshold <- if (is.null(args$parallel.threshold)) 30 else args$parallel.threshold
    seed <- args$seed
    args$xparam <- NULL; args$yparam <- NULL
    args$maxProcessor <- getOption("RChiSquare.curve.inner.maxProcessor", 1L); args$seed <- NULL
    scalar_fun <- fun
    evaluate <- function(xp,yp) {
      callargs <- args
      callargs$xparam <- xp; callargs$yparam <- yp
      callargs$method <- "analytic"
      a <- do.call(scalar_fun,callargs)
      callargs$method <- "simulation"
      b <- do.call(scalar_fun,callargs)
      list(analytic=a,simulation=b)
    }
    combined <- .rcs_power_curve(xp,yp,evaluate,mp,threshold,seed)
    extract <- function(kind) {
      z <- combined
      z$results <- lapply(combined$results,`[[`,kind)
      z$power <- NULL
      z
    }
    analytic <- extract("analytic")
    simulation <- extract("simulation")
  } else {
    # A scalar comparison has no parameter grid to distribute. Use a single
    # shared worker cluster for the two calculations, if parallelism requested.
    mp <- args$maxProcessor
    physical <- suppressWarnings(parallel::detectCores(logical=FALSE))
    if (length(physical)!=1L || is.na(physical) || physical<1L) physical <- 1L
    allowed <- max(1L,as.integer(physical)-if (physical>10L) 4L else 1L)
    workers <- if (is.null(mp)) allowed else min(allowed,as.integer(mp))
    workers <- min(2L,workers)
    run_one <- function(method) {
      callargs <- args
      callargs$method <- method
      callargs$maxProcessor <- getOption("RChiSquare.curve.inner.maxProcessor", 1L)
      callargs$verbose <- FALSE
      do.call(fun,callargs)
    }
    if (workers>1L) {
      cl <- tryCatch(parallel::makeCluster(workers),error=function(e) NULL)
      if (!is.null(cl)) {
        on.exit(parallel::stopCluster(cl),add=TRUE)
        .rcs_initialize_workers(cl)
        results <- parallel::parLapply(cl,c("analytic","simulation"),run_one)
        analytic <- results[[1L]]; simulation <- results[[2L]]
        .rcs_info("Power comparison: one cluster using ",workers," physical-core workers.")
      } else {
        analytic <- run_one("analytic"); simulation <- run_one("simulation")
      }
    } else {
      analytic <- run_one("analytic"); simulation <- run_one("simulation")
    }
  }
  ans <- list(analytic=analytic, simulation=simulation)
  if (master_fun) attr(ans,"chi_dispatch") <- resolved$dispatch
  if (is.null(x) && inherits(analytic,"RChiSquare_power_curve")) {
    xp <- analytic$xparam
    yp <- analytic$yparam
    if (is.numeric(xp) && length(xp)==length(analytic$results)) x <- xp
    else if (is.numeric(yp) && length(yp)==length(analytic$results)) x <- yp
  }
  ans$plot_data <- .rcs_power_plot_data(analytic,simulation,x)
  class(ans) <- "RChiSquare_power_comparison"
  if (isTRUE(plot)) plot(ans)
  invisible(ans)
}

.rcs_power_plot_data <- function(analytic,simulation,x=NULL) {
  # Curve objects have aligned alternatives and one or more bin configurations.
  unwrap <- function(z) if (inherits(z,"RChiSquare_power_curve")) z$results else list(z)
  aa <- unwrap(analytic); ss <- unwrap(simulation)
  if (length(aa)!=length(ss)) stop("Analytic and simulation alternatives do not align.")
  rows <- list(); i <- 0L
  for (j in seq_along(aa)) {
    a <- aa[[j]]; s <- ss[[j]]
    if (!is.data.frame(a) || !is.data.frame(s))
      stop("Power routines must return data frames for individual alternatives.")
    for (k in seq_len(nrow(a))) {
      ar <- a[k,,drop=FALSE]
      bin <- if ("bins" %in% names(a)) as.character(ar$bins) else ""
      nb <- if ("nbins" %in% names(a)) as.character(ar$nbins) else ""
      matchrow <- rep(TRUE,nrow(s))
      if ("bins" %in% names(s) && "bins" %in% names(a)) matchrow <- matchrow & as.character(s$bins)==bin
      if ("nbins" %in% names(s) && "nbins" %in% names(a)) matchrow <- matchrow & as.character(s$nbins)==nb
      if (!any(matchrow)) next
      sr <- s[which(matchrow)[1L],,drop=FALSE]
      coord <- if (is.null(x)) {
        if (length(aa)>1L) j else if ("nbins" %in% names(a)) suppressWarnings(as.numeric(nb)) else k
      } else x[if (length(aa)>1L) j else k]
      if (length(coord)!=1L || !is.finite(coord)) stop("'x' must supply finite numeric coordinates.")
      # "analytic" is the routine's recommended analytic power: the scaled
      # noncentral chi-square, or its fallback when moment matching fails.
      for (kind in c("normal","scaled_ncx2","analytic","simulation")) {
        val <- if (kind=="simulation") sr$power else if (kind=="analytic")
          ar$power else ar[[paste0("power_",kind)]]
        if (is.null(val) || length(val)!=1L) val <- NA_real_
        i <- i+1L
        rows[[i]] <- data.frame(x=coord,alternative=j,bins=bin,nbins=nb,
                                method=kind,power=as.numeric(val))
      }
    }
  }
  if (!length(rows)) stop("No matching analytic and simulation results.")
  do.call(rbind,rows)
}

#' @exportS3Method plot RChiSquare_power_comparison
plot.RChiSquare_power_comparison <- function(x, ..., main="Analytic vs simulation power",
                                               xlab=NULL, ylab="Power",
                                               methods=c("analytic","simulation")) {
  z <- x$plot_data
  curve <- length(unique(z$alternative)) > 1L
  if (is.null(xlab)) xlab <- if (curve) "Parameter value" else "Number of bins"
  methods <- match.arg(methods, c("normal","analytic","simulation"), several.ok=TRUE)
  keys <- unique(paste(z$bins,z$nbins,sep=" / "))
  keys <- sub("^ / ", "", sub(" / $", "", keys))
  zkey <- sub("^ / ", "", sub(" / $", "", paste(z$bins,z$nbins,sep=" / ")))
  # The recommended analytic value equals scaled_ncx2 whenever the latter is
  # available, so only the recommended value is drawn.
  styles <- c(normal=3L, analytic=1L, simulation=2L)
  pchs <- c(normal=4L, analytic=16L, simulation=1L)
  cols <- seq_along(keys)
  xr <- range(z$x)
  if (diff(xr) == 0) xr <- xr + c(-1, 1)
  plot(xr,c(0,1),type="n",xlab=xlab,ylab=ylab,main=main,...)
  legends <- character(); legcol <- integer(); legty <- integer(); legpch <- integer()
  for (b in seq_along(keys)) for (m in methods) {
    v <- z[zkey==keys[b] & z$method==m,]
    v <- v[is.finite(v$power),,drop=FALSE]
    if (!nrow(v)) next
    v <- v[order(v$x),,drop=FALSE]
    lines(v$x,v$power,col=cols[b],lty=styles[[m]],lwd=2)
    points(v$x,v$power,col=cols[b],pch=pchs[[m]])
    legends <- c(legends,trimws(paste(keys[b],m)))
    legcol <- c(legcol,cols[b]); legty <- c(legty,styles[[m]]); legpch <- c(legpch,pchs[[m]])
  }
  # Put the legend in a corner without points.
  pts <- z[z$method %in% methods & is.finite(z$power),]
  right <- pts$x >= xr[1L] + 0.6*diff(xr)
  where <- if (any(right & pts$power < 0.45)) "topleft" else "bottomright"
  if (length(legends)) legend(where,legend=legends,col=legcol,
                               lty=legty,pch=legpch,lwd=2,cex=.75,bg="white")
  invisible(x)
}
