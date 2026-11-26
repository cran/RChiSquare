# Bind alternative-distribution parameters without changing null parameters.
# When `targets` names the generator arguments that receive xp and yp, and the
# alternative function has formals of those names, the parameters are passed
# by name; parameters with other targets (e.g. a sample-size argument) are
# then not passed. Otherwise they are appended by position.
.rcs_bind_alternative <- function(fun, xp=NULL, yp=NULL, generator=FALSE,
                                  targets=NULL) {
  force(fun); force(xp); force(yp); force(targets)
  fml0 <- names(formals(fun))
  if (!is.null(targets)) {
    vals <- list(xp, yp)
    named <- which(!vapply(vals, is.null, logical(1)) & !is.na(targets) &
                   targets %in% setdiff(fml0, "..."))
    if (length(named)) {
      bound <- stats::setNames(vals[named], targets[named])
      return(function(...) do.call(fun, c(list(...), bound)))
    }
    # A parameter received by the generator's sample-size argument n is
    # never an alternative-distribution parameter.
    if (identical(unname(targets[1L]), "n")) xp <- NULL
    if (identical(unname(targets[2L]), "n")) yp <- NULL
  }
  call_bound <- function(args) {
    fml <- names(formals(fun))
    extras <- list()
    if (!is.null(xp)) extras <- c(extras,list(xp))
    if (!is.null(yp)) extras <- c(extras,list(yp))
    available <- max(0L,length(setdiff(fml,"..."))-length(args))
    if (!("..." %in% fml)) extras <- head(extras,available)
    do.call(fun,c(args,extras))
  }
  if (generator) function(n=NULL) {
    if (is.null(n)) stop("Generator sample size was not supplied.")
    call_bound(list(n))
  } else function(...) call_bound(list(...))
}

# Four significant digits, formatted value by value.
.rcs_fmt4 <- function(v) {
  out <- formatC(signif(as.numeric(v), 4), digits=4, format="g")
  out[is.na(v)] <- "NA"
  out
}

# Fitted null parameters, one row per partition and one named column per
# parameter, so that names and values line up. Nothing is printed for a fully
# specified null (NULL estimates).
.rcs_print_parameters <- function(params,
    header="Final fitted parameters (minimum chi-square on the final cells):") {
  if (!is.list(params)) params <- if (length(params)) list(Estimate=params) else list()
  params <- params[vapply(params, function(p) length(p) > 0L, logical(1))]
  if (!length(params)) return(invisible(NULL))
  cat("\n", header, "\n", sep="")
  width <- max(lengths(params))
  # matrix() rather than t(vapply()): with one parameter vapply returns a
  # vector, and its transpose has the wrong shape.
  est <- matrix(unlist(lapply(params, function(p) {
    v <- as.numeric(unlist(p)); length(v) <- width; v
  })), nrow=length(params), ncol=width, byrow=TRUE)
  first <- names(unlist(params[[1L]]))
  colnames(est) <- if (!is.null(first) && length(first)==width && all(nzchar(first)))
    first else paste0("theta", seq_len(width))
  rownames(est) <- if (identical(names(params), "Estimate")) "" else names(params)
  shown <- matrix(.rcs_fmt4(est), nrow=nrow(est), dimnames=dimnames(est))
  print(shown, quote=FALSE, right=TRUE)
  invisible(NULL)
}

#' Formatted chi-square test report
#' @param object A result from `chi_test()`.
#' @param ... Unused.
#' @return Called for its side effect of printing a formatted report: the
#'   test statistics, degrees of freedom, p-values and numbers of cells for
#'   each partition, any estimated parameters, and the cell tables. The
#'   object of class `RChiSquare_test` is returned invisibly and unchanged.
#' @export
summary.RChiSquare_test <- function(object, ...) {
  d <- attr(object,"chi_dispatch")
  method <- attr(object,"method")
  if (is.null(method)) method <- paste("Chi-square",
    if (identical(d$problem,"gof")) "goodness-of-fit" else "two-sample", "test")
  cat(method, "\n")
  if (!is.null(attr(object,"data.name"))) cat("data:  ", attr(object,"data.name"), "\n", sep="")
  cat("Type:",d$type," | Dimension:",d$dimension,"\n\n")
  tab <- object
  class(tab) <- setdiff(class(tab), "RChiSquare_test")
  if (is.numeric(tab) && is.null(dim(tab))) {
    tab <- as.data.frame(as.list(unclass(tab)))
  } else {
    tab <- as.data.frame(tab)
  }
  cols <- intersect(c("statistic","df","p.value","K"), colnames(tab))
  # Each value is rounded to four significant digits individually, so that a
  # small p-value in one row does not force extra digits in the others.
  shown <- tab[,cols,drop=FALSE]
  for (cn in intersect(c("statistic","p.value"), cols))
    shown[[cn]] <- .rcs_fmt4(shown[[cn]])
  names(shown)[names(shown)=="K"] <- "cells"
  print(shown, right=TRUE)
  cat(.rcs_pvalue_note(object))

  .rcs_print_parameters(attr(object,"parameters"))
  cells <- attr(object,"cell_table")
  if (!is.null(cells)) {
    if (is.data.frame(cells)) cells <- list(cells)
    for (nm in seq_along(cells)) {
      ct <- cells[[nm]]
      if (is.null(ct)) next
      label <- names(cells)[nm]
      cat("\nCells", if (!is.null(label) && nzchar(label)) paste0("(", label, " partition)"),
          "- see chi_cells():\n")
      num <- vapply(ct, is.numeric, logical(1))
      ct[num] <- lapply(ct[num], function(v) vapply(v, function(z) format(signif(z, 4)), ""))
      print(ct, row.names=FALSE, right=TRUE)
    }
  }
  invisible(object)
}

#' Formatted chi-square power report
#' @param object A result from `chi_power()`.
#' @param ... Unused.
#' @return Called for its side effect of printing a formatted table of the
#'   power estimates (one row per method, partition and number of bins). The
#'   object of class `RChiSquare_power` is returned invisibly and unchanged.
#' @export
summary.RChiSquare_power <- function(object, ...) {
  d <- attr(object,"chi_dispatch")
  cat("Chi-square power analysis\n")
  if (!is.null(d))
    cat("Problem:",d$problem," | Type:",d$type," | Dimension:",d$dimension,"\n")
  cat("\n")
  print(chi_power_table(object), row.names=FALSE, digits=4)
  invisible(object)
}

#' @export
summary.RChiSquare_power_curve <- function(object, ...) {
  cat("Chi-square power curve\n\n")
  print(chi_power_table(object), row.names=FALSE, digits=4)
  invisible(object)
}

#' Compact power estimates
#'
#' Convert a chi_power result, a parameter power curve, or a named list of
#' chi_power results to a compact table. Diagnostic information remains in the
#' original results.
#' @param object A result of chi_power(), an RChiSquare power curve, or a list
#'   of results (one per alternative).
#' @param alternative Optional labels for a list of results.
#' @return A data frame containing power estimates.
#' @examples
#' pw <- chi_power(function(n) rnorm(n, 0.3), "pnorm", n=100, nbins=c(5, 8),
#'   cores=1, seed=2)
#' chi_power_table(pw)
#' @export
chi_power_table <- function(object, alternative=NULL) {
  if (inherits(object, "RChiSquare_power_curve")) {
    p <- as.matrix(object$power)
    tab <- data.frame(alternative=rownames(p), p, check.names=FALSE,
                      row.names=NULL)
    return(tab)
  }
  if (is.matrix(object) && is.numeric(object)) {
    return(data.frame(nbins=rownames(object) %||% as.character(seq_len(nrow(object))),
                      object, check.names=FALSE, row.names=NULL))
  }
  if (is.data.frame(object)) {
    d <- as.data.frame(object)
    if (!"power" %in% names(d) &&
        !any(c("power_normal", "power_scaled_ncx2") %in% names(d)))
      stop("No power estimates found in result.")
    keys <- intersect(c("method", "bins", "nbins"), names(d))
    measures <- intersect(c("power", "power_normal", "power_scaled_ncx2"), names(d))
    measures <- measures[!vapply(d[measures], function(v) all(is.na(v)), logical(1))]
    ans <- d[, c(keys, measures), drop=FALSE]
    rownames(ans) <- NULL
    return(ans)
  }
  if (is.list(object) && length(object) &&
      all(vapply(object, function(z) is.data.frame(z) || is.matrix(z), logical(1)))) {
    labels <- alternative
    if (is.null(labels)) labels <- names(object)
    if (is.null(labels) || !length(labels)) labels <- as.character(seq_along(object))
    if (length(labels) != length(object)) stop("alternative must have one label per result.")
    tabs <- lapply(object, chi_power_table)
    same <- all(vapply(tabs, function(z) identical(names(z), names(tabs[[1L]])) &&
                         nrow(z) == nrow(tabs[[1L]]), logical(1)))
    if (!same) stop("Power results have incompatible shapes.")
    ans <- do.call(rbind, Map(function(z, label) {
      data.frame(alternative=rep(label, nrow(z)), z, check.names=FALSE)
    }, tabs, labels))
    rownames(ans) <- NULL
    return(ans)
  } else stop("Expected a chi_power result, power curve, or list of results.")
}

`%||%` <- function(x, y) if (is.null(x)) y else x
