#' Plot chi-square power curves with ggplot2
#'
#' Plots the results of [chi_power()] across parameter scenarios. The input may
#' be an `RChiSquare_power_curve` or a numeric power matrix. For a matrix,
#' provide the horizontal coordinates through `values`.
#'
#' @param object An `RChiSquare_power_curve`, or a numeric matrix of power values.
#' @param x Scenario parameter for curve objects: `"par1"`, `"par2"`, or
#'   `"index"`. For matrices, the horizontal coordinates are supplied by `values`.
#' @param values Optional numeric x coordinates for a power matrix; defaults to
#'   its row indices. Ignored for curve objects.
#' @param target Optional horizontal reference power between zero and one.
#' @param facet If `TRUE`, facet by the other parameter when it varies.
#' @return A `ggplot2` plot, which can be customized with additional layers.
#' @noRd
power_graph <- function(object, x=c("par1","par2","index"), values=NULL,
                         target=NULL, facet=TRUE) {
  if (!requireNamespace("ggplot2",quietly=TRUE))
    stop("Package 'ggplot2' is required for power_graph(); install it first.")
  x <- match.arg(x)
  if (!is.null(target) && (!is.numeric(target) || length(target)!=1L ||
      !is.finite(target) || target<0 || target>1))
    stop("'target' must be a single number between 0 and 1.")
  if (inherits(object,"RChiSquare_power_curve")) {
    power <- object$power
    n <- nrow(power)
    if (x=="index") coords <- seq_len(n)
    else {
      coords <- if (x=="par1") object$xparam else object$yparam
      if (is.null(coords)) stop("The selected parameter is absent from this power curve.")
      if (!is.numeric(coords) || length(coords)!=n || any(!is.finite(coords)))
        stop("The selected parameter must contain finite numeric values; use x='index' otherwise.")
    }
    other <- if (x=="par1") object$yparam else if (x=="par2") object$xparam else NULL
    if (isTRUE(facet) && !is.null(other) && length(other)==n && length(unique(other))>1L)
      panels <- as.character(other)
    else panels <- rep("All scenarios",n)
    xlab <- if (x=="index") "Scenario" else x
  } else if (is.matrix(object) && is.numeric(object)) {
    power <- object
    n <- nrow(power)
    coords <- if (is.null(values)) seq_len(n) else values
    panels <- rep("All scenarios",n)
    xlab <- if (is.null(values)) "Row" else "Value"
  } else stop("'object' must be an RChiSquare_power_curve or a numeric power matrix.")
  if (!is.matrix(power) || !is.numeric(power) || !nrow(power) || !ncol(power))
    stop("Power output must be a nonempty numeric matrix.")
  if (!is.numeric(coords) || length(coords)!=n || any(!is.finite(coords)))
    stop("Horizontal coordinates must be finite numeric values, one per matrix row.")
  if (any(is.finite(power) & (power<0 | power>1)))
    stop("Finite power values must lie between zero and one.")
  methods <- colnames(power)
  if (is.null(methods)) methods <- paste0("Series ",seq_len(ncol(power)))
  methods <- make.unique(methods)
  dat <- data.frame(x=rep(as.numeric(coords),times=ncol(power)),
                    power=as.numeric(power),
                    series=factor(rep(methods,each=n),levels=methods),
                    panel=rep(panels,times=ncol(power)))
  dat <- dat[is.finite(dat$power),,drop=FALSE]
  if (!nrow(dat)) stop("No finite power values to plot.")
  # Use the data-mask pronoun directly; rlang::.data cannot be subsetted here.
  .data <- NULL
  p <- ggplot2::ggplot(dat,ggplot2::aes(x=.data[["x"]],y=.data[["power"]],
                                       colour=.data[["series"]],group=.data[["series"]])) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::coord_cartesian(ylim=c(0,1)) +
    ggplot2::labs(x=xlab,y="Power",colour="Method") +
    ggplot2::theme_minimal()
  if (!is.null(target)) p <- p + ggplot2::geom_hline(yintercept=target,linetype="dashed")
  if (length(unique(dat$panel))>1L)
    p <- p + ggplot2::facet_wrap(~panel)
  p
}

#' Plot a chi-square power curve
#'
#' Draws the power curves of a [chi_power()] result over its scenario
#' parameters (`par1`/`par2`), one line per partition and bin setting, using
#' ggplot2.
#'
#' @param x A power curve returned by [chi_power()] with a vector of
#'   scenario parameters.
#' @param along Horizontal axis: `"par1"`, `"par2"` or `"index"`.
#' @param target Optional reference power drawn as a horizontal line.
#' @param facet If `TRUE`, facet by the other parameter when it varies.
#' @param ... Unused.
#' @return A ggplot object, which can be modified with further layers.
#' @examples
#' if (requireNamespace("ggplot2", quietly=TRUE)) {
#'   pw <- chi_power(function(n, mu) rnorm(n, mu), "pnorm",
#'                   par1=c(0, 0.1, 0.2, 0.3, 0.4), n=150, nbins=7,
#'                   cores=1, seed=1)
#'   plot(pw, target=0.8)
#' }
#' @export
plot.RChiSquare_power_curve <- function(x, along=c("par1","par2","index"),
                                        target=NULL, facet=TRUE, ...) {
  print(power_graph(x, x=match.arg(along), target=target, facet=facet))
  invisible(x)
}
