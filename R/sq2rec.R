#' Convert a 2D or 3D frequency table to coordinate-count records
#'
#' @param x A 2D or 3D table with numeric dimension labels.
#' @return Numeric matrix with columns vals_x, vals_y, optionally vals_z,
#'   and counts. Zero-count combinations are retained.
#' @noRd
sq2rec <- function(x) {
  if (!inherits(x, "table") || length(dim(x)) < 2L ||
      length(dim(x)) > 3L)
    stop("'x' must be a 2D or 3D frequency table.")
  vals <- lapply(dimnames(x), function(z) suppressWarnings(as.numeric(z)))
  if (any(vapply(vals, function(z) anyNA(z), logical(1))))
    stop("All table dimension names must be numeric.")
  ans <- cbind(as.matrix(expand.grid(vals)), counts=as.numeric(x))
  colnames(ans) <- c(c("vals_x", "vals_y", "vals_z")[seq_along(dim(x))], "counts")
  ans
}
