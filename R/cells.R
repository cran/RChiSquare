# Cell-level results shared by all tests.

# Per-cell Cressie--Read contributions. Each term is nonnegative and the terms
# sum to the statistic whenever sum(O) == sum(E), as in every test here:
#   2/(lambda(lambda+1)) * [E((O/E)^(lambda+1) - 1) - (lambda+1)(O-E)],
# with the limits lambda=0 (2[O log(O/E) - (O-E)]) and lambda=-1.
.rcs_contributions <- function(O, E, lambda=1) {
  out <- numeric(length(O))
  for (j in seq_along(O)) {
    o <- O[j]; e <- E[j]
    out[j] <- if (e == 0) {
      if (o > 0) Inf else 0
    } else if (abs(lambda) < 1e-10) {
      2*((if (o > 0) o*log(o/e) else 0) - (o - e))
    } else if (abs(lambda+1) < 1e-10) {
      if (o == 0) Inf else 2*(e*log(e/o) + (o - e))
    } else if (o == 0) {
      if (lambda <= -1) Inf else 2*e*lambda/(lambda*(lambda+1))
    } else {
      2*(e*expm1((lambda+1)*log(o/e)) - (lambda+1)*(o - e))/(lambda*(lambda+1))
    }
  }
  pmax(out, 0)
}

.rcs_gof_cell_table <- function(cell, O, E, lambda) {
  data.frame(cell=as.character(cell), observed=as.numeric(O),
             expected=as.numeric(E),
             residual=ifelse(E > 0, (O - E)/sqrt(E), NA_real_),
             contribution=.rcs_contributions(O, E, lambda),
             stringsAsFactors=FALSE)
}

.rcs_2s_cell_table <- function(cell, ox, oy, lambda) {
  pooled <- ox + oy; N <- sum(pooled)
  ex <- sum(ox)*pooled/N; ey <- sum(oy)*pooled/N
  data.frame(cell=as.character(cell), x=as.numeric(ox), y=as.numeric(oy),
             expected_x=ex, expected_y=ey,
             residual_x=ifelse(ex > 0, (ox - ex)/sqrt(ex), NA_real_),
             residual_y=ifelse(ey > 0, (oy - ey)/sqrt(ey), NA_real_),
             contribution=.rcs_contributions(ox, ex, lambda) +
               .rcs_contributions(oy, ey, lambda),
             stringsAsFactors=FALSE)
}

# "[a, b)" labels for one-dimensional continuous cells.
.rcs_interval_labels <- function(b) {
  # Snap boundaries that are zero up to rounding error (e.g. -6e-13) to 0.
  scale <- max(abs(b[is.finite(b)]), 0)
  b[is.finite(b) & abs(b) < 1e-9*scale] <- 0
  f <- function(z) vapply(z, function(v) format(signif(v, 4)), "")
  K <- length(b) - 1L
  close <- c(rep(")", K - 1L), "]")
  paste0("[", f(b[-length(b)]), ", ", f(b[-1L]), close)
}

# Labels for merged sets of discrete categories.
.rcs_range_labels <- function(lower, upper) {
  f <- function(z) format(z, trim=TRUE)
  ifelse(lower == upper, f(lower),
         ifelse(is.infinite(lower) & lower < 0, paste0("<= ", f(upper)),
                ifelse(is.infinite(upper) & upper > 0, paste0(">= ", f(lower)),
                       paste0(f(lower), "-", f(upper)))))
}

# Labels for merged multidimensional regions.
.rcs_region_labels <- function(groups) {
  sizes <- tabulate(groups[groups > 0L])
  paste0("R", seq_along(sizes), " (", sizes, " cell", ifelse(sizes == 1L, "", "s"), ")")
}

#' Cell-level results of a chi-square test
#'
#' Returns the final (merged) cells of a test from [chi_test()] with observed
#' and expected counts, Pearson residuals, and each cell's contribution to the
#' test statistic. The columns are the same for every data type and dimension.
#'
#' @param object A result of [chi_test()].
#' @param partition For continuous data, `"EP"` or `"ES"`; ignored for
#'   discrete data, which have a single partition.
#' @return A data frame with one row per final cell. Goodness-of-fit tests give
#'   `cell`, `observed`, `expected`, `residual` and `contribution`; two-sample
#'   tests give `cell`, `x`, `y`, `expected_x`, `expected_y`, `residual_x`,
#'   `residual_y` and `contribution`. Contributions sum to the statistic.
#'   Multidimensional cells are merged regions `R1`, `R2`, ...; their
#'   elementary grid cells are listed in `attr(object, "cells")`.
#' @examples
#' set.seed(1)
#' fit <- chi_test(rnorm(100), "pnorm")
#' chi_cells(fit, "EP")
#' @export
chi_cells <- function(object, partition=c("EP","ES")) {
  tab <- attr(object, "cell_table")
  if (is.null(tab)) stop("No cell information found; supply a result of chi_test().")
  if (is.data.frame(tab)) return(tab)
  partition <- match.arg(partition)
  if (is.null(tab[[partition]]))
    stop("Partition '", partition, "' is not part of this result.")
  tab[[partition]]
}
