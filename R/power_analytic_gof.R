# Analytic power for a fixed goodness-of-fit partition
#
# Computes fixed-alternative analytic power for a specified one-dimensional
# Pearson goodness-of-fit partition, including composite nulls via the
# population minimum-Pearson projection.
#
# @param null_cdf Null cumulative distribution function.
# @param alt_cdf Alternative cumulative distribution function.
# @param breaks Fixed cell boundaries.
# @param n Sample size.
# @param alpha Test level.
# @param start Optional starting parameter vector for a composite null.
# @param lower Optional lower parameter bounds.
# @param upper Optional upper parameter bounds.
# @param null_args Additional arguments for `null_cdf`.
# @param alt_args Additional arguments for `alt_cdf`.
# @param control Reserved optimizer-control list.
# @return A list containing the population projection, discrepancy, moments, and power approximations.
# @export
# ================================================================
# Pearson GOF fixed-alternative power
#
# Handles:
#   1. Simple null:     no parameters estimated
#   2. Composite null: parameters estimated by minimum chi-square
#
# For a composite null, theta* is the population Pearson projection:
#
#        theta* = argmin_theta sum_j (q_j - p_j(theta))^2 / p_j(theta)
#
# and df = K - 1 - r, where r = length(theta).
#
# Fixed-alternative approximations:
#
#   mean     = df + n G
#   variance = 2 df + n V
#
# with
#
#   G = sum_j (q_j - p_j(theta*))^2 / p_j(theta*)
#
#   g_j = 2 (q_j - p_j(theta*)) / p_j(theta*)
#
#   V = g' [diag(q) - q q'] g
#
# Power is calculated using:
#   (1) Moment-matched scaled noncentral chi-square (recommended)
#   (2) Satterthwaite scaled central chi-square when (1) is infeasible
#   (3) Normal approximation (reported for comparison only)
# ================================================================


# ------------------------------------------------
# Utility: multinomial quadratic form
# ------------------------------------------------

.multinom_quad <- function(g, p) {
  sum(p * g^2) - sum(p * g)^2
}


# ------------------------------------------------
# Utility: convert CDF values to cell probabilities
# ------------------------------------------------

.cell_probs_from_values <- function(z, tol = 1e-12) {

  p <- diff(z)

  if (any(!is.finite(p)))
    stop("CDF produced non-finite cell probabilities.")

  if (any(p < -tol))
    stop("CDF produced negative cell probabilities.")

  p[p < 0] <- 0

  total <- sum(p)

  if (abs(total - 1) > 1e-8)
    stop(sprintf(
      paste0(
        "Cell probabilities sum to %.10f, not 1. ",
        "Use breaks covering the full support."
      ),
      total
    ))

  p / total
}


# ================================================================
# Main routine
# ================================================================

#' Analytic power for a fixed goodness-of-fit partition
#'
#' Computes fixed-alternative analytic power for a specified one-dimensional
#' Pearson goodness-of-fit partition, including composite nulls via the
#' population minimum-Pearson projection.
#'
#' @param null_cdf Null cumulative distribution function.
#' @param alt_cdf Alternative cumulative distribution function.
#' @param breaks Fixed cell boundaries.
#' @param n Sample size.
#' @param alpha Test level.
#' @param start Optional starting parameter vector for a composite null.
#' @param lower Optional lower parameter bounds.
#' @param upper Optional upper parameter bounds.
#' @param null_args Additional arguments for `null_cdf`.
#' @param alt_args Additional arguments for `alt_cdf`.
#' @param control Reserved optimizer-control list.
#' @param verbose Whether to display informational messages.
#' @param alt_sample_size Number of reference observations from which
#'   `alt_cdf` was estimated (an empirical CDF), or `Inf` for an exact
#'   alternative CDF. When finite, the discrepancy and variance are corrected
#'   for their first-order estimation bias.
#' @return A list containing the population projection, discrepancy, moments, and power approximations.
#' @noRd
power_analytic_gof <- function(null_cdf,
                              alt_cdf,
                              breaks,
                              n,
                              alpha = 0.05,
                              start = NULL,
                              lower = NULL,
                              upper = NULL,
                              null_args = list(),
                              alt_args = list(),
                              control = list(), verbose=getOption("RChiSquare.verbose", TRUE),
                              alt_sample_size = Inf) {
  .rcs_set_verbosity(verbose)

  # ------------------------------------------------------------
  # Basic checks
  # ------------------------------------------------------------

  if (!is.function(null_cdf))
    stop("'null_cdf' must be a function.")

  if (!is.function(alt_cdf))
    stop("'alt_cdf' must be a function.")

  if (length(breaks) < 3L)
    stop("'breaks' must define at least two cells.")

  if (any(diff(breaks) <= 0))
    stop("'breaks' must be strictly increasing.")

  if (length(n) != 1L || !is.finite(n) || n <= 0)
    stop("'n' must be positive.")

  if (length(alpha) != 1L ||
      !is.finite(alpha) ||
      alpha <= 0 ||
      alpha >= 1)
    stop("'alpha' must lie between 0 and 1.")

  K <- length(breaks) - 1L


  # ------------------------------------------------------------
  # Alternative probabilities q
  # ------------------------------------------------------------

  alt_values <- do.call(
    alt_cdf,
    c(list(breaks), alt_args)
  )

  q <- .cell_probs_from_values(alt_values)


  # ============================================================
  # SIMPLE NULL
  #
  # If start = NULL, null_cdf is assumed to require no fitted
  # parameter vector.
  # ============================================================

  if (is.null(start)) {

    null_values <- do.call(
      null_cdf,
      c(list(breaks), null_args)
    )

    p <- .cell_probs_from_values(null_values)

    theta_star <- NULL
    r <- 0L
    fit <- NULL

    G <- sum((q - p)^2 / p)


    # ============================================================
    # COMPOSITE NULL
    #
    # null_cdf must have the form
    #
    #     null_cdf(x, theta, ...)
    #
    # start supplies the initial value for theta.
    # ============================================================

  } else {

    start <- as.numeric(start)
    r <- length(start)

    if (r < 1L)
      stop("'start' must contain at least one parameter.")

    if (is.null(lower))
      lower <- rep(-Inf, r)

    if (is.null(upper))
      upper <- rep(Inf, r)

    if (length(lower) != r)
      stop("'lower' must have the same length as 'start'.")

    if (length(upper) != r)
      stop("'upper' must have the same length as 'start'.")


    # --------------------------------------------------------
    # Population Pearson discrepancy
    # --------------------------------------------------------

    objective <- function(theta) {

      null_values <- tryCatch(
        do.call(
          null_cdf,
          c(list(breaks, theta), null_args)
        ),
        error = function(e) NULL
      )

      if (is.null(null_values))
        return(.Machine$double.xmax)

      if (length(null_values) != length(breaks))
        return(.Machine$double.xmax)

      if (any(!is.finite(null_values)))
        return(.Machine$double.xmax)

      ptheta <- diff(null_values)

      if (any(!is.finite(ptheta)) ||
          any(ptheta <= 0))
        return(.Machine$double.xmax)

      total <- sum(ptheta)

      if (abs(total - 1) > 1e-8)
        return(.Machine$double.xmax)

      ptheta <- ptheta / total

      sum((q - ptheta)^2 / ptheta)
    }


    # --------------------------------------------------------
    # Population minimum-chi-square projection
    # --------------------------------------------------------

    # Enforce any user-supplied parameter bounds through the objective.
    # The actual minimization is derivative-free because valid CDF parameter
    # regions can create non-smooth finite-penalty boundaries.
    objective0 <- objective
    objective <- function(theta) {
      if (any(theta < lower) || any(theta > upper))
        return(.Machine$double.xmax)
      suppressWarnings(objective0(theta))
    }

    theta_star <- .rcs_minpearson(start, objective)
    fit <- list(
      par = theta_star,
      value = objective(theta_star),
      start = start,
      method = if (r == 1L) "optimize" else "Nelder-Mead"
    )


    # --------------------------------------------------------
    # Null probabilities at theta*
    # --------------------------------------------------------

    null_values <- do.call(
      null_cdf,
      c(list(breaks, theta_star), null_args)
    )

    p <- .cell_probs_from_values(null_values)

    G <- sum((q - p)^2 / p)
  }


  # ------------------------------------------------------------
  # Degrees of freedom
  # ------------------------------------------------------------

  df <- K - 1L - r

  if (df <= 0)
    stop(
      sprintf(
        "Nonpositive degrees of freedom: K=%d, r=%d.",
        K, r
      )
    )


  # ------------------------------------------------------------
  # Fixed-alternative variance coefficient
  #
  # At the population Pearson projection theta*, the derivative
  # with respect to theta vanishes. Therefore the first-order
  # contribution from estimating theta does not enter g.
  # ------------------------------------------------------------

  # Discrepancy, variance coefficient and power approximations, with a
  # first-order correction when q is estimated from reference observations.
  mom <- .rcs_gof_moments(q, p, df, n, alpha, M = alt_sample_size, r = r)
  G <- mom$G
  V <- mom$V
  m <- mom$mean
  s2 <- mom$variance
  s <- sqrt(s2)
  critical <- mom$critical
  power_normal <- mom$power_normal
  power_scaled_ncx2 <- mom$power_scaled_ncx2
  power <- mom$power
  power_method <- mom$power_method
  scale <- mom$scale
  ncp <- mom$ncp
  mm_feasible <- mom$moment_match_feasible

  power_difference <- if (mm_feasible)
    abs(power_scaled_ncx2 - power_normal)
  else
    NA_real_


  # ------------------------------------------------------------
  # Return
  # ------------------------------------------------------------

  list(
    problem =
      if (r == 0)
        "simple-null goodness-of-fit"
    else
      "composite-null goodness-of-fit",

    K = K,
    r = r,
    df = df,

    n = n,
    alpha = alpha,

    breaks = breaks,

    null_prob = p,
    alt_prob = q,

    expected_null = n * p,
    min_expected_null = min(n * p),

    theta_star = theta_star,

    G = G,
    V = V,

    mean = m,
    variance = s2,
    sd = s,

    critical_value = critical,

    power = power,
    power_method = power_method,

    power_normal = power_normal,
    power_scaled_ncx2 = power_scaled_ncx2,
    power_difference = power_difference,

    scale = scale,
    ncp = ncp,

    moment_match_feasible = mm_feasible,

    optimization = fit
  )
}
