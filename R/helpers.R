
.rcs_validate_range <- function(Range) {
  if (is.null(Range)) Range <- c(-Inf, Inf)
  if (!is.numeric(Range) || length(Range) != 2L || any(is.na(Range)) ||
      Range[1L] == Inf || Range[2L] == -Inf || Range[1L] >= Range[2L])
    stop("'Range' must be NULL or numeric c(L, U) with -Inf <= L < U <= Inf.")
  as.numeric(Range)
}

.rcs_es_breaks_gof <- function(QF, k, n, Range) {
  Range <- .rcs_validate_range(Range)
  a <- 1 / n
  lo <- if (is.finite(Range[1L])) Range[1L] else QF(a)
  hi <- if (is.finite(Range[2L])) Range[2L] else QF(1 - a)
  if (length(lo) != 1L || length(hi) != 1L ||
      !is.finite(lo) || !is.finite(hi) || lo >= hi)
    stop("Could not construct a finite ES interior range.")
  b <- seq(lo, hi, length.out = k + 1L)
  b[1L] <- Range[1L]
  b[k + 1L] <- Range[2L]
  b
}

.rcs_es_breaks_2sample <- function(z, k, N, Range) {
  Range <- .rcs_validate_range(Range)
  a <- 1 / N
  lo <- if (is.finite(Range[1L])) Range[1L] else
    as.numeric(stats::quantile(z, a, names=FALSE, type=7))
  hi <- if (is.finite(Range[2L])) Range[2L] else
    as.numeric(stats::quantile(z, 1-a, names=FALSE, type=7))
  if (!is.finite(lo) || !is.finite(hi) || lo >= hi)
    stop("Could not construct a finite ES interior range.")
  b <- seq(lo, hi, length.out=k+1L)
  b[1L] <- Range[1L]
  b[k+1L] <- Range[2L]
  b
}
.rcs_cell_probs <- function(cdf, breaks, param = NULL, args = list()) {
  z <- if (is.null(param)) do.call(cdf, c(list(breaks), args)) else do.call(cdf, c(list(breaks, param), args))
  p <- diff(z)
  p[p < 0 & p > -1e-12] <- 0
  p
}

.rcs_counts <- function(x, breaks) {
  K <- length(breaks) - 1L
  ii <- findInterval(x, breaks, rightmost.closed = TRUE, all.inside = TRUE)
  tabulate(ii, nbins = K)
}

.rcs_merge_expected <- function(breaks, E, minexpcount) {
  while (length(E) > 2L && min(E) < minexpcount) {
    i <- which.min(E)[1L]; k <- length(E)
    if (i == 1L) j <- 2L else if (i == k) j <- k - 1L else j <- if (E[i-1L] <= E[i+1L]) i-1L else i+1L
    lo <- min(i,j); hi <- max(i,j)
    E[lo] <- E[lo] + E[hi]
    E <- E[-hi]
    breaks <- breaks[-(hi)]
  }
  list(breaks = breaks, expected = E)
}

.rcs_merge_pooled <- function(breaks, ox, oy, minexpcount, maxbins=Inf) {
  pooled <- ox + oy
  while (length(pooled) > 1L &&
         (min(pooled) * min(sum(ox),sum(oy)) / sum(pooled) < minexpcount ||
          length(pooled) > maxbins)) {
    i <- which.min(pooled)[1L]; k <- length(pooled)
    if (i == 1L) j <- 2L else if (i == k) j <- k - 1L else j <- if (pooled[i-1L] <= pooled[i+1L]) i-1L else i+1L
    lo <- min(i,j); hi <- max(i,j)
    ox[lo] <- ox[lo] + ox[hi]; oy[lo] <- oy[lo] + oy[hi]
    ox <- ox[-hi]; oy <- oy[-hi]; pooled <- ox + oy
    breaks <- breaks[-hi]
  }
  list(breaks=breaks, x=ox, y=oy)
}

.rcs_minpearson <- function(start, objective) {
  r <- length(start)
  safe_objective <- function(theta) {
    val <- tryCatch(suppressWarnings(objective(theta)), error=function(e) Inf)
    if (length(val)!=1L || !is.finite(val)) return(1e100)
    val
  }
  f0 <- safe_objective(start)
  if (r == 1L) {
    h <- max(1, abs(start[1L]) * 0.25)
    lo <- start[1L] - h; hi <- start[1L] + h
    for (i in 1:8) {
      z <- optimize(function(t) safe_objective(t), c(lo,hi))
      if (z$minimum > lo + .01*(hi-lo) && z$minimum < hi - .01*(hi-lo)) break
      h <- 2*h; lo <- start[1L]-h; hi <- start[1L]+h
    }
    if (is.finite(z$objective) && z$objective <= f0) return(z$minimum)
    return(start)
  }
  # A user-supplied estimate/start is the sole Nelder-Mead starting point.
  # Nelder-Mead can stop at its iteration limit before converging; in that
  # case restart once from the best point found (a standard remedy).
  # Retain the initial estimate if the optimizer fails or cannot improve it.
  ctrl <- list(maxit=max(500L, 200L*r))
  z <- try(stats::optim(start, safe_objective, method="Nelder-Mead",
                        control=ctrl), silent=TRUE)
  if (!inherits(z, "try-error") && z$convergence != 0L) {
    z2 <- try(stats::optim(z$par, safe_objective, method="Nelder-Mead",
                           control=ctrl), silent=TRUE)
    if (!inherits(z2, "try-error") && is.finite(z2$value) && z2$value <= z$value)
      z <- z2
  }
  if (!inherits(z, "try-error") && is.finite(z$value) && z$value < f0)
    return(z$par)
  start
}

# Fixed-alternative power from the approximate mean and variance of the
# statistic. The recommended value moment-matches a scaled noncentral
# chi-square. When no scaled noncentral chi-square has these two moments
# (variance too large relative to the mean, e.g. at or very near the null
# with an estimated alternative), a scaled central chi-square with the same
# two moments (Satterthwaite) is used instead. Both reduce to the nominal
# level when mean=df and variance=2*df. The normal approximation is always
# reported separately but is never used as the recommended value.
.rcs_fixed_alt_power <- function(mean, variance, df, alpha) {
  critical <- stats::qchisq(1-alpha, df)
  power_normal <- if (is.finite(variance) && variance > 0)
    stats::pnorm((critical-mean)/sqrt(variance), lower.tail=FALSE) else NA_real_
  scale <- ncp <- power_scaled_ncx2 <- NA_real_
  feasible <- FALSE
  disc <- mean^2 - df*variance/2
  # At (or very near) the null the discriminant is zero; roundoff can make
  # it slightly negative.
  tolerance <- 1e-8 * max(1, mean^2, df*variance/2)
  if (is.finite(disc) && disc < 0 && disc >= -tolerance) disc <- 0
  if (is.finite(disc) && disc >= 0) {
    # Stable form of (mean - sqrt(disc))/df avoids cancellation.
    scale0 <- (variance/2)/(mean + sqrt(disc))
    if (is.finite(scale0) && scale0 > 0) {
      ncp0 <- mean/scale0 - df
      if (is.finite(ncp0) && ncp0 >= -1e-10) {
        scale <- scale0; ncp <- max(0, ncp0)
        power_scaled_ncx2 <- stats::pchisq(critical/scale, df=df, ncp=ncp,
                                           lower.tail=FALSE)
        feasible <- TRUE
      }
    }
  }
  if (feasible) {
    power <- power_scaled_ncx2
    power_method <- "scaled noncentral chi-square"
    df_eff <- df
  } else if (is.finite(mean) && mean > 0 && is.finite(variance) && variance > 0) {
    scale <- variance/(2*mean)
    df_eff <- 2*mean^2/variance
    power <- stats::pchisq(critical/scale, df=df_eff, lower.tail=FALSE)
    power_method <- "scaled central chi-square (Satterthwaite)"
  } else {
    power <- power_normal
    power_method <- "normal"
    df_eff <- NA_real_
  }
  list(critical=critical, power=power, power_method=power_method,
       power_normal=power_normal, power_scaled_ncx2=power_scaled_ncx2,
       scale=scale, ncp=ncp, df_effective=df_eff,
       moment_match_feasible=feasible)
}

# First-order bias of f(qhat), where qhat holds multinomial proportions from
# M observations with cell probabilities q (estimated by qhat):
#   E f(qhat) - f(q) ~ tr(H Sigma)/2,  Sigma = (diag(q) - q q')/M,
# so the bias is [sum_j q_j d2f/dq_j^2 - d2/dt2 f(q + t q)] / (2M).
# Second derivatives are central differences with relative steps; f is a
# low-degree rational function, for which these are very accurate.
.rcs_estimation_bias <- function(f, q, M, h=1e-3) {
  if (!is.finite(M) || M <= 1) return(0)
  f0 <- f(q)
  if (!is.finite(f0)) return(0)
  curvature <- 0
  for (j in which(q > 0)) {
    s <- h*q[j]
    up <- q; up[j] <- up[j] + s
    dn <- q; dn[j] <- dn[j] - s
    curvature <- curvature + q[j]*(f(up) - 2*f0 + f(dn))/s^2
  }
  along <- (f(q*(1+h)) - 2*f0 + f(q*(1-h)))/h^2
  b <- (curvature - along)/(2*M)
  if (is.finite(b)) b else 0
}

# Moments and power of a GOF Pearson statistic with alternative cell
# probabilities q and (projected) null probabilities p. When q is estimated
# from M reference observations, the discrepancy G and variance coefficient V
# are corrected for their first-order estimation bias; with r fitted
# parameters only K-1-r of the K-1 noise dimensions enter G.
.rcs_gof_moments <- function(q, p, df, n, alpha, M=Inf, r=0L) {
  Gf <- function(qq) sum((qq-p)^2/p)
  Vf <- function(qq) { g <- 2*(qq-p)/p; sum(qq*g^2) - sum(qq*g)^2 }
  G <- Gf(q); V <- Vf(q)
  if (is.finite(M)) {
    K <- length(q)
    G <- G - .rcs_estimation_bias(Gf, q, M)*(if (K>1L) (K-1-r)/(K-1) else 1)
    V <- V - .rcs_estimation_bias(Vf, q, M)
  }
  G <- max(0, G); V <- max(0, V)
  # V vanishes with the discrepancy: if the corrected discrepancy is zero,
  # the alternative is indistinguishable from the null.
  if (G == 0) V <- 0
  fp <- .rcs_fixed_alt_power(df+n*G, 2*df+n*V, df, alpha)
  c(list(G=G, V=V, mean=df+n*G, variance=2*df+n*V), fp)
}

.rcs_twosample_core <- function(q, r, n, m, alpha=.05, Mx=Inf, My=Inf) {
  K <- length(q); df <- K-1L; N <- n+m; rho <- n/N; rho2 <- m/N
  p <- rho*q + rho2*r
  if (df < 1L || any(!is.finite(p)) || any(p <= 0)) return(NULL)
  Gf <- function(q, r) {
    p <- rho*q + rho2*r
    rho*rho2*sum((q-r)^2/p)
  }
  Vf <- function(q, r) {
    p <- rho*q + rho2*r; d <- q-r
    a <- rho*rho2*(2*d/p-rho*d^2/p^2)
    b <- rho*rho2*(-2*d/p-rho2*d^2/p^2)
    mq <- function(g,z) sum(z*g^2)-sum(z*g)^2
    mq(a,q)/rho + mq(b,r)/rho2
  }
  G <- Gf(q, r); V <- Vf(q, r)
  # q and r estimated from Mx and My independent reference observations:
  # remove the first-order estimation bias of G and V.
  if (is.finite(Mx) || is.finite(My)) {
    G <- G - .rcs_estimation_bias(function(z) Gf(z, r), q, Mx) -
             .rcs_estimation_bias(function(z) Gf(q, z), r, My)
    V <- V - .rcs_estimation_bias(function(z) Vf(z, r), q, Mx) -
             .rcs_estimation_bias(function(z) Vf(q, z), r, My)
    G <- max(0, G); V <- max(0, V)
    if (G == 0) V <- 0
  }
  mean <- df + N*G; variance <- 2*df + N*V
  fp <- .rcs_fixed_alt_power(mean, variance, df, alpha)
  list(K=K,df=df,G=G,V=V,mean=mean,variance=variance,critical=fp$critical,
       power_normal=fp$power_normal,power_scaled_ncx2=fp$power_scaled_ncx2,
       power=fp$power,power_method=fp$power_method)
}

# Mean of the finite entries; NA when there are none.
.rcs_mean_finite <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

.rcs_validate_disc_range <- function(Range) {
  Range <- .rcs_validate_range(Range)
  fin <- is.finite(Range)
  if (any(fin & Range != floor(Range)))
    stop("Finite endpoints of discrete 'Range' must be integers.")
  Range
}

# Transform explicitly enumerated, possibly noninteger categories to an
# integer lattice. The CDF is evaluated at midpoints between categories,
# preserving probabilities of rounded/quantized continuous measurements.
.rcs_disc_category_map <- function(x, values=NULL, support=NULL, pnull=NULL,
                                   pdf=NULL, Range=NULL) {
  d <- .rcs_disc_input(x,values)
  if (all(d$values == floor(d$values))) return(NULL)
  if (is.null(support))
    stop("Noninteger discrete observations require 'support' listing all possible categories (including unobserved categories).")
  if (!is.numeric(support) || !length(support) || any(!is.finite(support)) || anyDuplicated(support))
    stop("'support' must contain distinct finite numeric categories.")
  support <- sort(as.numeric(support))
  ix <- match(d$values,support)
  if (anyNA(ix)) stop("Every observed category must occur in 'support'.")
  if (!is.null(Range)) stop("For noninteger categories specify 'support', not 'Range'.")
  mids <- (head(support,-1L)+tail(support,-1L))/2
  if (length(support)<2L) stop("At least two possible categories are required.")
  # Integer cut k includes support[1:k]; the CDF is evaluated just
  # beyond category k, at the next midpoint (or Inf at the top).
  cdf <- if (is.null(pnull)) NULL else function(k, ...) {
    z <- ifelse(k < 1, -Inf, ifelse(k >= length(support), Inf,
                    mids[pmax(1L,pmin(length(mids),floor(k)))]))
    pnull(z,...)
  }
  pmf <- if (is.null(pdf)) NULL else function(k, ...) pdf(support[k],...)
  list(x=rep.int(ix,d$counts), pnull=cdf, pdf=pmf,
       support=seq_along(support), Range=c(1,length(support)),
       original_support=support)
}

.rcs_disc_input <- function(x, values=NULL) {
  if (!is.null(values)) {
    counts <- x
    vals <- values
  } else if (is.matrix(x) || is.data.frame(x)) {
    if (ncol(x) != 2L) stop("Discrete frequency data must have two columns: value and count.")
    vals <- x[,1L]
    counts <- x[,2L]
  } else if (inherits(x,"table")) {
    vals <- suppressWarnings(as.numeric(names(x)))
    if (anyNA(vals)) stop("A discrete table must have numeric values as names.")
    counts <- as.numeric(x)
  } else {
    vals <- x
    counts <- rep.int(1L,length(x))
  }
  if (!is.numeric(vals) || !is.numeric(counts) || length(vals)!=length(counts) || !length(vals))
    stop("Discrete data must provide numeric values and counts.")
  if (any(!is.finite(vals)))
    stop("Discrete GOF values must be finite numeric categories.")
  if (any(!is.finite(counts)) || any(counts < 0) || any(counts != floor(counts)))
    stop("Discrete counts must be nonnegative integers.")
  keep <- counts > 0
  vals <- as.numeric(vals[keep]); counts <- as.integer(counts[keep])
  if (!length(vals)) stop("At least one positive count is required.")
  z <- rowsum(counts, vals, reorder=TRUE)
  vals <- as.numeric(rownames(z)); counts <- as.integer(z[,1L])
  list(values=vals, counts=counts, n=sum(counts))
}

.rcs_disc_atomic_cells <- function(values, counts, Range) {
  L <- Range[1L]; U <- Range[2L]
  m <- min(values); M <- max(values)
  if (any(values != floor(values)) || any(is.finite(c(L,U)) & c(L,U) != floor(c(L,U))))
    stop("Atomic discrete cells require integer values and endpoints.")
  # A finite range can be represented exactly using two aggregate tails.
  # Avoid materializing thousands of zero-observation lattice cells.
  left <- if (is.finite(L)) L else -Inf
  right <- if (is.finite(U)) U else Inf
  if (is.finite(L) && is.finite(U) && (U-L+1) > 5000) {
    lo <- c(L, seq.int(m,M), M+1)
    hi <- c(m-1, seq.int(m,M), U)
  } else {
    if (M-m+1 > 5000) stop("More than 5000 atomic cells required by observed discrete span.")
    if (is.finite(L) && is.finite(U)) {
      lo <- hi <- seq.int(L,U)
    } else if (is.finite(L)) {
      hi <- c(seq.int(L,M), Inf)
      lo <- c(seq.int(L,M), M+1)
    } else if (is.finite(U)) {
      lo <- c(-Inf, seq.int(m,U))
      hi <- c(m-1, seq.int(m,U))
    } else {
      lo <- c(-Inf, seq.int(m,M), M+1)
      hi <- c(m-1, seq.int(m,M), Inf)
    }
  }
  if (length(lo)>5000) stop("More than 5000 atomic cells required.")
  O <- numeric(length(lo))
  for (i in seq_along(values)) {
    j <- which(values[i] >= lo & values[i] <= hi)
    if (length(j)!=1L) stop("Internal error assigning a discrete observation to a cell.")
    O[j] <- O[j] + counts[i]
  }
  data.frame(lower=lo,upper=hi,observed=O)
}

.rcs_disc_cell_probs <- function(cdf, lower, upper, param=NULL, args=list()) {
  eval_cdf <- function(z) {
    out <- if (is.null(param)) do.call(cdf,c(list(z),args)) else do.call(cdf,c(list(z,param),args))
    as.numeric(out)
  }
  Fu <- eval_cdf(upper)
  lm1 <- lower - 1
  Fl <- eval_cdf(lm1)
  p <- Fu-Fl
  p[p < 0 & p > -1e-12] <- 0
  if (length(p)!=length(lower) || any(!is.finite(p)) || any(p < 0))
    stop("CDF produced invalid discrete cell probabilities.")
  s <- sum(p)
  if (!is.finite(s) || abs(s-1) > 1e-8)
    stop(sprintf("Null cell probabilities sum to %.10f, not 1; check 'Range' and the null CDF.",s))
  p/s
}

# Direct one-dimensional PMF probabilities on a complete finite support.
.rcs_disc_pdf_probs <- function(pdf, support, lower, upper, param=NULL) {
  if (!is.function(pdf)) stop("'pdf' must be a function.")
  if (!is.numeric(support) || !length(support) ||
      any(!is.finite(support)) || any(support!=floor(support)) ||
      anyDuplicated(support))
    stop("'support' must contain distinct finite integer values.")
  support <- sort(as.numeric(support))
  mass <- if (is.null(param)) pdf(support) else pdf(support,param)
  if (!is.numeric(mass) || length(mass)!=length(support) ||
      any(!is.finite(mass)) || any(mass<0) || abs(sum(mass)-1)>1e-8)
    stop("'pdf' must return nonnegative masses summing to one on 'support'.")
  p <- vapply(seq_along(lower), function(i)
    sum(mass[support>=lower[i] & support<=upper[i]]), numeric(1))
  if (abs(sum(p)-1)>1e-8)
    stop("The supplied support does not cover all test cells.")
  p
}

.rcs_disc_probs <- function(pnull, pdf, support, lower, upper, param=NULL) {
  if (is.null(pdf)) .rcs_disc_cell_probs(pnull,lower,upper,param)
  else .rcs_disc_pdf_probs(pdf,support,lower,upper,param)
}

.rcs_merge_disc_expected <- function(lower, upper, O, E, minexpcount) {
  while (length(E)>2L && min(E)<minexpcount) {
    i <- which.min(E)[1L]; k <- length(E)
    if (i==1L) j <- 2L else if (i==k) j <- k-1L else
      j <- if (E[i-1L] <= E[i+1L]) i-1L else i+1L
    a <- min(i,j); b <- max(i,j)
    upper[a] <- upper[b]
    O[a] <- O[a]+O[b]; E[a] <- E[a]+E[b]
    lower <- lower[-b]; upper <- upper[-b]; O <- O[-b]; E <- E[-b]
  }
  data.frame(lower=lower,upper=upper,observed=O,expected=E)
}

# Count observations in raw or coordinate-list discrete two-sample generators.
.rcs_discrete_pair_sizes <- function(z, dimension="1D") {
  if (!is.list(z) || is.null(z$x) || is.null(z$y))
    stop("Expected list(x,y) or list(vals,x,y).")
  if (!is.null(z$vals)) return(c(n=sum(z$x),m=sum(z$y)))
  size <- function(a) if (is.list(a) && identical(dimension,"MD")) {
    if (!length(a) || length(unique(lengths(a)))!=1L)
      stop("Coordinate vectors must have equal lengths.")
    length(a[[1L]])
  } else NROW(a)
  c(n=size(z$x),m=size(z$y))
}
