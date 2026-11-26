#' @importFrom stats optimize pchisq pnorm qchisq quantile median
#' @importFrom graphics legend lines points
#' @importFrom utils head tail
NULL

# Permutation calibration conditional on pooled merged-cell counts.
# Sequential hypergeometric draws avoid expanding frequency tables.
.rcs_permutation_pvalue <- function(ox,oy,lambda,B) {
  pooled <- as.numeric(ox+oy)
  n <- sum(ox); N <- sum(pooled); K <- length(pooled)
  if (K<2L) return(NA_real_)
  observed <- .rcs_2sample_divergence(ox,oy,lambda)
  exceed <- 0L
  for (iter in seq_len(B)) {
    px <- numeric(K)
    remaining_n <- n; remaining_N <- N
    for (j in seq_len(K-1L)) {
      px[j] <- stats::rhyper(1L,pooled[j],remaining_N-pooled[j],remaining_n)
      remaining_n <- remaining_n-px[j]
      remaining_N <- remaining_N-pooled[j]
    }
    px[K] <- remaining_n
    tperm <- .rcs_2sample_divergence(px,pooled-px,lambda)
    if (tperm >= observed-1e-10) exceed <- exceed+1L
  }
  (exceed+1)/(B+1)
}

.rcs_check_pmethod <- function(p.method,B) {
  p.method <- match.arg(p.method,c("chisq","permutation"))
  if (p.method=="permutation" &&
      (!is.numeric(B) || length(B)!=1L || !is.finite(B) ||
       B<1 || B!=floor(B)))
    stop("B must be a positive integer for permutation calibration.")
  p.method
}

# Match scenario parameters to generator formals by name first, then order.
# A scalar may carry its intended formal name (e.g. c(theta=0.6)); otherwise
# the public aliases xparam/yparam and par1/par2 match formals of those names.
.rcs_match_generator_args <- function(fun, xparam=NULL, yparam=NULL,
                                      xname=NULL, yname=NULL,
                                      positional_exclude=character()) {
  slots <- setdiff(names(formals(fun)), "...")
  values <- list(xparam, yparam)
  aliases <- list(unique(c(xname, "xparam", "par1", "px")),
                  unique(c(yname, "yparam", "par2", "py")))
  present <- which(!vapply(values, is.null, logical(1)))
  targets <- c(x=NA_character_, y=NA_character_)
  result <- list()
  reserved <- character()
  pending <- integer()
  for (i in present) {
    value <- values[[i]]
    nm <- names(value)
    explicit <- if (length(value)==1L && length(nm)==1L &&
                    !is.na(nm) && nzchar(nm)) nm else NULL
    candidates <- if (!is.null(explicit)) explicit else aliases[[i]]
    match <- intersect(candidates, slots)
    if (!is.null(explicit) && !length(match))
      stop("Named generator parameter '", explicit, "' is not a formal argument of rxy.")
    if (length(match)) {
      target <- match[[1L]]
      if (target %in% reserved) stop("Two parameters target generator argument '",target,"'.")
      result[[target]] <- unname(value)
      reserved <- c(reserved, target)
      targets[i] <- target
    } else pending <- c(pending, i)
  }
  # Unnamed parameters never fall through to excluded formals (for example
  # the sample sizes n and m of a two-sample generator).
  remaining <- setdiff(slots, c(reserved, positional_exclude))
  for (i in pending) {
    if (!length(remaining)) {
      if (!"..." %in% names(formals(fun)))
        stop("The generator has no free argument to receive scenario parameter ",
             c("par1/xparam","par2/yparam")[i],
             "; name the parameter after a formal argument of rxy.")
      result <- c(result, list(unname(values[[i]])))
      next
    }
    target <- remaining[[1L]]
    remaining <- remaining[-1L]
    result[[target]] <- unname(values[[i]])
    targets[i] <- target
  }
  # Formal argument receiving each scenario parameter (NA if none/dots).
  attr(result, "targets") <- targets
  result
}

# Call a two-sample generator with only the optional parameters supplied.
# When only yparam is present, use its formal name if available.
.rcs_call_rxy <- function(rxy, xparam=NULL, yparam=NULL, n=NULL, m=NULL,
                          with_sizes=FALSE) {
  fml <- names(formals(rxy))
  # When a generator declares both n and m, these are its sample sizes and
  # never receive unnamed scenario parameters by position.
  sizes_declared <- all(c("n", "m") %in% fml)
  optional <- .rcs_match_generator_args(rxy, xparam, yparam,
    positional_exclude=if (sizes_declared) c("n","m") else character())
  # Only pass sizes to generators that explicitly declare n and m.
  # Inferred sample totals are not generator parameters for functions such
  # as function(px, py), whose sample sizes are fixed internally.
  if (!with_sizes || is.null(n) || is.null(m) || !sizes_declared)
    return(do.call(rxy, optional))
  if (any(names(optional) %in% c("n", "m")))
    stop("Generator parameter conflicts with explicit n/m sample sizes.")
  do.call(rxy, c(list(n=n, m=m), optional))
}
