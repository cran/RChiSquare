# Internal Cressie--Read parameter resolver.
.rcs_family <- function(family="pearson", lambda=NULL) {
  names <- c("pearson", "likelihood", "freeman-tukey",
             "modified-likelihood", "cressie-read", "neyman", "custom")
  if (!is.character(family) || length(family)!=1L || is.na(family) ||
      !family %in% names)
    stop("'family' must be one of: ",paste(names,collapse=", "))
  fixed <- c("pearson"=1,"likelihood"=0,"freeman-tukey"=-0.5,
             "modified-likelihood"=-1,"cressie-read"=2/3,"neyman"=-2)
  if (family=="custom") {
    if (is.null(lambda)) stop("'lambda' is required for family='custom'.")
  } else if (is.null(lambda)) lambda <- unname(fixed[family])
  else if (abs(lambda-unname(fixed[family])) > 1e-10)
    stop("'lambda' conflicts with the named 'family'. Use family='custom'.")
  if (!is.numeric(lambda) || length(lambda)!=1L || !is.finite(lambda))
    stop("'lambda' must be a finite numeric scalar.")
  unname(lambda)
}

# Cressie--Read power divergence. Zero-observation limits are explicit.
.rcs_divergence <- function(O,E,lambda=1) {
  if (length(O)!=length(E) || anyNA(O) || anyNA(E) ||
      any(!is.finite(O)) || any(!is.finite(E)) || any(O<0) || any(E<0))
    stop("Observed and expected counts must be finite and nonnegative.")
  if (any(E==0 & O>0)) return(Inf)
  keep <- E>0
  O <- O[keep]; E <- E[keep]
  if (!length(O)) return(0)
  if (lambda<=-1 && any(O==0)) return(Inf)
  positive <- O>0
  if (abs(lambda)<1e-10) {
    return(2*sum(O[positive]*log(O[positive]/E[positive])))
  }
  if (abs(lambda+1)<1e-10) {
    return(2*sum(E*log(E/O)))
  }
  # Equivalent stable form: sum E * [t^(lambda+1) - (lambda+1)t + lambda]
  # and includes the correct zero-observation contribution for lambda > -1.
  t <- O[positive]/E[positive]
  v <- sum(E[positive]*expm1((lambda+1)*log(t)) -
           (lambda+1)*(O[positive]-E[positive]))
  if (any(!positive)) v <- v + sum(E[!positive]*lambda)
  max(0,2*v/(lambda*(lambda+1)))
}

.rcs_2sample_divergence <- function(x,y,lambda=1) {
  N <- sum(x)+sum(y)
  if (N<=0 || sum(x)<=0 || sum(y)<=0) stop("Both samples must be nonempty.")
  pooled <- x+y
  .rcs_divergence(c(x,y),c(sum(x)/N*pooled,sum(y)/N*pooled),lambda)
}
