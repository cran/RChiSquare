#' Multidimensional discrete Pearson goodness-of-fit test
#'
#' Builds a joint table from aligned observations, using each observed value
#' as an upper cell boundary and including a final upper-tail cell. Merges
#' face-adjacent cells with small expected counts before testing.
#'
#' @param x A numeric matrix (observations in rows, coordinates in columns),
#'   a list of equally long numeric coordinate vectors, or an aggregated
#'   list(vals=coordinate_matrix, counts=nonnegative_integer_counts).
#' @param pnull Joint CDF called as pnull(z), or pnull(z,theta) when parameters
#'   are estimated. z is a length-d vector; pnull must accept +Inf coordinates.
#' @param phat Optional function returning starting null parameters from x.
#' @param minexpcount Minimum expected count per retained merged region.
#' @param alpha Significance level.
#' @param pstart Optional numeric starting parameters, used when phat is NULL.
#' @param pdf Optional vectorized joint null probability mass function. When supplied,
#'   it takes precedence over pnull and pmnull. Requires complete support.
#' @param pmnull Optional vectorized joint null PMF. Called as pmnull(z) or
#'   pmnull(z, theta), where z is a matrix with one support point per row.
#'   Requires support. Avoids CDF subtraction and numerical cancellation.
#' @param support Matrix enumerating all possible joint support points when
#'   pmnull is supplied (including points absent from the sample).
#' @return Named vector with statistic, p.value, df, K and reject.
#'   The cells attribute contains boundaries, original grid, group labels,
#'   observed and expected counts, and fitted parameters.
#'   Attribute `parameters` contains the final optimized estimate when fitting occurs.
#' @param family Named Cressie--Read member: pearson (default), likelihood,
#'   freeman-tukey, modified-likelihood, cressie-read, neyman, or custom.
#' @param lambda Finite divergence parameter; required when family='custom'.
#' @noRd
#'
test_disc_MD_gof <- function(x, pnull=NULL, phat=NULL, minexpcount=5,
                             alpha=.05, pstart=NULL, pmnull=NULL, support=NULL, pdf=NULL, family="pearson", lambda=NULL) {
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  original_x <- x
  x <- .rcs_frequency_as_aggregated(x)
  aggregated <- is.list(x) && !is.data.frame(x) &&
    !is.null(x$vals) && !is.null(x$counts)
  if (aggregated) {
    counts <- x$counts
    x <- as.matrix(x$vals)
    if (!is.numeric(counts) || length(counts)!=nrow(x) ||
        any(!is.finite(counts)) || any(counts<0) ||
        any(counts!=floor(counts)) || sum(counts)<2)
      stop("Aggregated counts must be finite nonnegative integers summing to at least two.")
    if (anyDuplicated(as.data.frame(x)))
      stop("Aggregated coordinates must be distinct; combine duplicate rows first.")
    keep <- counts>0
    x <- x[keep,,drop=FALSE]; counts <- counts[keep]
  }
  if (!aggregated && is.list(x) && !is.data.frame(x)) {
    if (length(x)<2L || !all(vapply(x,is.numeric,logical(1))) ||
        length(unique(lengths(x)))!=1L)
      stop("x must be a list of equally long numeric coordinate vectors.")
    x <- do.call(cbind,x)
  }
  x <- as.matrix(x)
  if (!is.numeric(x) || (!aggregated && nrow(x)<2L) ||
      (aggregated && nrow(x)<1L) || (ncol(x)<2L || ncol(x)>3L) ||
      any(!is.finite(x)))
    stop("x must have at least two observations and dimensions, with finite numeric values.")
  if (!is.null(pdf)) {
    if (!is.function(pdf)) stop("pdf must be a function.")
    pmnull <- pdf
  }
  if (is.null(pmnull) && !is.function(pnull))
    stop("Supply pnull (joint CDF) or pdf (joint PMF).")
  if (!is.null(phat) && !is.function(phat)) stop("phat must be NULL or a function.")
  if (length(minexpcount)!=1L || !is.finite(minexpcount) || minexpcount<=0)
    stop("minexpcount must be positive.")
  if (length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=1)
    stop("alpha must lie strictly between zero and one.")

  if (!is.null(pmnull) && !is.function(pmnull))
    stop("pmnull must be NULL or a function.")
  if (xor(is.null(pmnull),is.null(support)))
    stop("pmnull and support must be supplied together.")
  n <- if (aggregated) sum(counts) else nrow(x); d <- ncol(x)
  if (!is.null(support)) {
    support <- as.matrix(support)
    if (!is.numeric(support) || ncol(support)!=d || !nrow(support) ||
        any(!is.finite(support)) || anyDuplicated(as.data.frame(support)))
      stop("support must enumerate distinct finite d-dimensional points.")
    if (!all(apply(x,1L,function(z) any(rowSums(sweep(support,2L,z,`==`))==d))))
      stop("support does not contain every observed joint outcome.")
  }
  start <- if (!is.null(phat)) {
    phat(original_x)
  } else pstart
  if (!is.null(start) && (!is.numeric(start) || !length(start) ||
                         any(!is.finite(start))))
    stop("phat(x) or pstart must be a nonempty finite numeric vector.")
  r <- if (is.null(start)) 0L else length(start)

  # Each cell is (lower, upper]. With an enumerated finite PMF support,
  # omit a terminal cut at the largest possible value: the final interval
  # already contains that atom, and (max(support), Inf] would be empty.
  breaks <- lapply(seq_len(d),function(j) {
    v <- sort(unique(x[,j]))
    if (!is.null(pmnull)) v <- v[v < max(support[,j])]
    c(-Inf,v,Inf)
  })
  dims <- vapply(breaks,function(b) length(b)-1L,integer(1))
  M0 <- prod(as.double(dims))
  if (!is.finite(M0) || M0>5000)
    stop("More than 5000 elementary cells; the observed discrete support is too large.")
  M <- as.integer(M0)
  grid <- as.matrix(do.call(expand.grid,lapply(dims,seq_len)))
  storage.mode(grid) <- "integer"
  strides <- cumprod(c(1L,head(dims,-1L)))
  key <- function(a) 1L+as.integer((a-1L) %*% strides)
  indices <- sapply(seq_len(d),function(j)
    findInterval(x[,j],breaks[[j]],left.open=TRUE,all.inside=TRUE))
  indices <- matrix(indices,nrow=nrow(x),ncol=d)
  O <- if (aggregated) {
    out <- numeric(M)
    sums <- rowsum(counts,key(indices),reorder=TRUE)
    out[as.integer(rownames(sums))] <- sums[,1L]
    out
  } else tabulate(key(indices),nbins=M)

  neighbors <- vector("list",M)
  for (i in seq_len(M)) {
    a <- integer(0)
    for (j in seq_len(d)) for (step in c(-1L,1L)) {
      ij <- grid[i,]; ij[j] <- ij[j]+step
      if (ij[j]>=1L && ij[j]<=dims[j]) a <- c(a,key(ij))
    }
    neighbors[[i]] <- unique(a)
  }
  # Cache the CDF once per distinct grid vertex, rather than evaluating
  # shared corners separately for every elementary cell. The mapping from
  # cells to vertices is fixed and reused during parameter optimization.
  vdims <- dims+1L
  vstrides <- cumprod(c(1L,head(vdims,-1L)))
  vertices <- as.matrix(do.call(expand.grid,lapply(vdims,seq_len)))
  storage.mode(vertices) <- "integer"
  active <- rowSums(vertices==1L)==0L  # -Inf in any coordinate => CDF 0
  active_ix <- which(active)
  vertex_z <- lapply(seq_len(d),function(j) breaks[[j]][vertices[active,j]])
  corners <- as.matrix(do.call(expand.grid,rep(list(0:1),d)))
  weights <- (-1)^(d-rowSums(corners))
  cell_vertex <- lapply(seq_len(nrow(corners)),function(k) {
    ix <- sweep(grid,2L,corners[k,],`+`)
    1L+as.integer((ix-1L) %*% vstrides)
  })
  cdf <- function(z,theta) {
    ans <- if (is.null(theta)) pnull(z) else pnull(z,theta)
    if (!is.numeric(ans) || length(ans)!=1L || !is.finite(ans) ||
        ans < -1e-8 || ans > 1+1e-8)
      stop("pnull must return a valid scalar joint CDF value.")
    as.numeric(ans)
  }
  probabilities <- function(theta) {
    values <- numeric(nrow(vertices))
    for (i in seq_along(vertex_z[[1L]])) {
      z <- vapply(vertex_z,`[`,numeric(1),i)
      values[active_ix[i]] <- cdf(z,theta)
    }
    p <- numeric(M)
    for (k in seq_along(cell_vertex))
      p <- p+weights[k]*values[cell_vertex[[k]]]
    if (any(!is.finite(p)) || any(p < -1e-8))
      stop("Joint CDF produces invalid cell probabilities.")
    p <- pmax(p,0)
    if (abs(sum(p)-1)>1e-6)
      stop("Joint CDF cell probabilities do not sum to one.")
    p/sum(p)
  }
  if (!is.null(pmnull)) {
    support_index <- matrix(0L,nrow(support),d)
    for (j in seq_len(d))
      support_index[,j] <- findInterval(support[,j],breaks[[j]],
                                        left.open=TRUE,all.inside=TRUE)
    support_cell <- key(support_index)
    probabilities <- function(theta) {
      pp <- if (is.null(theta)) pmnull(support) else pmnull(support,theta)
      if (!is.numeric(pp) || length(pp)!=nrow(support) ||
          any(!is.finite(pp)) || any(pp < -1e-12))
        stop("pmnull must return one nonnegative probability per support row.")
      pp <- pmax(pp,0)
      if (abs(sum(pp)-1)>1e-6)
        stop("Joint PMF probabilities do not sum to one; check support.")
      ans <- numeric(M)
      sums <- rowsum(pp,support_cell,reorder=TRUE)
      ans[as.integer(rownames(sums))] <- sums[,1L]
      ans/sum(pp)
    }
  }
  p0 <- probabilities(start)
  # Structural zeros: impossible observed outcomes imply certain rejection.
  impossible <- any(p0==0 & O>0)
  if (impossible) {
    positive <- which(p0>0)
    K <- length(positive)
    df <- K-1L-r
    # A named vector, like the other discrete tests.
    ans <- c(statistic=Inf,p.value=0,df=df,K=K,reject=1)
    attr(ans,"cells") <- list(breaks=breaks,grid=grid,
      groups=seq_len(M),observed=O,expected=n*p0,
      expected_at_merge=n*p0,parameters=start,
      structural_zero=which(p0==0),automatic_rejection=TRUE)
    attr(ans,"parameters") <- NULL
    attr(ans,"cell_table") <- .rcs_gof_cell_table(
      paste0("E",seq_len(M)),O,n*p0,lambda)
    return(ans)
  }
  # Exclude structural-zero cells from the merging graph and chi-square.
  # Positive-probability cells can be separated by zero-probability cells;
  # their graph is therefore connected through the original grid only.
  positive <- which(p0>0)
  if (!length(positive)) stop("Null assigns zero probability to every cell.")
  group <- seq_len(M)
  group[p0==0] <- 0L

  repeat {
    ids <- unique(group[group>0L])
    E <- vapply(ids,function(g) n*sum(p0[group==g]),numeric(1))
    bad <- which(E < minexpcount-1e-10)
    if (!length(bad) || length(ids)==1L) break
    target <- ids[bad[which.min(E[bad])]]
    near <- unique(unlist(neighbors[which(group==target)],use.names=FALSE))
    choices <- setdiff(unique(group[near][group[near]>0L]),target)
    if (!length(choices)) {
      # If structural zeros disconnect the support, merge with the
      # closest positive group by index as a fallback.
      choices <- setdiff(ids,target)
    }
    if (!length(choices)) stop("Internal error: disconnected cell regions.")
    Ec <- vapply(choices,function(g) n*sum(p0[group==g]),numeric(1))
    chosen <- choices[which.min(Ec)]
    group[group==chosen] <- target
  }
  group[group>0L] <- match(group[group>0L],unique(group[group>0L]))
  K <- max(group)
  Og <- as.numeric(rowsum(O[group>0L],group[group>0L],reorder=TRUE))
  grouped_probs <- function(theta) {
    pp <- probabilities(theta)
    as.numeric(rowsum(pp[group>0L],group[group>0L],reorder=TRUE))
  }
  objective <- function(theta) {
    pp <- tryCatch(grouped_probs(theta),error=function(e) NULL)
    if (is.null(pp) || any(!is.finite(pp)) || any(pp<=0)) return(1e100)
    .rcs_divergence(Og,n*pp,lambda)
  }
  theta <- if (r==0L) NULL else .rcs_minpearson(start,objective)
  pg <- grouped_probs(theta)
  if (any(!is.finite(pg)) || any(pg<=0))
    stop("Nonpositive fitted probability in a retained region.")
  Eg <- n*pg
  statistic <- .rcs_divergence(Og,Eg,lambda)
  df <- K-1L-r
  pv <- if (df>0L) stats::pchisq(statistic,df,lower.tail=FALSE) else NA_real_
  ans <- c(statistic=statistic,p.value=pv,df=df,K=K,
           reject=as.numeric(is.finite(pv) && pv<alpha))
  attr(ans,"cells") <- list(breaks=breaks,grid=grid,groups=group,
                            observed=Og,expected=Eg,
                            expected_at_merge=n*as.numeric(rowsum(p0[group>0L],group[group>0L],reorder=TRUE)),
                            parameters=theta,structural_zero=which(group==0L),
                            automatic_rejection=FALSE)
  attr(ans,"parameters") <- theta
  attr(ans,"cell_table") <- .rcs_gof_cell_table(.rcs_region_labels(group),
                                                Og,Eg,lambda)
  ans
}
