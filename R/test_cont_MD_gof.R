#' Multidimensional continuous Pearson goodness-of-fit test
#'
#' Constructs equal-space (ES) and marginal equal-probability (EP) grids,
#' then merges face-adjacent regions until their expected counts are adequate.
#' Supports 2D and 3D observations.
#'
#' @param x Numeric matrix with observations in rows and dimensions in columns.
#' @param pnull Joint null CDF, called as pnull(z) for a length-d vector z,
#'   or pnull(z,theta) if phat is supplied.
#' @param phat Optional function estimating null parameters from x.
#' @param bins Optional user-defined cell boundaries: a strictly increasing
#'   numeric vector in 1D, or a list of one such vector per dimension in MD.
#'   Include the outer support limits (which may be infinite). When supplied,
#'   `nbins` is ignored. ES and EP rows then represent the same custom grid.
#' @param nbins Integer vector with one initial bin count per dimension.
#' @param minexpcount Minimum expected count for each retained region.
#' @param Ranges 2-by-d matrix: lower support bounds in row 1 and upper in row 2.
#' @param alpha Test significance level.
#' @return Matrix with rows ES and EP and columns statistic, p.value, df,
#'   K and reject. Attribute `cells` holds initial grid boundaries,
#'   original-cell group labels, and merged observed/expected counts.
#'   Attribute `parameters` contains separate final ES and EP estimates.
#' @param family Named Cressie--Read member: pearson (default), likelihood,
#'   freeman-tukey, modified-likelihood, cressie-read, neyman, or custom.
#' @param lambda Finite divergence parameter; required when family='custom'.
#' @noRd
#'
test_cont_MD_gof <- function(x, pnull, phat=NULL, nbins=NULL,
                             minexpcount=5, Ranges=NULL, alpha=.05, family="pearson", lambda=NULL, bins=NULL) {
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  x <- as.matrix(x)
  if (!is.numeric(x) || length(dim(x))!=2L || nrow(x)<2L ||
      (ncol(x)<2L || ncol(x)>3L) || any(!is.finite(x)))
    stop("x must be a finite numeric matrix with at least two columns and rows.")
  n <- nrow(x); d <- ncol(x)
  if (!is.function(pnull)) stop("pnull must be a joint CDF function.")
  if (!is.null(phat) && !is.function(phat)) stop("phat must be NULL or a function.")
  if (!is.null(bins)) nbins <- vapply(bins,length,integer(1))-1L
  if (is.null(nbins)) nbins <- rep(if (d==3L) 4L else 5L,d)
  if (length(nbins)==1L) nbins <- rep(nbins,d)
  if (length(nbins)!=d || any(!is.finite(nbins)) ||
      any(nbins<2) || any(nbins!=as.integer(nbins)))
    stop("nbins must contain integer values >= 2, one per dimension.")
  nbins <- as.integer(nbins)
  if (prod(as.double(nbins))>5000) stop("Grid too large (more than 5000 cells).")
  if (length(minexpcount)!=1L || !is.finite(minexpcount) || minexpcount<=0)
    stop("minexpcount must be positive.")
  if (length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=1)
    stop("alpha must lie strictly between 0 and 1.")
  # A length-2 vector gives the same limits in every coordinate.
  if (!is.null(Ranges) && is.null(dim(Ranges)) && length(Ranges)==2L)
    Ranges <- rbind(rep(Ranges[1L],d),rep(Ranges[2L],d))
  if (is.null(Ranges)) Ranges <- rbind(rep(-Inf,d),rep(Inf,d))
  Ranges <- as.matrix(Ranges)
  if (!is.numeric(Ranges) || !identical(dim(Ranges),c(2L,d)) ||
      anyNA(Ranges) || any(Ranges[1,]>=Ranges[2,]))
    stop("Ranges must be a 2-by-d matrix of increasing support limits.")
  if (any(sweep(x,2L,Ranges[1,],`<`)) ||
      any(sweep(x,2L,Ranges[2,],`>`)))
    stop("Observations fall outside Ranges.")

  if (!is.null(bins)) {
    if (!is.list(bins) || length(bins)!=d ||
        any(!vapply(bins,function(b) is.numeric(b) && length(b)>=3L &&
            !anyNA(b) && all(diff(b)>0),logical(1))))
      stop("bins must be a list of d strictly increasing numeric boundary vectors.")
    if (any(vapply(seq_len(d),function(j)
        bins[[j]][1L]!=Ranges[1L,j] ||
        tail(bins[[j]],1L)!=Ranges[2L,j],logical(1))))
      stop("Custom bins must span Ranges in each dimension.")
    nbins <- vapply(bins,length,integer(1))-1L
  }
  start <- if (is.null(phat)) NULL else phat(x)
  r <- if (is.null(start)) 0L else length(unlist(start))
  if (r && (!is.numeric(unlist(start)) || any(!is.finite(unlist(start)))))
    stop("phat must return finite numeric parameter estimates.")

  cdf <- function(z,theta) {
    ans <- if (is.null(theta)) pnull(z) else pnull(z,theta)
    if (!is.numeric(ans) || length(ans)!=1L || !is.finite(ans))
      stop("pnull must return one finite CDF value per corner.")
    as.numeric(ans)
  }

  # Coordinates of each elementary cell, in R's column-major ordering.
  grid <- as.matrix(do.call(expand.grid, lapply(nbins,seq_len)))
  storage.mode(grid) <- "integer"
  M <- nrow(grid)
  powers <- cumprod(c(1L,head(nbins,-1L)))
  keys <- function(idx) 1L + as.integer((idx-1L) %*% powers)

  # Precompute face-neighbor lists for all elementary cells.
  neighbors <- vector("list",M)
  for (i in seq_len(M)) {
    a <- integer(0)
    for (j in seq_len(d)) for (sgn in c(-1L,1L)) {
      ij <- grid[i,]; ij[j] <- ij[j]+sgn
      if (ij[j]>=1L && ij[j]<=nbins[j]) a <- c(a,keys(ij))
    }
    neighbors[[i]] <- unique(a)
  }

  # Rectangle probabilities by 2^d-corner inclusion-exclusion.
  corner_sign <- as.matrix(do.call(expand.grid,rep(list(0:1),d)))
  corner_weights <- (-1)^(d-rowSums(corner_sign))
  # Each distinct grid vertex is evaluated once; cell probabilities follow
  # by inclusion-exclusion over the 2^d corners of every cell.
  probs <- function(br,theta) {
    vertex_index <- as.matrix(do.call(expand.grid, lapply(br, seq_along)))
    vertex_cdf <- apply(vertex_index, 1L, function(index) {
      z <- vapply(seq_len(d), function(j) br[[j]][index[j]], numeric(1))
      # Exact CDF limits avoid evaluating a user CDF at -Inf.
      if (any(z==-Inf)) 0 else cdf(z,theta)
    })
    cdf_array <- array(vertex_cdf, dim=lengths(br))
    ans <- numeric(M)
    for (k in seq_len(nrow(corner_sign))) {
      ans <- ans + corner_weights[k] *
        cdf_array[sweep(grid, 2L, corner_sign[k,], `+`)]
    }
    if (any(!is.finite(ans)) || any(ans < -1e-8))
      stop("Joint CDF produces invalid cell probabilities.")
    ans <- pmax(ans,0)
    if (abs(sum(ans)-1)>1e-6)
      stop("Cell probabilities do not sum to one; check Ranges and pnull.")
    ans/sum(ans)
  }

  # Merge using only expected counts and the complete region adjacency graph.
  merge_groups <- function(E) {
    group <- seq_len(M)
    repeat {
      ids <- unique(group)
      e <- vapply(ids,function(g) sum(E[group==g]),numeric(1))
      bad <- which(e < minexpcount - 1e-10)
      if (!length(bad) || length(ids)==1L) break
      target <- ids[bad[which.min(e[bad])]]
      members <- which(group==target)
      near <- unique(unlist(neighbors[members],use.names=FALSE))
      choices <- setdiff(unique(group[near]),target)
      if (!length(choices)) stop("Internal error: disconnected grid regions.")
      e_choices <- vapply(choices,function(g) sum(E[group==g]),numeric(1))
      # MDgof principle: merge with the adjacent region having smallest E.
      chosen <- choices[which.min(e_choices)]
      group[group==chosen] <- target
    }
    match(group,unique(group))
  }

  one <- function(type) {
    br <- if (is.null(bins)) vector("list",d) else bins
    for (j in seq_len(d)) {
      if (!is.null(bins)) next
      if (type=="ES") {
        a <- if (is.finite(Ranges[1,j])) Ranges[1,j] else min(x[,j])
        b <- if (is.finite(Ranges[2,j])) Ranges[2,j] else max(x[,j])
        br[[j]] <- seq(a,b,length.out=nbins[j]+1L)
      } else {
        br[[j]] <- as.numeric(stats::quantile(x[,j],
          probs=seq(0,1,length.out=nbins[j]+1L),names=FALSE))
      }
      br[[j]][c(1L,nbins[j]+1L)] <- Ranges[,j]
      if (any(diff(br[[j]])<=0))
        stop(type," grid has duplicate/nonincreasing breaks in dimension ",j,
             "; reduce nbins or use ES.")
    }
    indices <- matrix(0L,n,d)
    for (j in seq_len(d)) {
      indices[,j] <- findInterval(x[,j],br[[j]],
                                 rightmost.closed=TRUE,all.inside=TRUE)
    }
    O <- tabulate(keys(indices),nbins=M)
    p <- probs(br,start)
    group <- merge_groups(n*p)
    K <- max(group)
    Og <- as.numeric(rowsum(O,group,reorder=TRUE))

    # Match 1D composite-GOF behavior: freeze merged cells, then
    # minimum-Pearson fit parameters on that final partition.
    grouped_probs <- function(theta) {
      as.numeric(rowsum(probs(br,theta),group,reorder=TRUE))
    }
    objective <- function(theta) {
      pp <- tryCatch(grouped_probs(theta),error=function(e) NULL)
      if (is.null(pp) || any(!is.finite(pp)) || any(pp<=0)) return(1e100)
      .rcs_divergence(Og,n*pp,lambda)
    }
    theta <- if (r==0L) NULL else .rcs_minpearson(start,objective)
    pg <- grouped_probs(theta)
    if (any(pg<=0) || any(!is.finite(pg)))
      stop("Nonpositive fitted probability in a retained region.")
    Eg <- n*pg
    stat <- .rcs_divergence(Og,Eg,lambda)
    df <- K-1L-r
    pv <- if (df>0L) stats::pchisq(stat,df,lower.tail=FALSE) else NA_real_
    result <- c(statistic=stat,p.value=pv,df=df,K=K,
                reject=as.numeric(is.finite(pv) && pv<alpha))
    list(result=result,cells=list(breaks=br,grid=grid,groups=group,
        observed=Og,expected=Eg,expected_at_merge=n*as.numeric(
          rowsum(p,group,reorder=TRUE)),parameters=theta))
  }

  es <- one("ES")
  ep <- one("EP")
  out <- rbind(ES=es$result,EP=ep$result)
  attr(out,"cells") <- list(ES=es$cells,EP=ep$cells)
  cell_table <- function(cl) .rcs_gof_cell_table(.rcs_region_labels(cl$groups),
    cl$observed,cl$expected,lambda)
  attr(out,"cell_table") <- list(ES=cell_table(es$cells),EP=cell_table(ep$cells))
  attr(out,"parameters") <- list(ES=es$cells$parameters,EP=ep$cells$parameters)
  out
}
