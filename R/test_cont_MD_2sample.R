#' Multidimensional continuous two-sample Cressie--Read test
#'
#' Constructs equal-space (ES) and marginal equal-probability (EP) grids
#' from the pooled observations, then merges face-adjacent cells until the
#' expected count of the smaller sample, `min(n,m)*pooled/(n+m)`, is at least
#' `minexpcount` in every cell and at most `maxbins` cells remain.
#' @param x,y Finite numeric matrices, observations in rows (d = 2 or 3).
#' @param bins Optional user-defined cell boundaries: a strictly increasing
#'   numeric vector in 1D, or a list of one such vector per dimension in MD.
#'   Include the outer support limits (which may be infinite). When supplied,
#'   `nbins` is ignored. ES and EP rows then represent the same custom grid.
#' @param nbins Integer number of initial bins per dimension (scalar or length d).
#' @param minexpcount Minimum expected count of the smaller sample per merged cell.
#' @param Ranges Optional 2-by-d support bounds; defaults to infinite bounds.
#' @param alpha Significance level.
#' @param maxbins Maximum number of final cells.
#' @param family Named Cressie--Read member; defaults to pearson.
#' @param lambda Finite divergence parameter; required for family='custom'.
#' @param p.method Calibration using the asymptotic chi-square distribution
#'   (`'chisq'`, default) or a label-permutation test (`'permutation'`).
#' @param B Number of random permutations when `p.method='permutation'`.
#'   The p-value is `(1 + sum(T_perm >= T_obs))/(B + 1)`.
#'   Permutations retain the original sample sizes and use the same pooled
#'   grid and merged cells as the observed statistic.
#' @return Matrix with ES and EP rows and statistic, p.value, df, K, reject
#'   columns. Attribute `cells` contains grid breaks, merged cell counts,
#'   expected counts, and elementary grid memberships for each partition.
#' @noRd
 test_cont_MD_2sample <- function(x,y,nbins=NULL,minexpcount=5,
                                  Ranges=NULL,alpha=.05,maxbins=Inf,
                                  family="pearson",lambda=NULL,
                                  p.method=c("chisq","permutation"),B=999L, bins=NULL) {
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  p.method <- match.arg(p.method)
  if (p.method=="permutation" &&
      (!is.numeric(B) || length(B)!=1L || !is.finite(B) ||
       B<1 || B!=floor(B)))
    stop("B must be a positive integer for permutation calibration.")
  x <- as.matrix(x); y <- as.matrix(y)
  if (!is.numeric(x) || !is.numeric(y) || (ncol(x)<2L || ncol(x)>3L) ||
      ncol(x)!=ncol(y) || nrow(x)<2L || nrow(y)<2L ||
      any(!is.finite(x)) || any(!is.finite(y)))
    stop("x and y must be finite numeric matrices with matching dimensions (d = 2 or 3).")
  n <- nrow(x); m <- nrow(y); d <- ncol(x); z <- rbind(x,y)
  if (!is.null(bins)) nbins <- vapply(bins,length,integer(1))-1L
  if (is.null(nbins)) nbins <- rep(if (d==3L) 4L else 5L,d)
  if (length(nbins)==1L) nbins <- rep(nbins,d)
  if (!is.numeric(nbins) || length(nbins)!=d || any(!is.finite(nbins)) ||
      any(nbins<2) || any(nbins!=floor(nbins)) || prod(as.double(nbins))>5000)
    stop("nbins must have d integer entries >=2, with at most 5000 grid cells.")
  nbins <- as.integer(nbins)
  if (!is.numeric(minexpcount) || length(minexpcount)!=1L ||
      !is.finite(minexpcount) || minexpcount<=0)
    stop("minexpcount must be positive.")
  if (!is.numeric(maxbins) || length(maxbins)!=1L || is.na(maxbins) ||
      maxbins<1 || (is.finite(maxbins) && maxbins!=floor(maxbins)))
    stop("maxbins must be a positive integer or Inf.")
  if (!is.numeric(alpha) || length(alpha)!=1L || !is.finite(alpha) ||
      alpha<=0 || alpha>=1) stop("alpha must be strictly between 0 and 1.")
  # A length-2 vector gives the same limits in every coordinate.
  if (!is.null(Ranges) && is.null(dim(Ranges)) && length(Ranges)==2L)
    Ranges <- rbind(rep(Ranges[1L],d),rep(Ranges[2L],d))
  if (is.null(Ranges)) Ranges <- rbind(rep(-Inf,d),rep(Inf,d))
  Ranges <- as.matrix(Ranges)
  if (!is.numeric(Ranges) || !identical(dim(Ranges),c(2L,d)) ||
      anyNA(Ranges) || any(Ranges[1L,]>=Ranges[2L,]))
    stop("Ranges must be a 2-by-d matrix of increasing bounds.")
  if (any(sweep(z,2L,Ranges[1L,],`<`)) ||
      any(sweep(z,2L,Ranges[2L,],`>`)))
    stop("Observations fall outside Ranges.")
  grid <- as.matrix(do.call(expand.grid,lapply(nbins,seq_len)))
  M <- nrow(grid)
  stride <- cumprod(c(1L,head(nbins,-1L)))
  key <- function(idx) 1L+as.integer((idx-1L)%*%stride)
  edge_a <- integer(0); edge_b <- integer(0)
  for (j in seq_len(d)) {
    at <- which(grid[,j]<nbins[j])
    edge_a <- c(edge_a,at); edge_b <- c(edge_b,at+stride[j])
  }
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
  one <- function(type) {
    br <- if (is.null(bins)) vector("list",d) else bins
    for (j in seq_len(d)) {
      if (!is.null(bins)) next
      if (type=="ES") {
        low <- if (is.finite(Ranges[1L,j])) Ranges[1L,j] else min(z[,j])
        high <- if (is.finite(Ranges[2L,j])) Ranges[2L,j] else max(z[,j])
        br[[j]] <- seq(low,high,length.out=nbins[j]+1L)
      } else {
        br[[j]] <- as.numeric(stats::quantile(z[,j],
          probs=seq(0,1,length.out=nbins[j]+1L),names=FALSE,type=8))
      }
      br[[j]][c(1L,nbins[j]+1L)] <- Ranges[,j]
      if (any(diff(br[[j]])<=0))
        stop(type," grid has duplicate/nonincreasing breaks in dimension ",j,
             "; reduce nbins or use ES.")
    }
    idx <- matrix(0L,nrow(z),d)
    for (j in seq_len(d))
      idx[,j] <- findInterval(z[,j],br[[j]],
                               rightmost.closed=TRUE,all.inside=TRUE)
    ix <- key(idx)
    a <- tabulate(ix[seq_len(n)],nbins=M)
    b <- tabulate(ix[n+seq_len(m)],nbins=M)
    members <- lapply(seq_len(M),function(i) i)
    ea <- edge_a; eb <- edge_b
    repeat {
      pooled <- a+b; K <- length(pooled)
      if (K<=1L || (all(pooled * min(n,m)/(n+m) >= minexpcount) && K<=maxbins)) break
      i <- which.min(pooled)[1L]
      nbr <- unique(c(eb[ea==i],ea[eb==i]))
      if (!length(nbr)) stop("Internal error: disconnected grid adjacency.")
      j <- nbr[which.min(pooled[nbr])][1L]
      lo <- min(i,j); hi <- max(i,j)
      a[lo] <- a[lo]+a[hi]; b[lo] <- b[lo]+b[hi]
      members[[lo]] <- c(members[[lo]],members[[hi]])
      a <- a[-hi]; b <- b[-hi]; members <- members[-hi]
      ea[ea==hi] <- lo; eb[eb==hi] <- lo
      ea[ea>hi] <- ea[ea>hi]-1L; eb[eb>hi] <- eb[eb>hi]-1L
      keep <- ea!=eb; ea <- ea[keep]; eb <- eb[keep]
      aa <- pmin(ea,eb); bb <- pmax(ea,eb)
      keep <- !duplicated(paste(aa,bb,sep=":"))
      ea <- aa[keep]; eb <- bb[keep]
    }
    K <- length(a); df <- K-1L
    expected_x <- n*(a+b)/(n+m); expected_y <- m*(a+b)/(n+m)
    stat <- .rcs_2sample_divergence(a,b,lambda)
    pv <- if (df>0L) stats::pchisq(stat,df,lower.tail=FALSE) else NA_real_
    ans <- c(statistic=stat,p.value=pv,df=df,K=K,
             reject=as.numeric(!is.na(pv) && pv<alpha))
    list(result=ans,cells=list(breaks=br,grid=grid,grid_members=members,
       x=a,y=b,expected_x=expected_x,expected_y=expected_y),
       elementary_index=ix)
  }
  es <- one("ES"); ep <- one("EP")
  out <- rbind(ES=es$result,EP=ep$result)
  if (p.method=="permutation") {
    # Merging and bin boundaries are functions of the pooled data alone.
    # Consequently they are invariant under permutations of group labels.
    # Reuse them, but recompute the statistic for each permuted labeling.
    N <- n+m
    perm_info <- lapply(list(es,ep),function(obj) {
      cell_id <- integer(M)
      for (k in seq_along(obj$cells$grid_members))
        cell_id[obj$cells$grid_members[[k]]] <- k
      list(id=cell_id[obj$elementary_index],
           pooled=obj$cells$x+obj$cells$y,
           observed=obj$result["statistic"],
           K=length(obj$cells$x))
    })
    exceed <- integer(2L)
    for (iter in seq_len(B)) {
      selected <- sample.int(N,n,replace=FALSE)
      for (j in seq_len(2L)) {
        info <- perm_info[[j]]
        px <- tabulate(info$id[selected],nbins=info$K)
        py <- info$pooled-px
        tperm <- .rcs_2sample_divergence(px,py,lambda)
        if (tperm >= info$observed-1e-10) exceed[j] <- exceed[j]+1L
      }
    }
    out[,"p.value"] <- (exceed+1)/(B+1)
    out[,"reject"] <- as.numeric(out[,"p.value"]<alpha)
    attr(out,"B") <- B
  }
  attr(out,"p.method") <- p.method
  attr(out,"cells") <- list(ES=es$cells,EP=ep$cells)
  cell_table <- function(cl) {
    sizes <- lengths(cl$grid_members)
    .rcs_2s_cell_table(paste0("R",seq_along(sizes)," (",sizes," cell",
      ifelse(sizes==1L,"","s"),")"),cl$x,cl$y,lambda)
  }
  attr(out,"cell_table") <- list(ES=cell_table(es$cells),EP=cell_table(ep$cells))
  out
}
