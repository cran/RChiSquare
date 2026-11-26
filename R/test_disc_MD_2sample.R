#' Pearson chi-square two-sample test for multidimensional discrete data
#'
#' @description Accepts two raw observation matrices, a frequency matrix
#'   with d coordinate columns followed by counts for the two samples, or
#'   a list `list(vals=coordinate_matrix, x=counts1, y=counts2)`.
#'   Cells are formed on the Cartesian grid of observed coordinate levels.
#'   Cells are merged only when they share a grid face, including through
#'   initially empty cells, until pooled counts meet `minexpcount` and at
#'   most `maxbins` cells remain. Each final group is face-connected.
#' @param x First raw observation matrix, frequency matrix, or frequency list.
#' @param y Second raw observation matrix; NULL for frequency input.
#' @param minexpcount Minimum pooled count per final cell.
#' @param alpha Significance level.
#' @param maxbins Maximum final cells, or Inf.
#' @details The full Cartesian grid is limited to 100000 elementary cells
#'   to avoid excessive memory use. Pooled counts are used for merging;
#'   the expected counts in each sample may be smaller than `minexpcount`
#'   when sample sizes are unequal.
#' @return Named numeric vector (statistic, p.value, df, K, reject),
#'   with `cells` attribute containing merged counts, centroids and groups.
#' @param family Named Cressie--Read member: pearson (default), likelihood,
#'   freeman-tukey, modified-likelihood, cressie-read, neyman, or custom.
#' @param lambda Finite divergence parameter; required when family='custom'.
#' @param p.method Either 'chisq' (default) or 'permutation'.
#' @param B Number of label permutations (default 999).
#'   For frequency inputs, permutations are sampled directly from pooled
#'   category counts without expanding observations.
#' @noRd
test_disc_MD_2sample <- function(x,y=NULL,minexpcount=5,alpha=.05,maxbins=Inf, family="pearson", lambda=NULL,
                                 p.method=c("chisq","permutation"), B=999L) {
  if (missing(family) && !is.null(lambda)) family <- "custom"
  lambda <- .rcs_family(family,lambda)
  p.method <- .rcs_check_pmethod(p.method,B)
  if (!is.numeric(alpha) || length(alpha)!=1L || !is.finite(alpha) ||
      alpha<=0 || alpha>=1) stop("'alpha' must lie between 0 and 1.")
  if (!is.numeric(minexpcount) || length(minexpcount)!=1L ||
      !is.finite(minexpcount) || minexpcount<=0)
    stop("'minexpcount' must be positive and finite.")
  if (!is.numeric(maxbins) || length(maxbins)!=1L || is.na(maxbins) ||
      maxbins<2 || (is.finite(maxbins) && maxbins!=floor(maxbins)))
    stop("'maxbins' must be an integer >= 2 or Inf.")
  if (is.list(x) && !is.data.frame(x)) {
    if (!is.null(y) || !all(c("vals","x","y") %in% names(x)))
      stop("List input requires vals, x, y and y=NULL.")
    vals <- as.matrix(x$vals); cx <- x$x; cy <- x$y
  } else if (is.null(y)) {
    tab <- as.matrix(x)
    if (!is.numeric(tab) || ncol(tab)<3L)
      stop("Frequency matrix needs d coordinate columns and two count columns.")
    vals <- tab[,seq_len(ncol(tab)-2L),drop=FALSE]
    cx <- tab[,ncol(tab)-1L]; cy <- tab[,ncol(tab)]
  } else {
    a <- as.matrix(x); b <- as.matrix(y)
    if (!is.numeric(a) || !is.numeric(b) || ncol(a)<1L ||
        ncol(a)!=ncol(b) || !nrow(a) || !nrow(b))
      stop("Raw samples must be nonempty numeric matrices with equal column counts.")
    vals <- rbind(a,b)
    cx <- c(rep.int(1,nrow(a)),rep.int(0,nrow(b)))
    cy <- c(rep.int(0,nrow(a)),rep.int(1,nrow(b)))
  }
  if (!is.numeric(vals) || !nrow(vals) || !ncol(vals) ||
      any(!is.finite(vals)) || any(vals!=floor(vals)) ||
      !is.numeric(cx) || !is.numeric(cy) ||
      length(cx)!=nrow(vals) || length(cy)!=nrow(vals) ||
      any(!is.finite(cx)) || any(!is.finite(cy)) ||
      any(cx<0) || any(cy<0) || any(cx!=floor(cx)) || any(cy!=floor(cy)))
    stop("Coordinates must be finite integers; counts must be nonnegative integers.")
  if (sum(cx)<=0 || sum(cy)<=0) stop("Both samples must be nonempty.")
  keep <- cx+cy>0
  vals <- vals[keep,,drop=FALSE]; cx <- as.numeric(cx[keep]); cy <- as.numeric(cy[keep])
  # Aggregate duplicate coordinate rows without expanding counts.
  key <- apply(vals,1L,function(z) paste(z,collapse="\r"))
  ids <- match(key,unique(key))
  v <- vals[!duplicated(ids),,drop=FALSE]
  ox <- as.numeric(rowsum(cx,ids,reorder=TRUE)[,1L])
  oy <- as.numeric(rowsum(cy,ids,reorder=TRUE)[,1L])
  # Complete grid ensures face-connected paths even between observations
  # differing in several coordinates (diagonal-only occupied cells).
  levels <- lapply(seq_len(ncol(v)),function(j) sort(unique(v[,j])))
  dims <- vapply(levels,length,integer(1))
  grid_size <- prod(as.double(dims))
  if (!is.finite(grid_size) || grid_size>100000)
    stop("Cartesian grid exceeds 100000 cells; reduce coordinate levels.")
  grid <- as.matrix(do.call(expand.grid,c(levels,KEEP.OUT.ATTRS=FALSE,
                                         stringsAsFactors=FALSE)))
  storage.mode(grid) <- "double"
  grid_key <- apply(grid,1L,function(z) paste(z,collapse="\r"))
  original_key <- apply(v,1L,function(z) paste(z,collapse="\r"))
  pos <- match(original_key,grid_key)
  gx <- numeric(nrow(grid)); gy <- numeric(nrow(grid))
  gx[pos] <- ox; gy[pos] <- oy
  ox <- gx; oy <- gy
  members <- lapply(seq_len(nrow(grid)),function(i) which(pos==i))
  grid_members <- lapply(seq_len(nrow(grid)),function(i) i)
  centroid <- grid
  # Undirected edges between elementary cells sharing one grid face.
  # expand.grid varies the first coordinate fastest.
  strides <- cumprod(c(1,dims[-length(dims)]))
  edge_a <- integer(0); edge_b <- integer(0)
  for (j in seq_along(dims)) {
    if (dims[j]<2L) next
    at <- seq_len(nrow(grid))
    at <- at[((at-1L)%/%strides[j])%%dims[j] < dims[j]-1L]
    edge_a <- c(edge_a,at)
    edge_b <- c(edge_b,at+strides[j])
  }
  # Maintain the adjacency graph of the current merged groups.
  # Contracting a face edge preserves connectivity of every group.
  repeat {
    pooled <- ox+oy; K <- length(pooled)
    if (K<=1L || (all(pooled>=minexpcount) && K<=maxbins)) break
    i <- which.min(pooled)[1L]
    nbr <- unique(c(edge_b[edge_a==i],edge_a[edge_b==i]))
    if (!length(nbr)) stop("Internal error: disconnected grid adjacency.")
    j <- nbr[which.min(pooled[nbr])][1L]
    lo <- min(i,j); hi <- max(i,j)
    if (pooled[lo]+pooled[hi]>0) {
      centroid[lo,] <- (centroid[lo,]*pooled[lo]+centroid[hi,]*pooled[hi]) /
        (pooled[lo]+pooled[hi])
    } else {
      centroid[lo,] <- (centroid[lo,]+centroid[hi,])/2
    }
    ox[lo] <- ox[lo]+ox[hi]; oy[lo] <- oy[lo]+oy[hi]
    members[[lo]] <- c(members[[lo]],members[[hi]])
    grid_members[[lo]] <- c(grid_members[[lo]],grid_members[[hi]])
    ox <- ox[-hi]; oy <- oy[-hi]
    centroid <- centroid[-hi,,drop=FALSE]; members <- members[-hi]
    grid_members <- grid_members[-hi]
    edge_a[edge_a==hi] <- lo; edge_b[edge_b==hi] <- lo
    edge_a[edge_a>hi] <- edge_a[edge_a>hi]-1L
    edge_b[edge_b>hi] <- edge_b[edge_b>hi]-1L
    keep_edge <- edge_a!=edge_b
    edge_a <- edge_a[keep_edge]; edge_b <- edge_b[keep_edge]
    aa <- pmin(edge_a,edge_b); bb <- pmax(edge_a,edge_b)
    ek <- paste(aa,bb,sep=":")
    keep_edge <- !duplicated(ek)
    edge_a <- aa[keep_edge]; edge_b <- bb[keep_edge]
  }
  nx <- sum(ox); ny <- sum(oy); N <- nx+ny
  ex <- nx*(ox+oy)/N; ey <- ny*(ox+oy)/N
  K <- length(ox); df <- K-1L
  stat <- .rcs_2sample_divergence(ox,oy,lambda)
  pv <- if (p.method=="permutation")
    .rcs_permutation_pvalue(ox,oy,lambda,B) else
    if (df>0L) stats::pchisq(stat,df,lower.tail=FALSE) else NA_real_
  ans <- c(statistic=stat,p.value=pv,df=df,K=K,
           reject=as.numeric(is.finite(pv) && pv<alpha))
  attr(ans,"cells") <- list(centroids=centroid,x=ox,y=oy,
                            expected_x=ex,expected_y=ey,
                            members=members,grid_members=grid_members,
                            values=v,grid=grid,
                            grid_levels=levels)
  sizes <- lengths(grid_members)
  attr(ans,"cell_table") <- .rcs_2s_cell_table(paste0("R",seq_along(sizes),
    " (",sizes," cell",ifelse(sizes==1L,"","s"),")"),ox,oy,lambda)
  attr(ans,"p.method") <- p.method
  if (p.method=="permutation") attr(ans,"B") <- B
  ans
}
