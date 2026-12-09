### SEGMENTATION INTO EXACTLY K SEGMENTS, SEGMENT STATISTICS AND SCORES,
### SELECTION OF SINGLE SEGMENTS

## R wrapper for the C++ recursions over the number of segments;
## used by dpseg(..., K=)
recursionK <- function(x, y, K, maxl, jumps=0, minl=3, type="var",
                       storem=FALSE, verb=1, weights=NULL) {
    if ( "matrix" %in% class(y) ) {
        res <- recursion_matrix_K(y, K=K, maxl=maxl, jumps=jumps, minl=minl)
    } else if ( type=="wsse" ) {
        res <- recursion_wsse_K_c(x, y, w=weights, K=K, maxl=maxl,
                                  jumps=jumps, minl=minl)
        if ( storem )
            res$SCR <- recursion_wsse_c(x, y, w=weights, maxl=maxl,
                                        jumps=jumps, P=0, minl=minl,
                                        storem=TRUE, storev=FALSE)$SCR
    } else {
        res <- recursion_linreg_K_c(x, y, K=K, maxl=maxl, jumps=jumps,
                                    minl=minl, type=type)
        if ( storem ) # score matrix for the movie
            res$SCR <- recursion_linreg_c(x, y, maxl=maxl, jumps=jumps, P=0,
                                          minl=minl, type=type,
                                          storem=TRUE, storev=FALSE)$SCR
    }
    if ( !is.finite(res$score) )
        stop("no segmentation into K=", K, " segments with minl=", minl,
             " and maxl=", maxl, " for ", length(x), " data points")
    res
}

## sums of squares of the finite data in each segment; centered
## (two-pass) for numerical stability
segment_sums <- function(x, y, segs, weights=NULL) {
    res <- matrix(NA_real_, nrow=nrow(segs), ncol=6,
                  dimnames=list(NULL, c("n","Sxx","Syy","Sxy","mx","my")))
    for ( k in seq_len(nrow(segs)) ) {
        rng <- segs[k,"start"]:segs[k,"end"]
        xs <- x[rng]
        ys <- y[rng]
        ws <- if ( is.null(weights) ) rep(1, length(rng)) else weights[rng]
        ok <- is.finite(xs) & is.finite(ys)
        xs <- xs[ok]
        ys <- ys[ok]
        ws <- ws[ok]
        mx <- sum(ws*xs)/sum(ws)
        my <- sum(ws*ys)/sum(ws)
        res[k,] <- c(length(xs), sum(ws*(xs-mx)^2), sum(ws*(ys-my)^2),
                     sum(ws*(xs-mx)*(ys-my)), mx, my)
    }
    res
}

## linear regression parameters of segments, as returned by the
## C++ recursion: intercept, slope, r2 and variance of residuals
## (denominator n-1); used by dpseg(..., K=)
segment_stats <- function(x, y, segs, weights=NULL) {
    ss <- segment_sums(x, y, segs, weights=weights)
    mx <- ss[,"mx"]
    slope <- ss[,"Sxy"]/ss[,"Sxx"]
    data.frame(intercept = ss[,"my"] - slope*mx,
               slope = slope,
               r2 = slope*ss[,"Sxy"]/ss[,"Syy"],
               var = (ss[,"Syy"] - ss[,"Sxy"]*slope)/(ss[,"n"]-1))
}

## score(start,end) of each segment, for the built-in types or a
## score matrix; the unpenalized total score of a segmentation is
## the sum of these
segment_scores <- function(x, y, segs, type="var", weights=NULL) {
    if ( "matrix" %in% class(y) )
        return(y[cbind(segs[,"start"], segs[,"end"])])
    if ( type!="wsse" ) weights <- NULL
    ss <- segment_sums(x, y, segs, weights=weights)
    sse <- ss[,"Syy"] - ss[,"Sxy"]^2/ss[,"Sxx"]
    rsq <- ss[,"Sxy"]^2/(ss[,"Sxx"]*ss[,"Syy"])
    scr <- switch(type,
                  var = -sse/(ss[,"n"]-1),
                  sse = -sse,
                  wsse = -sse,
                  r2 = rsq - 1,
                  cor = sqrt(rsq) - 1,
                  stop("unknown score type ", type))
    if ( type %in% c("r2","cor") )
        scr[ss[,"Syy"]==0] <- -1
    scr[ss[,"Sxx"]==0] <- -Inf
    scr
}

#' Select a single segment, e.g. the steepest.
#'
#' Many applications need one segment of a segmentation: the
#' steepest one (e.g. the maximal growth rate, the slope of the
#' steepest linear phase in semi-log growth data), the first, the
#' last or the longest. \code{selectSegment} returns it from a
#' \code{\link{dpseg}} result, optionally only among segments with a
#' minimal number of data points or a minimal r-squared.
#' @param x result object returned by function \code{\link{dpseg}},
#'     or its \code{segments} table
#' @param which which segment to return: "steepest" (highest slope),
#'     "flattest" (lowest absolute slope), "first", "last" or
#'     "longest" (most data points)
#' @param absolute for \code{which="steepest"}: use the absolute
#'     value of the slope, to find the steepest increase or decrease
#' @param minl only consider segments with at least \code{minl} data
#'     points (\code{end - start + 1})
#' @param r2 only consider segments with at least this r-squared
#' @return Returns one row of the \code{segments} table of
#'     \code{\link{dpseg}}, as a \code{data.frame}, with an additional
#'     column \code{segment}, its row number in the table; or a table
#'     with 0 rows if no segment fulfills the conditions.
#'     If the table has no \code{slope} or \code{r2} column (results
#'     from a score matrix) the columns from \code{\link{addLm}}
#'     (\code{slope.lm}, \code{r2.lm}) are used.
#' @examples
#' ## maximal growth rate: steepest segment of log(OD)
#' segs <- dpseg(x=oddata$Time, y=log(oddata$A3), P=1e-4, verb=0)
#' mu <- selectSegment(segs, "steepest", minl=5)
#' mu$slope
#' plot(segs)
#' abline(a=mu$intercept, b=mu$slope, lwd=3, col=2)
#'
#' ## first segment with a good linear fit
#' selectSegment(segs, "first", r2=0.99)
#' @export
selectSegment <- function(x, which=c("steepest", "flattest", "first",
                                     "last", "longest"),
                          absolute=FALSE, minl=1, r2=-Inf) {
    which <- match.arg(which)
    segs <- if ( "dpseg" %in% class(x) ) x$segments else x
    segs <- as.data.frame(segs)
    segs$segment <- seq_len(nrow(segs))

    getcol <- function(col) {
        if ( col %in% colnames(segs) ) return(segs[[col]])
        lcol <- paste0(col, ".lm")
        if ( lcol %in% colnames(segs) ) return(segs[[lcol]])
        stop("no '", col, "' column in the segments table;",
             " use `addLm(x, x=x, y=y)` to add linear fits")
    }

    keep <- (segs$end - segs$start + 1) >= minl
    if ( is.finite(r2) )
        keep <- keep & !is.na(getcol("r2")) & getcol("r2") >= r2
    if ( which %in% c("steepest", "flattest") ) {
        slp <- getcol("slope")
        keep <- keep & !is.na(slp)
    }
    if ( !any(keep) )
        return(segs[0, , drop=FALSE])

    idx <- which(keep)
    sel <- switch(which,
                  steepest = {
                      s <- slp[idx]
                      if ( absolute ) s <- abs(s)
                      idx[which.max(s)]
                  },
                  flattest = idx[which.min(abs(slp[idx]))],
                  first = idx[1],
                  last = idx[length(idx)],
                  longest = idx[which.max(segs$end[idx] - segs$start[idx])])
    segs[sel, , drop=FALSE]
}
