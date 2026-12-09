### PENALTY SELECTION: NOISE ESTIMATION, BIC RULE, PENALTY PATH

#' Estimate the noise variance of x/y data.
#'
#' Estimates the variance \eqn{\sigma^2} of the noise around a smooth
#' (e.g. piecewise linear) trend, to choose the penalty P of
#' \code{\link{dpseg}} (see \code{\link{selectP}}). The default method
#' uses the pseudo-residuals of Gasser, Sroka and Jennen-Steinmetz
#' (1986), which remove any local linear trend, and their median
#' absolute deviation, which makes the estimate robust to
#' break-points, jumps and outliers.
#'
#' Each inner point \eqn{i} is compared with the straight line through
#' its two neighbours, \eqn{e_i = a_i y_{i-1} + b_i y_{i+1} - y_i}, with
#' \eqn{a_i = (x_{i+1}-x_i)/(x_{i+1}-x_{i-1})} and \eqn{b_i = 1-a_i}
#' (\eqn{a_i=b_i=1/2} for equispaced x, where \eqn{e_i} is half the
#' second difference). For independent noise of variance
#' \eqn{\sigma^2}, \eqn{Var(e_i) = (a_i^2+b_i^2+1)\sigma^2}, so
#' \eqn{\epsilon_i = e_i / \sqrt{a_i^2+b_i^2+1}} has variance
#' \eqn{\sigma^2}. The methods are:
#' \describe{
#' \item{"mad":}{\eqn{\sigma^2 = mad(\epsilon)^2}, with R's
#'     \code{\link[stats]{mad}} (scaled to estimate the standard
#'     deviation of normal data); robust (default);}
#' \item{"diff":}{\eqn{\sigma^2 = mean(\epsilon^2)}, the estimator of
#'     Gasser et al. (1986); not robust to jumps and outliers;}
#' \item{"spline":}{the variance of the residuals of a
#'     \code{\link[stats]{smooth.spline}}, the same value as
#'     \code{\link{estimateP}}; this can underestimate the noise when
#'     the spline follows it.}
#' }
#' All estimates assume independent noise. For autocorrelated data,
#' e.g. random-walk-like series, the differences are small and the
#' noise is underestimated.
#'
#' All methods return one value for the whole series. If the noise
#' level changes along the series, e.g. for log-transformed optical
#' densities or counts, where noise of constant size on the original
#' scale becomes large at low values, the estimate reflects the
#' majority of the data, and segments in the noisier parts are judged
#' against too small a noise level (see \code{\link{selectP}}).
#' @param x x-values, generated as \code{1:length(y)} if missing
#' @param y y-values; NA and infinite values are removed
#' @param method "mad", "diff" or "spline", see Details
#' @param local if \code{TRUE}, return a local noise variance for each
#'     data point, estimated from the \code{k} nearest pseudo-residuals
#'     (a rolling window; shorter at the ends), e.g. for weights of the
#'     score \code{type="wsse"} of \code{\link{dpseg}}. Method "diff"
#'     is the mean of \eqn{\epsilon_i^2} in the window; method "mad" is
#'     a robust version: \eqn{\epsilon_i^2} are clipped at 9 times a
#'     local median-based estimate before averaging, with a correction
#'     for the clipping (for normal noise). A local median absolute
#'     deviation itself varies too much between windows for use as
#'     weights.
#' @param k window size (number of pseudo-residuals) for \code{local=TRUE}
#' @param weights optional weights; the pseudo-residuals are multiplied
#'     by \code{sqrt(weights)} before estimation, so that for weights
#'     \eqn{w_i = 1/\sigma_i^2} the result is about 1; used by
#'     \code{\link{selectP}} for \code{type="wsse"}
#' @param floor with \code{local=TRUE}, local variances are at least
#'     \code{floor} times the variance of \code{y} (or \code{floor}
#'     if that is 0), to avoid infinite weights
#' @param ... further arguments to \code{\link[stats]{smooth.spline}}
#'     (method "spline")
#' @return Returns the estimated noise variance \eqn{\sigma^2}, or,
#'     with \code{local=TRUE}, a vector of local noise variances, one
#'     per data point (\code{NA} for NA or infinite values).
#' @references Gasser T, Sroka L, Jennen-Steinmetz C (1986). Residual
#'     variance and residual pattern in nonlinear regression.
#'     Biometrika 73(3):625-633. \doi{10.1093/biomet/73.3.625}
#' @examples
#' set.seed(1)
#' x <- 1:200
#' y <- c(x[1:100]*0.1, 10 - (x[101:200]-100)*0.05) + rnorm(200, sd=0.5)
#' estimateNoise(x, y) # true value: 0.25
#' estimateNoise(x, y, method="diff")
#'
#' ## noise that changes along x: local estimates
#' y2 <- 2 + 0.1*x + rnorm(200, sd=ifelse(x < 100, 2, 0.2))
#' s2 <- estimateNoise(x, y2, local=TRUE)
#' plot(x, s2, log="y", type="l")
#' @export
estimateNoise <- function(x, y, method=c("mad", "diff", "spline"),
                          local=FALSE, k=51, weights, floor=1e-8, ...) {
    method <- match.arg(method)
    if ( missing(x) ) x <- seq_along(y)
    if ( length(x)!=length(y) )
        stop("'x' and 'y' lengths differ")
    if ( !missing(weights) && length(weights)!=length(y) )
        stop("'weights' and 'y' lengths differ")
    rm <- !is.finite(y) | !is.finite(x)
    idx <- which(!rm)
    x <- x[!rm]
    y <- y[!rm]
    if ( !missing(weights) ) weights <- weights[!rm]
    o <- order(x)
    x <- x[o]
    y <- y[o]
    idx <- idx[o]
    if ( !missing(weights) ) weights <- weights[o]
    N <- length(y)
    if ( N < 3 )
        stop("at least 3 finite data points are required")

    if ( method=="spline" ) {
        if ( local || !missing(weights) )
            stop("method \"spline\" supports neither 'local' nor 'weights'")
        ys <- predict(smooth.spline(x, y, ...), x=x)$y
        return(var(ys - y))
    }

    ## pseudo-residuals (Gasser et al. 1986)
    i <- 2:(N-1)
    dx <- x[i+1] - x[i-1]
    a <- ifelse(dx > 0, (x[i+1] - x[i])/dx, 0.5)
    b <- 1 - a
    eps <- (a*y[i-1] + b*y[i+1] - y[i]) / sqrt(a^2 + b^2 + 1)
    if ( !missing(weights) )
        eps <- eps * sqrt(weights[i])

    if ( !local ) {
        if ( method=="mad" ) return(mad(eps)^2)
        else return(mean(eps^2))
    }

    ## local: windows of k pseudo-residuals around each data point
    h <- max(1, floor((k-1)/2))
    M <- length(eps)
    win <- function(p) { m <- p - 1; max(1, m-h):min(M, m+h) }
    e2 <- eps^2
    if ( method=="mad" ) {
        ## robust: clip at cap times a median-based local variance, then
        ## average; E[min(X, cap)] for X ~ chi^2_1 corrects the bias
        cap <- 9
        med <- vapply(seq_len(N), function(p) median(e2[win(p)]), 1) /
            qchisq(.5, 1)
        cf <- pchisq(cap, 3) + cap * (1 - pchisq(cap, 1))
        s2 <- vapply(seq_len(N), function(p) {
            w <- win(p)
            mean(pmin(e2[w], cap * med[p]))
        }, 1) / cf
    } else
        s2 <- vapply(seq_len(N), function(p) mean(e2[win(p)]), 1)
    minsig <- floor * var(y)
    if ( !is.finite(minsig) || minsig <= 0 ) minsig <- floor
    s2 <- pmax(s2, minsig)
    res <- rep(NA_real_, length(rm))
    res[idx] <- s2
    res
}

#' Select the penalty P from the data.
#'
#' Calculates the break-point penalty \code{P} for
#' \code{\link{dpseg}} by a rule. Currently the only rule is
#' \code{method="bic"}, for the residual sum of squares score
#' (\code{type="sse"}): \deqn{P = c \sigma^2 \log(N)} where
#' \eqn{\sigma^2} is the noise variance (from
#' \code{\link{estimateNoise}} by default) and \eqn{N} the number of
#' data points. For independent Gaussian noise of known variance,
#' \eqn{-2\log L = SSE/\sigma^2 + const}, and the Bayesian information
#' criterion (BIC) charges \eqn{\log(N)} per parameter; multiplied by
#' \eqn{\sigma^2} this is \eqn{SSE + \sigma^2\log(N)} per parameter.
#' Each additional segment adds an intercept, a slope and a
#' break-point, hence the default \code{c=3}. \code{dpseg(x, y,
#' P="bic")} uses this function with its defaults.
#'
#' The rule assumes independent noise around the lines. For
#' autocorrelated data (e.g. random-walk-like series) there are far
#' fewer independent data points than \eqn{N}, and the rule
#' over-segments; such data can need much larger \code{c}. Inspect
#' the choice with \code{\link{penaltyPath}}.
#'
#' The rule also assumes that the noise level is the same along the
#' series. This is often not the case for transformed data: for
#' \code{y=log(OD)} of a growth curve, measurement noise of constant
#' size in OD is much larger on the log scale at low OD, early in the
#' curve. The single \eqn{\sigma^2} then reflects the low-noise part,
#' and the noisy part is split into many short segments. Pass a
#' noise level suitable for the part of interest,
#' \code{P=selectP(x, y, sigma2=...)}, e.g. \code{estimateNoise()} of
#' that part, and compare the choice with \code{\link{penaltyPath}};
#' or use the weighted score \code{type="wsse"} of \code{\link{dpseg}},
#' which weights each data point by its local noise level.
#'
#' A noise variance of 0 (noise-free data) would give \eqn{P=0} and
#' allow arbitrary break-points in straight lines; therefore
#' \eqn{\sigma^2} is at least \code{floor} times the variance of
#' \code{y} (or \code{floor} if that is 0).
#' @param x x-values, generated as \code{1:length(y)} if missing
#' @param y y-values; NA and infinite values are not counted in N
#' @param method rule for the penalty, currently only "bic"
#' @param type score type used in \code{\link{dpseg}}; the "bic" rule
#'     requires "sse" or "wsse", since the other scores do not grow
#'     with the segment length
#' @param c factor of the rule, the number of parameters per segment
#' @param sigma2 noise variance; by default estimated by
#'     \code{\link{estimateNoise}(x, y)}
#' @param floor minimal \code{sigma2}, relative to \code{var(y)}
#' @param weights for \code{type="wsse"}: the weights used in
#'     \code{\link{dpseg}}, by default \code{1/estimateNoise(x, y,
#'     local=TRUE)}; \code{sigma2} is then estimated from the weighted
#'     pseudo-residuals (\code{estimateNoise(x, y, weights=weights)}),
#'     about 1 for weights \eqn{1/\sigma_i^2}.
#' @return Returns the penalty P, a single number, with attributes
#'     \code{method}, \code{c}, \code{sigma2} and \code{N}.
#' @examples
#' set.seed(1)
#' x <- 1:200
#' y <- c(x[1:100]*0.1, 10 - (x[101:200]-100)*0.05) + rnorm(200, sd=0.5)
#' P <- selectP(x, y)
#' P
#' segs <- dpseg(x, y, type="sse", P=P, verb=0)
#' ## the same:
#' segs <- dpseg(x, y, P="bic", verb=0)
#' plot(segs)
#' @export
selectP <- function(x, y, method=c("bic"), type="sse", c=3, sigma2,
                    floor=1e-8, weights) {
    method <- match.arg(method)
    if ( missing(x) ) x <- seq_along(y)
    if ( method=="bic" && !type %in% c("sse", "wsse") )
        stop("P=\"bic\" requires type=\"sse\" or \"wsse\": the score \"",
             type, "\" does not grow with segment length")
    ok <- is.finite(y) & is.finite(x)
    N <- sum(ok)
    if ( type=="wsse" ) {
        if ( missing(weights) )
            weights <- 1/estimateNoise(x, y, local=TRUE)
        if ( missing(sigma2) )
            sigma2 <- estimateNoise(x, y, weights=weights)
    }
    if ( missing(sigma2) )
        sigma2 <- estimateNoise(x[ok], y[ok])
    minsig <- floor * var(y[ok])
    if ( !is.finite(minsig) || minsig <= 0 ) minsig <- floor
    sigma2 <- max(sigma2, minsig)
    P <- c * sigma2 * log(N)
    attr(P, "method") <- method
    attr(P, "c") <- c
    attr(P, "sigma2") <- sigma2
    attr(P, "N") <- N
    P
}

#' Penalty path: all segmentations over a range of penalties.
#'
#' Finds all distinct optimal segmentations of \code{\link{dpseg}} for
#' penalties \code{P} in a range, with the CROPS algorithm ("changepoints
#' for a range of penalties", Haynes et al. 2017). The total
#' score of a segmentation with \eqn{K} segments is \eqn{Q - K P},
#' where \eqn{Q} is the sum of segment scores; each segmentation is
#' optimal on an interval of P, and the intervals are found with
#' about \eqn{2M} runs of \code{dpseg} for \eqn{M} distinct
#' segmentations, instead of a fine grid of P values as in
#' \code{\link{scanP}}. Only segmentations that are optimal for
#' some P are found: a number of segments that is never optimal is
#' skipped (use \code{dpseg(..., K=)} for these).
#'
#' The plot method shows the number of segments against P, and the
#' (unpenalized) score Q against the number of segments: a kink
#' ("elbow") in the latter, where further segments improve the score
#' only a little, marks a good choice.
#' @param x x-values, generated as \code{1:length(y)} if missing, or
#'     not used when \code{y} is a score matrix
#' @param y y-values or a score matrix (see \code{\link{dpseg}})
#' @param P range of penalties, \code{c(Pmin, Pmax)}. By default from
#'     0 to the penalty above which one segment is optimal (for the
#'     built-in scores, which are at most 0); required for score
#'     matrices.
#' @param type score type, see \code{\link{dpseg}}
#' @param weights weights for \code{type="wsse"}, see \code{\link{dpseg}}
#' @param tol stop splitting P intervals narrower than \code{tol}
#' @param maxrun maximal number of \code{dpseg} runs
#' @param verb print progress messages
#' @param ... further arguments to \code{\link{dpseg}}, e.g.
#'     \code{minl}, \code{maxl}, \code{jumps}
#' @return Returns an object of class \code{dpsegPath}, a list with
#'     \describe{
#'     \item{path:}{a \code{data.frame} with one row per distinct
#'         segmentation, ordered by decreasing number of segments:
#'         \code{P.min} and \code{P.max}, the range of P where it is
#'         optimal; \code{K}, the number of segments; and
#'         \code{score}, the sum of segment scores \eqn{Q}.}
#'     \item{segments:}{a list of the segment tables (\code{start},
#'         \code{end}, \code{x1}, \code{x2}) for each row of \code{path}.}
#'     \item{parameters:}{the score type and P range.}
#'     }
#' @references Haynes K, Eckley IA, Fearnhead P (2017). Computationally
#'     efficient changepoint detection for a range of penalties. Journal
#'     of Computational and Graphical Statistics 26(1):134-143.
#'     \doi{10.1080/10618600.2015.1116445}
#' @examples
#' set.seed(1)
#' x <- 1:200
#' y <- c(x[1:100]*0.1, 10 - (x[101:200]-100)*0.05,
#'        5 + (x[1:50])*0.2)[1:200] + rnorm(200, sd=0.5)
#' pp <- penaltyPath(x, y, type="sse", P=c(1, 500), jumps=TRUE)
#' pp
#' plot(pp)
#' @export
penaltyPath <- function(x, y, P, type="var", weights=NULL, tol=1e-9,
                        maxrun=1000, verb=0, ...) {

    is.mat <- "matrix" %in% class(y)
    if ( is.mat ) {
        type <- "matrix"
        if ( missing(P) )
            stop("give the range of penalties 'P' for a score matrix")
        x <- seq_len(nrow(y))
    } else {
        type <- match.arg(type, c("var", "sse", "wsse", "cor", "r2"))
        if ( missing(x) ) x <- seq_along(y)
        if ( type=="wsse" && is.null(weights) )
            weights <- 1/estimateNoise(x, y, local=TRUE)
    }

    nrun <- 0
    run <- function(p) {
        nrun <<- nrun + 1
        if ( nrun > maxrun )
            stop("more than ", maxrun, " runs of dpseg; increase `maxrun`")
        if ( is.mat )
            seg <- dpseg(y=y, P=p, verb=0, ...)
        else
            seg <- dpseg(x=x, y=y, P=p, type=type, verb=0,
                         store.values=FALSE, weights=weights, ...)
        segs <- seg$segments[, c("start","end","x1","x2")]
        list(P=p, K=nrow(segs),
             score=sum(segment_scores(x, y, segs, type=type,
                                      weights=weights)),
             segments=segs)
    }

    if ( missing(P) ) {
        ## one segment is optimal above the gain of any finer segmentation,
        ## which is at most -score(one segment) for scores <= 0
        one <- segment_scores(x, y, cbind(start=1, end=length(x)),
                              type=type, weights=weights)
        if ( !is.finite(one) )
            stop("can not determine a default P range, give 'P'")
        P <- c(0, max(-one, tol) * (1 + 1e-6))
    }
    if ( length(P)!=2 || !all(is.finite(P)) || P[1] >= P[2] )
        stop("'P' must be a range c(Pmin, Pmax) with Pmin < Pmax")

    ## CROPS
    res <- list()
    key <- function(r) paste(r$segments$end, collapse=",")
    add <- function(r) res[[key(r)]] <<- r
    lo <- run(P[1])
    hi <- run(P[2])
    add(lo)
    add(hi)
    queue <- list(list(lo, hi))
    while ( length(queue) > 0 ) {
        pr <- queue[[1]]
        queue <- queue[-1]
        a <- pr[[1]] # lower P, more segments
        b <- pr[[2]]
        if ( a$K <= b$K + 0 || key(a)==key(b) ) next
        ## a and b are equally good at
        pm <- (a$score - b$score) / (a$K - b$K)
        if ( a$K == b$K + 1 || pm <= a$P + tol || pm >= b$P - tol )
            next
        m <- run(pm)
        if ( verb>0 ) cat(".")
        ## a new segmentation is strictly better at pm than a and b
        val <- function(r) r$score - r$K*pm
        if ( key(m) %in% c(key(a), key(b)) ||
             val(m) <= max(val(a), val(b)) + tol*max(1, abs(val(m))) )
            next
        add(m)
        queue <- c(queue, list(list(a, m), list(m, b)))
    }
    if ( verb>0 ) cat("\n")

    ## order by number of segments and calculate P intervals; keep only
    ## segmentations that are optimal on an interval (lower hull)
    K <- vapply(res, function(r) r$K, 1)
    Q <- vapply(res, function(r) r$score, 1)
    res <- res[order(-K, -Q)]
    res <- res[!duplicated(vapply(res, function(r) r$K, 1))]
    ## remove points not on the hull
    repeat {
        n <- length(res)
        if ( n < 3 ) break
        K <- vapply(res, function(r) r$K, 1)
        Q <- vapply(res, function(r) r$score, 1)
        brk <- (Q[-n] - Q[-1]) / (K[-n] - K[-1])
        bad <- which(diff(brk) <= 0) + 1
        if ( length(bad)==0 ) break
        res <- res[-bad[1]]
    }
    n <- length(res)
    K <- vapply(res, function(r) r$K, 1)
    Q <- vapply(res, function(r) r$score, 1)
    brk <- if ( n > 1 ) (Q[-n] - Q[-1]) / (K[-n] - K[-1]) else numeric(0)
    path <- data.frame(P.min = c(P[1], brk),
                       P.max = c(brk, P[2]),
                       K = K, score = Q)
    rownames(path) <- NULL
    out <- list(path=path,
                segments=unname(lapply(res, function(r) r$segments)),
                parameters=list(type=type, P=P, runs=nrun))
    class(out) <- "dpsegPath"
    out
}

#' Print method for \code{\link{penaltyPath}} results.
#' @param x result object of \code{\link{penaltyPath}}
#' @param ... further arguments to \code{\link{print.data.frame}}
#' @export
print.dpsegPath <- function(x, ...) {
    cat(paste0("\nPenalty path of dpseg (score type \"",
               x$parameters$type, "\"): ", nrow(x$path),
               " distinct segmentations for P in [",
               format(x$parameters$P[1]), ", ",
               format(x$parameters$P[2]), "]\n\n"))
    print(x$path, ...)
    invisible(x)
}

#' Plot method for \code{\link{penaltyPath}} results.
#'
#' Plots the number of segments against the penalty P (left) and the
#' sum of segment scores against the number of segments (right), to
#' choose P or the number of segments, e.g. at a kink ("elbow") of
#' the right plot.
#' @param x result object of \code{\link{penaltyPath}}
#' @param which which plots to show: 1, the number of segments
#'     against P, and/or 2, the score against the number of segments
#' @param mark optional number of segments to mark in both plots
#' @param log.P use a logarithmic P axis (only for positive P)
#' @param ... further arguments to \code{\link{plot}}
#' @return Silently returns the \code{path} table.
#' @export
plot.dpsegPath <- function(x, which=1:2, mark, log.P=FALSE, ...) {
    path <- x$path
    if ( length(which) > 1 ) {
        opar <- par(mfrow=c(1, length(which)))
        on.exit(par(opar))
    }
    if ( 1 %in% which ) {
        lg <- ifelse(log.P && all(path$P.min > 0), "x", "")
        plot(range(c(path$P.min, path$P.max)), range(path$K), type="n",
             xlab="penalty P", ylab="number of segments", log=lg, ...)
        graphics::segments(x0=path$P.min, x1=path$P.max, y0=path$K, lwd=2)
        points(path$P.min[-1], path$K[-1], pch=19, cex=.5)
        if ( !missing(mark) )
            graphics::segments(x0=path$P.min[path$K==mark],
                               x1=path$P.max[path$K==mark],
                               y0=mark, col=2, lwd=4)
    }
    if ( 2 %in% which ) {
        plot(path$K, path$score, type="b", pch=19, cex=.7,
             xlab="number of segments", ylab="score (sum over segments)", ...)
        if ( !missing(mark) )
            points(mark, path$score[path$K==mark], col=2, cex=2, lwd=2)
    }
    invisible(path)
}
