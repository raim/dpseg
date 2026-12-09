### DIAGNOSE NOISE PROPERTIES TO RECOMMEND A SCORE AND PENALTY

## pseudo-residuals from points m apart (Gasser et al. 1986); x sorted
pseudo_residuals <- function(x, y, m=1) {
    N <- length(y)
    i <- (m+1):(N-m)
    dx <- x[i+m] - x[i-m]
    a <- ifelse(dx > 0, (x[i+m] - x[i])/dx, 0.5)
    b <- 1 - a
    (a*y[i-m] + b*y[i+m] - y[i]) / sqrt(a^2 + b^2 + 1)
}

#' Diagnose the noise of the data, to choose a score and penalty.
#'
#' The \code{sse} score with \code{P="bic"} assumes that the noise
#' around the segments is independent and of the same size along the
#' data. \code{diagnoseNoise} checks both assumptions and recommends
#' a score type and a way to choose \code{P}. It changes nothing by
#' itself.
#'
#' Three properties are measured, all from the pseudo-residuals
#' (differences of each point from the line through its two
#' neighbors, Gasser et al. 1986), which are nearly free of the
#' signal:
#'
#' \itemize{
#' \item \emph{Changing noise:} the ratio of the 90\% and 10\%
#'     quantiles of the local noise variance,
#'     \code{\link{estimateNoise}(x, y, local=TRUE, k=k)}. For
#'     constant noise it is about 2 (scatter of the local estimates);
#'     above \code{het} the noise is considered not constant.
#' \item \emph{Noise vs. level and vs. position:} the rank correlation
#'     of the local noise variance with the signal level (a running
#'     median of \code{y}), the slope \code{b} of
#'     \eqn{\log \sigma^2_i = a + b\,\mathrm{level}_i}, and the partial
#'     rank correlation of the local noise with \code{x} given the
#'     level (reported only for changing noise, since local
#'     estimates fluctuate smoothly along x). If the noise follows the level, weights
#'     \code{exp(-b*y)} are a simple noise model; for log-transformed
#'     data with constant noise on the original scale (e.g. log OD),
#'     \eqn{b \approx -2}, i.e. weights proportional to the squared
#'     untransformed data.
#' \item \emph{Autocorrelation:} the variance ratio of
#'     pseudo-residuals from points 4 apart and from neighbors. For
#'     independent noise it is about 1, it grows if neighboring noise
#'     values are correlated (e.g. sequencing coverage, where each read
#'     covers several positions); above \code{acf} the noise is
#'     considered autocorrelated. The lag-1 autocorrelation of the
#'     pseudo-residuals is reported too; for independent noise it is
#'     \eqn{-2/3}.
#' }
#' @param x x-values, as for \code{\link{dpseg}}
#' @param y y-values
#' @param k window size for the local noise estimate and the running
#'     median of the level
#' @param het threshold of the quantile ratio for changing noise
#' @param acf threshold of the variance ratio for autocorrelation
#' @return Returns an object of class \code{dpsegNoise}, a list with
#'     the measures (\code{sigma2}, global noise variance;
#'     \code{ratio}, \code{rho.level}, \code{slope.level},
#'     \code{rho.x}, \code{vr}, \code{acf1}), the flags
#'     \code{changing}, \code{level}, \code{autocorrelated}, the
#'     recommended \code{type} and \code{penalty} ("bic" or "path"),
#'     and the local data (\code{x}, \code{level}, \code{s2}) for
#'     plotting.
#' @seealso \code{\link{estimateNoise}}, \code{\link{selectP}},
#'     \code{\link{penaltyPath}}
#' @references Gasser T, Sroka L, Jennen-Steinmetz C (1986).
#'     Residual variance and residual pattern in nonlinear
#'     regression. Biometrika 73(3), 625-633.
#'     \doi{10.1093/biomet/73.3.625}
#' @examples
#' ## log OD: noise decreases with the level
#' ok <- oddata$A2 > 0
#' dn <- diagnoseNoise(oddata$Time[ok], log(oddata$A2[ok]))
#' dn
#' plot(dn)
#' @export
diagnoseNoise <- function(x, y, k=51, het=4, acf=2) {
    if ( missing(x) ) x <- seq_along(y)
    if ( length(x)!=length(y) )
        stop("'x' and 'y' lengths differ")
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]
    y <- y[ok]
    o <- order(x)
    x <- x[o]
    y <- y[o]
    N <- length(y)
    if ( N < 20 )
        stop("at least 20 finite data points are required")
    k <- min(k, 2*floor((N-1)/2) - 1)
    if ( k %% 2 == 0 ) k <- k - 1

    s2 <- estimateNoise(x, y, local=TRUE, k=k)
    level <- stats::runmed(y, k, endrule="median")
    ratio <- unname(stats::quantile(s2, .9)/stats::quantile(s2, .1))
    ls2 <- log(s2)
    cr <- function(a, b, ...)
        if ( stats::sd(a) > 0 && stats::sd(b) > 0 ) cor(a, b, ...) else 0
    rho.level <- cr(ls2, level, method="spearman")
    slope.level <- if ( stats::var(level) > 0 )
                       unname(coef(lm(ls2 ~ level))[2]) else 0
    ## noise trend along x, given the level: partial rank correlation
    rs <- rank(ls2); rx <- rank(x); rl <- rank(level)
    rho.x <- cr(residuals(lm(rs ~ rl)), residuals(lm(rx ~ rl)))

    e1 <- pseudo_residuals(x, y, 1)
    e4 <- pseudo_residuals(x, y, 4)
    vr <- mad(e4)^2/mad(e1)^2
    acf1 <- cr(e1[-1], e1[-length(e1)])

    changing <- ratio > het
    bylevel <- changing && abs(rho.level) > 0.5
    autocor <- vr > acf

    res <- list(sigma2=mad(e1)^2, ratio=ratio, rho.level=rho.level,
                slope.level=slope.level, rho.x=rho.x, vr=vr, acf1=acf1,
                changing=changing, level=bylevel, autocorrelated=autocor,
                type=ifelse(changing, "wsse", "sse"),
                penalty=ifelse(autocor, "path", "bic"),
                k=k, het=het, acf=acf, N=N,
                data=data.frame(x=x, level=level, s2=s2))
    class(res) <- "dpsegNoise"
    res
}

#' @export
print.dpsegNoise <- function(x, ...) {
    f <- function(v) format(signif(v, 3))
    cat("Noise diagnosis of", x$N, "data points (window k =", x$k, ")\n")
    cat("  noise variance (global):          ", f(x$sigma2), "\n")
    cat("  local noise, 90%/10% quantiles:    ", f(x$ratio),
        if ( x$changing ) "-> changing" else "-> about constant", "\n")
    cat("  rank cor. with level:              ", f(x$rho.level),
        "  slope of log(noise) on level:", f(x$slope.level), "\n")
    if ( x$changing ) # local estimates fluctuate smoothly along x
        cat("  rank cor. with x, given level:     ", f(x$rho.x), "\n")
    cat("  variance ratio, lag 4 vs 1:        ", f(x$vr),
        if ( x$autocorrelated ) "-> autocorrelated" else
            "-> about independent", "\n")
    cat("  lag-1 autocor. of pseudo-residuals:", f(x$acf1),
        "(independent: -0.67)\n")
    cat("\nRecommendation:\n")
    if ( !x$changing )
        cat("* The noise is about constant: type=\"sse\".\n")
    else if ( x$level ) {
        cat("* The noise changes with the level of y: type=\"wsse\",",
            "with weights from a noise\n  model, e.g.",
            paste0("weights=exp(", f(-x$slope.level), "*y),"),
            "or the default local noise weights.")
        if ( x$slope.level < -1.5 && x$slope.level > -2.5 )
            cat("\n  The slope near -2 fits log-transformed data with",
                "constant noise on the\n  original scale: weights",
                "proportional to exp(y)^2.")
        cat("\n")
    } else
        cat("* The noise changes, but not clearly with the level of y:",
            "type=\"wsse\" with\n  the default local noise weights.\n")
    if ( x$autocorrelated )
        cat("* The noise is autocorrelated: P=\"bic\" will over-segment.",
            "Choose P or K\n  from penaltyPath(), or increase c in",
            "selectP().\n")
    else
        cat("* The noise is about independent: P=\"bic\" is a",
            "reasonable start.\n")
    invisible(x)
}

#' @export
plot.dpsegNoise <- function(x, ...) {
    d <- x$data
    old <- graphics::par(mfrow=c(1,2))
    on.exit(graphics::par(old))
    plot(d$level, d$s2, log="y", xlab="level (running median of y)",
         ylab="local noise variance", ...)
    graphics::abline(h=x$sigma2, lty=2)
    plot(d$x, d$s2, log="y", xlab="x", ylab="local noise variance",
         type="l", ...)
    graphics::abline(h=x$sigma2, lty=2)
    invisible(x)
}
