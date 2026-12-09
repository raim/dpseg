## estimateNoise(), selectP(), P = "bic", penaltyPath() (0.2.0)

sim3 <- function(seed, sd = 1) {
    set.seed(seed)
    x <- 1:150
    y <- c(0.3 * x[1:50], 25 - 0.2 * (x[51:100] - 50),
           5 + 0.4 * (x[101:150] - 100)) + stats::rnorm(150, sd = sd)
    list(x = x, y = y)
}

test_that("estimateNoise recovers the noise variance", {
    set.seed(1)
    x <- sort(stats::runif(2000, 0, 100)) # unequal spacing
    y <- 3 + 0.5 * x + stats::rnorm(2000, sd = 2)
    expect_equal(estimateNoise(x, y), 4, tolerance = 0.1)
    expect_equal(estimateNoise(x, y, method = "diff"), 4, tolerance = 0.1)
    ## robust to a few large jumps
    y2 <- y + 50 * (x > 30) - 80 * (x > 70)
    expect_equal(estimateNoise(x, y2), 4, tolerance = 0.1)
    expect_gt(estimateNoise(x, y2, method = "diff"), 5)
    ## equispaced: half the second differences
    yy <- y[1:10]
    e <- (yy[1:8] + yy[3:10]) / 2 - yy[2:9]
    expect_equal(estimateNoise(1:10, yy, method = "diff"), mean(e^2 / 1.5))
    expect_equal(estimateNoise(x = od_x(), y = od_y(), method = "spline"),
                 estimateP(x = od_x(), y = od_y()))
})

test_that("selectP: BIC rule, floor and type check", {
    d <- sim3(1)
    P <- selectP(d$x, d$y)
    expect_equal(as.numeric(P),
                 3 * estimateNoise(d$x, d$y) * log(150))
    expect_equal(attr(P, "N"), 150)
    expect_equal(as.numeric(selectP(d$x, d$y, c = 2, sigma2 = 1)),
                 2 * log(150))
    expect_error(selectP(d$x, d$y, type = "var"), "requires type")
    ## noise-free line: P stays positive, one segment
    x <- 1:50
    P0 <- selectP(x, 2 * x)
    expect_gt(as.numeric(P0), 0)
    expect_equal(nrow(dpseg(x, 2 * x + 1, P = "bic", verb = 0)$segments), 1)
})

test_that("P = 'bic' equals the numeric selectP() and finds 3 segments", {
    d <- sim3(2)
    b <- dpseg(d$x, d$y, P = "bic", jumps = TRUE, verb = 0)
    n <- dpseg(d$x, d$y, type = "sse", jumps = TRUE,
               P = as.numeric(selectP(d$x, d$y)), verb = 0)
    expect_identical(b$segments, n$segments)
    expect_equal(b$parameters$type, "sse")
    expect_equal(b$parameters$P, as.numeric(selectP(d$x, d$y)))
    Ks <- sapply(1:20, function(s) {
        d <- sim3(s)
        nrow(dpseg(d$x, d$y, P = "bic", jumps = TRUE, verb = 0)$segments)
    })
    expect_gte(mean(Ks == 3), 0.85)
    expect_error(dpseg(d$x, d$y, P = "bic", type = "var", verb = 0),
                 "requires type")
    expect_error(dpseg(d$x, d$y, P = "aic", verb = 0))
    expect_error(dpseg(y = matrix(0, 5, 5), P = "bic", verb = 0), "needs x/y")
})

test_that("penaltyPath finds every segmentation of a P grid", {
    d <- sim3(3)
    pp <- penaltyPath(d$x, d$y, type = "sse", jumps = TRUE)
    expect_s3_class(pp, "dpsegPath")
    path <- pp$path
    expect_true(all(diff(path$K) < 0))
    expect_equal(path$P.max[-nrow(path)], path$P.min[-1])
    expect_equal(tail(path$K, 1), 1)
    ## stay inside the path: exp(log(P)) can round above P.max (macOS libm)
    grid <- exp(seq(log(0.05), log(max(path$P.max)), length.out = 150))
    grid <- pmin(grid, max(path$P.max))
    for (p in grid) {
        k <- nrow(dpseg(d$x, d$y, type = "sse", jumps = TRUE, P = p,
                        verb = 0)$segments)
        r <- which(p >= path$P.min & p <= path$P.max)
        expect_true(k %in% path$K[r], label = paste("P", p))
    }
    ## the score is the sum of segment scores (-SSE)
    i <- which(path$K == 3)
    s <- dpseg(d$x, d$y, type = "sse", jumps = TRUE, K = 3, verb = 0)
    expect_equal(path$score[i], s$score)
    expect_identical(pp$segments[[i]]$end, s$segments$end)
    ## matrix input requires a P range; plot and print work
    expect_error(penaltyPath(y = matrix(0, 3, 3)), "range of penalties")
    expect_output(print(pp), "distinct segmentations")
    grDevices::pdf(NULL)
    expect_silent(plot(pp, mark = 3))
    grDevices::dev.off()
})

test_that("penaltyPath with type var and negative P", {
    pv <- penaltyPath(x = od_x(), y = od_y(), P = c(-1e-3, 1e-3))
    expect_true(all(diff(pv$path$K) < 0))
    expect_equal(pv$path$P.min[1], -1e-3)
})
