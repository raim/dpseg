## type = "wsse": weighted residual sum of squares, and local noise (0.2.0)

wsse_matrix <- function(x, y, w) {
    N <- length(y)
    M <- matrix(NA_real_, N, N)
    for (i in 1:(N - 1)) for (j in (i + 1):N) {
        ww <- w[i:j]
        M[i, j] <- -sum(ww * stats::residuals(
            stats::lm(y[i:j] ~ x[i:j], weights = ww))^2)
    }
    M
}

test_that("wsse with unit weights equals sse", {
    d <- sim_xy()
    for (jumps in c(FALSE, TRUE)) {
        s <- dpseg(d$x, d$y, type = "sse", P = 2, jumps = jumps, verb = 0)
        w <- dpseg(d$x, d$y, type = "wsse", weights = rep(1, 60), P = 2,
                   jumps = jumps, verb = 0)
        expect_identical(w$segments$end, s$segments$end)
        expect_equal(w$segments$slope, s$segments$slope)
        expect_equal(w$segments$intercept, s$segments$intercept)
        expect_equal(w$S, s$S)
    }
})

test_that("wsse equals a precomputed weighted lm() score matrix", {
    d <- sim_xy()
    set.seed(2)
    w <- stats::runif(60, 0.2, 5)
    M <- wsse_matrix(d$x, d$y, w)
    s <- dpseg(d$x, d$y, weights = w, P = 3, store.matrix = TRUE, verb = 0)
    expect_equal(s$parameters$type, "wsse")
    ok <- !is.na(s$SCR) & upper.tri(M)
    expect_equal(s$SCR[ok], M[ok])
    for (jumps in c(FALSE, TRUE)) {
        s <- dpseg(d$x, d$y, weights = w, P = 3, jumps = jumps, verb = 0)
        m <- dpseg(y = M, P = 3, jumps = jumps, verb = 0)
        expect_identical(s$segments$end, m$segments$end)
        ## slopes of the weighted regression
        k <- 2
        rng <- s$segments$start[k]:s$segments$end[k]
        fit <- stats::lm(d$y[rng] ~ d$x[rng], weights = w[rng])
        expect_equal(s$segments$slope[k], unname(stats::coef(fit)[2]))
        expect_equal(s$segments$intercept[k], unname(stats::coef(fit)[1]))
        ## K mode agrees
        k <- dpseg(d$x, d$y, weights = w, K = nrow(s$segments),
                   jumps = jumps, verb = 0)
        expect_identical(k$segments$end, s$segments$end)
        expect_equal(k$segments$slope, s$segments$slope)
        expect_equal(k$segments$var, s$segments$var)
    }
})

test_that("weights: checks, NA handling and the default local weights", {
    d <- sim_xy()
    expect_error(dpseg(d$x, d$y, weights = 1:3, verb = 0), "as long as")
    expect_error(dpseg(d$x, d$y, weights = c(0, rep(1, 59)), verb = 0),
                 "positive")
    expect_warning(dpseg(d$x, d$y, weights = rep(1, 60), type = "var",
                         verb = 0), "only used")
    y <- d$y
    y[5] <- NA
    w <- rep(1, 60)
    w[5] <- NA # ignored, y is NA there
    expect_warning(s <- dpseg(d$x, y, weights = w, P = 2, verb = 0),
                   "removing 1")
    expect_true(is.na(s$weights[5]))
    s <- dpseg(d$x, d$y, type = "wsse", P = 10, verb = 0)
    expect_equal(s$weights, 1 / estimateNoise(d$x, d$y, local = TRUE))
})

test_that("estimateNoise(local=TRUE) follows a changing noise level", {
    set.seed(1)
    x <- 1:600
    sd <- ifelse(x <= 300, 2, 0.2)
    y <- 1 + 0.05 * x + stats::rnorm(600, sd = sd)
    s2 <- estimateNoise(x, y, local = TRUE)
    expect_length(s2, 600)
    expect_equal(median(s2[1:280]), 4, tolerance = 0.25)
    expect_equal(median(s2[320:600]), 0.04, tolerance = 0.25)
    ## weighted pseudo-residuals: about 1 for weights 1/sigma^2
    expect_equal(estimateNoise(x, y, weights = 1 / sd^2), 1, tolerance = 0.1)
    yy <- y
    yy[10] <- NA
    expect_true(is.na(estimateNoise(x, yy, local = TRUE)[10]))
    expect_error(estimateNoise(x, y, method = "spline", local = TRUE))
})

test_that("P='bic' with wsse handles a changing noise level", {
    ## 3 segments, noise 10x larger in the first one
    Ks <- sapply(1:20, function(seed) {
        set.seed(seed)
        x <- 1:300
        y <- c(0.3 * x[1:100], 30 - 0.1 * (x[101:200] - 100),
               20 + 0.2 * (x[201:300] - 200)) +
            stats::rnorm(300, sd = rep(c(3, 0.3, 0.3), each = 100))
        c(sse = nrow(dpseg(x, y, P = "bic", jumps = TRUE, verb = 0)$segments),
          wsse = nrow(dpseg(x, y, P = "bic", type = "wsse", jumps = TRUE,
                            verb = 0)$segments))
    })
    expect_gte(mean(Ks["wsse", ] == 3), 0.8)
    expect_gt(mean(Ks["sse", ]), mean(Ks["wsse", ]))
    ## selectP for wsse: sigma2 about 1
    set.seed(1)
    x <- 1:300
    y <- 0.1 * x + stats::rnorm(300, sd = rep(c(3, 0.3), each = 150))
    P <- selectP(x, y, type = "wsse")
    expect_equal(attr(P, "sigma2"), 1, tolerance = 0.3)
})

test_that("penaltyPath with wsse", {
    d <- sim_xy()
    set.seed(2)
    w <- stats::runif(60, 0.2, 5)
    pp <- penaltyPath(d$x, d$y, type = "wsse", weights = w, jumps = TRUE)
    i <- which(pp$path$K == 3)
    k <- dpseg(d$x, d$y, weights = w, K = 3, jumps = TRUE, verb = 0)
    expect_equal(pp$path$score[i], k$score)
})
