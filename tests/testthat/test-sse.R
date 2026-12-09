## type = "sse": residual sum of squares score (0.2.0)

sse_matrix <- function(x, y) {
    N <- length(y)
    M <- matrix(NA_real_, N, N)
    for (i in 1:(N - 1)) for (j in (i + 1):N)
        M[i, j] <- -sum(stats::residuals(stats::lm(y[i:j] ~ x[i:j]))^2)
    M
}

test_that("sse equals -var * (n-1) and the stored SCR matches lm()", {
    d <- sim_xy()
    s <- dpseg(d$x, d$y, type = "sse", P = 1, store.matrix = TRUE, verb = 0)
    v <- dpseg(d$x, d$y, type = "var", P = 1, store.matrix = TRUE, verb = 0)
    n <- outer(seq_along(d$x), seq_along(d$x), function(i, j) j - i + 1)
    expect_equal(s$SCR, v$SCR * (n - 1))
    expect_equal(s$SCR[5, 30],
                 -sum(stats::residuals(stats::lm(d$y[5:30] ~ d$x[5:30]))^2))
})

test_that("sse gives the same segments as a precomputed -SSE matrix", {
    d <- sim_xy()
    M <- sse_matrix(d$x, d$y)
    for (jumps in c(FALSE, TRUE))
        for (P in c(0.5, 2, 10)) {
            s <- dpseg(d$x, d$y, type = "sse", P = P, jumps = jumps, verb = 0)
            m <- dpseg(y = M, P = P, jumps = jumps, verb = 0)
            expect_identical(s$segments$end, m$segments$end,
                             label = paste("jumps", jumps, "P", P))
            expect_identical(s$segments$start, m$segments$start)
        }
})

test_that("sse with jumps=TRUE equals strucchange::breakpoints", {
    skip_if_not_installed("strucchange")
    x <- od_x()
    y <- od_y()
    ok <- is.finite(y)
    x <- x[ok]
    y <- y[ok]
    for (P in c(1e-3, 1e-2, 0.1)) {
        s <- dpseg(x, y, type = "sse", jumps = TRUE, P = P, minl = 5, verb = 0)
        K <- nrow(s$segments)
        bpf <- strucchange::breakpoints(y ~ x, h = 5, breaks = K - 1)
        bp <- strucchange::breakpoints(bpf, breaks = K - 1)$breakpoints
        expect_equal(head(s$segments$end, -1), bp, label = paste("P", P))
    }
    for (K in 2:6) {
        s <- dpseg(x, y, type = "sse", jumps = TRUE, K = K, minl = 4, verb = 0)
        bpf <- strucchange::breakpoints(y ~ x, h = 4, breaks = K - 1)
        bp <- strucchange::breakpoints(bpf, breaks = K - 1)$breakpoints
        expect_equal(head(s$segments$end, -1), bp, label = paste("K", K))
        expect_equal(-s$score,
                     unname(summary(bpf)$RSS["RSS", as.character(K - 1)]))
    }
})

test_that("R recursions know the sse score", {
    d <- sim_xy()
    for (jumps in 0:1) {
        r <- dpseg:::recursion_linreg(d$x, d$y, maxl = 60, jumps = jumps,
                                      P = 1, type = "sse")
        g <- dpseg:::recursion_generic(d$x, d$y, maxl = 60, jumps = jumps,
                                       P = 1, type = "sse")
        c <- dpseg:::recursion_linreg_c(d$x, d$y, maxl = 60, jumps = jumps,
                                        P = 1, type = "sse")
        expect_equal(r$S, c$S)
        expect_equal(g$S, c$S)
        expect_equal(as.numeric(r$imax), as.numeric(c$imax))
    }
})
