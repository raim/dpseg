## dpseg(..., K=): exactly K segments (0.2.0)

test_that("K gives the same segmentation as a penalty with that many segments", {
    d <- sim_xy()
    for (type in c("var", "sse", "r2"))
        for (jumps in c(FALSE, TRUE)) {
            P <- switch(type, var = 0.05, sse = 2, r2 = 0.001)
            p <- dpseg(d$x, d$y, type = type, P = P, jumps = jumps, verb = 0)
            k <- dpseg(d$x, d$y, type = type, K = nrow(p$segments),
                       jumps = jumps, verb = 0)
            lab <- paste(type, jumps)
            expect_identical(k$segments$end, p$segments$end, label = lab)
            expect_identical(k$segments$start, p$segments$start, label = lab)
            expect_equal(k$segments$slope, p$segments$slope, label = lab)
            expect_equal(k$segments$intercept, p$segments$intercept,
                         label = lab)
            expect_equal(k$segments$var, p$segments$var, label = lab)
            expect_equal(k$parameters$K, nrow(p$segments))
        }
})

test_that("K returns exactly K segments, and K=1 one segment", {
    d <- sim_xy()
    for (K in 1:8) {
        k <- dpseg(d$x, d$y, K = K, minl = 5, verb = 0)
        expect_equal(nrow(k$segments), K)
        expect_true(all(k$segments$end - k$segments$start + 1 >= 5))
        expect_equal(k$segments$start[1], 1)
        expect_equal(k$segments$end[K], 60)
    }
    expect_error(dpseg(d$x, d$y, K = 30, minl = 3, jumps = TRUE, verb = 0),
                 "no segmentation into K=30")
    expect_error(dpseg(d$x, d$y, K = 0, verb = 0), "positive integer")
    expect_warning(dpseg(d$x, d$y, K = 3, P = 1, verb = 0), "not used")
})

test_that("K works with a score matrix and with NA values", {
    d <- sim_xy()
    s <- dpseg(d$x, d$y, type = "sse", P = 2, store.matrix = TRUE, verb = 0)
    m <- dpseg(y = s$SCR, K = 3, verb = 0)
    k <- dpseg(d$x, d$y, type = "sse", K = 3, verb = 0)
    expect_identical(m$segments$end, k$segments$end)
    y <- d$y
    y[c(10, 40)] <- NA
    expect_warning(kn <- dpseg(d$x, y, K = 3, verb = 0), "removing 2")
    expect_equal(nrow(kn$segments), 3)
    expect_equal(kn$segments$end[3], 60)
    expect_true(all(is.finite(kn$segments$slope)))
})
