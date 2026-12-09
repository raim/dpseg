## selectSegment(), minl = 2 and custom score matrices (0.2.0)

test_that("selectSegment picks steepest, first, last and longest", {
    d <- sim_xy()
    s <- dpseg(d$x, d$y, P = 0.05, verb = 0)
    tab <- s$segments
    st <- selectSegment(s)
    expect_equal(st$slope, max(tab$slope))
    expect_equal(selectSegment(s, "steepest", absolute = TRUE)$slope,
                 tab$slope[which.max(abs(tab$slope))])
    expect_equal(selectSegment(s, "flattest")$segment,
                 which.min(abs(tab$slope)))
    expect_equal(selectSegment(s, "first")$segment, 1)
    expect_equal(selectSegment(s, "last")$segment, nrow(tab))
    expect_equal(selectSegment(s, "longest")$segment,
                 which.max(tab$end - tab$start))
    expect_equal(nrow(selectSegment(s, minl = 1000)), 0)
    r2min <- sort(tab$r2)[2]
    expect_true(selectSegment(s, "first", r2 = r2min)$r2 >= r2min)
    ## from a score matrix: needs addLm
    sm <- dpseg(d$x, d$y, P = 0.05, store.matrix = TRUE, verb = 0)
    m <- dpseg(y = sm$SCR, P = 0.05, verb = 0)
    expect_error(selectSegment(m), "addLm")
    m <- addLm(m, x = d$x, y = d$y)
    expect_equal(selectSegment(m)$slope.lm, max(m$segments$slope.lm))
})

test_that("minl = 2 is allowed, minl < 2 is raised to 2", {
    d <- sim_xy()
    for (jumps in c(FALSE, TRUE)) {
        s <- dpseg(d$x, d$y, minl = 2, P = 0.5, type = "sse",
                   jumps = jumps, verb = 0)
        expect_equal(s$parameters$minl, 2)
        expect_true(all(s$segments$end - s$segments$start + 1 >= 2))
        k <- dpseg(d$x, d$y, minl = 2, K = 25, type = "sse",
                   jumps = jumps, verb = 0)
        expect_equal(nrow(k$segments), 25)
    }
    expect_warning(s <- dpseg(d$x, d$y, minl = 1, verb = 0), "set to minl=2")
    expect_equal(s$parameters$minl, 2)
})

test_that("a multivariate score matrix with 2-point segments", {
    ## two series with piecewise-constant means, score -SSE around the
    ## segment means, summed over both series
    set.seed(3)
    N <- 40
    Y <- cbind(rep(c(0, 3, 1), c(10, 2, 28)), rep(c(1, -2, 0), c(10, 2, 28)))
    Y <- Y + matrix(stats::rnorm(2 * N, sd = 0.1), N)
    SCR <- matrix(NA_real_, N, N)
    for (i in 1:(N - 1)) for (j in (i + 1):N)
        SCR[i, j] <- -sum(apply(Y[i:j, , drop = FALSE], 2,
                                function(v) sum((v - mean(v))^2)))
    s <- dpseg(y = SCR, minl = 2, jumps = TRUE, P = 0.5, verb = 0)
    expect_equal(s$segments$start, c(1, 11, 13))
    expect_equal(s$segments$end, c(10, 12, 40))
    k <- dpseg(y = SCR, minl = 2, jumps = TRUE, K = 3, verb = 0)
    expect_identical(k$segments$end, s$segments$end)
})
