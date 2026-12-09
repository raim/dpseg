test_that("backtrace_r == backtrace_c", {
    d <- sim_xy()
    runs <- list(
        dpseg(x = od_x(), y = od_y(), P = 1e-4, verb = 0),
        dpseg(x = od_x(), y = od_y(), P = 1e-3, jumps = TRUE, verb = 0),
        dpseg(x = d$x, y = d$y, P = 0.1, verb = 0),
        dpseg(x = d$x, y = d$y, P = 0.1, jumps = TRUE, verb = 0))
    for (k in seq_along(runs))
        for (jumps in 0:1) {
            imax <- runs[[k]]$imax
            expect_equal(as.numeric(backtrace_r(imax, jumps = jumps)),
                         as.numeric(dpseg:::backtrace_c(imax, jumps = jumps)),
                         label = paste("run", k, "jumps", jumps))
        }
})

test_that("sgtable from segment ends, jumps TRUE/FALSE", {
    ends <- c(1, 5, 10, 15)
    expect_equal(sgtable(ends, jumps = TRUE),
                 cbind(start = c(1, 6, 11), end = c(5, 10, 15)))
    expect_equal(sgtable(ends, jumps = FALSE),
                 cbind(start = c(1, 5, 10), end = c(5, 10, 15)))
    ## a single segment
    expect_equal(sgtable(c(1, 15), jumps = TRUE), cbind(start = 1, end = 15))
    expect_equal(sgtable(c(1, 15), jumps = FALSE), cbind(start = 1, end = 15))
})

test_that("sgtable from segment starts, jumps TRUE/FALSE", {
    starts <- c(1, 6, 11, 15)
    expect_equal(sgtable(starts = starts, jumps = TRUE),
                 cbind(start = c(1, 6, 11), end = c(5, 10, 15)))
    starts <- c(1, 5, 10, 15)
    expect_equal(sgtable(starts = starts, jumps = FALSE),
                 cbind(start = c(1, 5, 10), end = c(5, 10, 15)))
})

test_that("sgtable reproduces dpseg segment indices from traceback", {
    for (jumps in c(FALSE, TRUE)) {
        res <- dpseg(x = od_x(), y = od_y(), P = 1e-4, jumps = jumps,
                     verb = 0)
        expect_equal(unname(sgtable(res$traceback, jumps = jumps)),
                     unname(as.matrix(res$segments[, c("start", "end")])))
    }
})
