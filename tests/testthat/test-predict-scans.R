test_that("predict.dpseg returns segment lines at data and new x", {
    x <- od_x()
    y <- od_y()
    res <- dpseg(x = x, y = y, P = 1e-4, verb = 0)
    p <- predict(res)
    expect_named(p, c("x", "y", "xlab", "ylab"))
    expect_equal(p$x, x)
    expect_length(p$y, length(x))
    expect_false(anyNA(p$y))
    ## within a segment, prediction is intercept + slope * x
    sg <- res$segments[3, ]
    i <- (sg$start + 1):(sg$end - 1)
    expect_equal(p$y[i], sg$intercept + sg$slope * x[i])

    ## new x values; outside the data range gives NA
    xout <- c(min(x) - 1, seq(min(x), max(x), length.out = 7), max(x) + 1)
    pn <- predict(res, xout = xout)
    expect_equal(pn$x, xout)
    expect_true(is.na(pn$y[1]))
    expect_true(is.na(pn$y[length(xout)]))
    expect_false(anyNA(pn$y[2:8]))
})

test_that("predict.dpseg falls back on lm columns and errors without fits", {
    x <- od_x()
    y <- od_y()
    orig <- dpseg(x = x, y = y, P = 1e-4, store.matrix = TRUE, verb = 0)
    re <- dpseg(y = orig$SCR, P = 1e-4, verb = 0)
    re$segments$x1 <- x[re$segments$start]
    re$segments$x2 <- x[re$segments$end]
    expect_error(predict(re, xout = x), "No slope/intercept")
    re <- addLm(re, x = x, y = y)
    expect_equal(predict(re)$y, predict(orig)$y, tolerance = 1e-6)
})

test_that("estimateP reproduces the frozen value", {
    expect_equal(estimateP(x = od_x(), y = od_y()),
                 expected_results()$estimateP, tolerance = 1e-6)
})

test_that("scanP reproduces frozen results, with and without matrix", {
    exp <- expected_results()$scanP
    sp <- scanP(x = od_x(), y = od_y(), P = scan_grid(), plot = FALSE,
                verb = 0)
    expect_equal(sp, exp)
    sp2 <- scanP(x = od_x(), y = od_y(), P = scan_grid(), plot = FALSE,
                 verb = 0, use.matrix = FALSE)
    expect_equal(sp2, exp, tolerance = 1e-6)
    sp3 <- scanP(x = od_x(), y = od_y(), P = scan_grid(), plot = FALSE,
                 verb = 0, var = FALSE)
    expect_equal(sp3, exp[, 1:2])
})
