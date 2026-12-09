test_that("diagnoseNoise recommends sse/bic for constant independent noise", {
    x <- 1:300
    f <- c(0.05 * x[1:100], 5 - 0.03 * (x[101:200] - 100),
           2 + 0.02 * (x[201:300] - 200))
    rec <- vapply(1:20, function(s) {
        set.seed(s)
        d <- diagnoseNoise(x, f + rnorm(300))
        paste(d$type, d$penalty)
    }, "")
    expect_gte(mean(rec == "sse bic"), 0.9)
    set.seed(1)
    d <- diagnoseNoise(x, f + rnorm(300, sd = exp(f / 2) / 3))
    expect_equal(d$type, "wsse")
    expect_true(d$level)
    expect_gt(d$slope.level, 0)
    set.seed(1)
    d <- diagnoseNoise(x, f + as.numeric(arima.sim(list(ar = 0.8), 300)))
    expect_equal(d$penalty, "path")
})

test_that("diagnoseNoise: log OD needs wsse, rnaseq is autocorrelated", {
    ok <- oddata$A2 > 0
    d <- diagnoseNoise(oddata$Time[ok], log(oddata$A2[ok]))
    expect_s3_class(d, "dpsegNoise")
    expect_equal(d$type, "wsse")
    expect_true(d$level)
    expect_lt(d$slope.level, -1)
    expect_equal(d$penalty, "bic")
    d <- diagnoseNoise(rnaseq$position, log(rnaseq$coverage + 1))
    expect_true(d$autocorrelated)
    expect_equal(d$penalty, "path")
    expect_output(print(d), "penaltyPath")
    pdf(NULL)
    expect_silent(plot(d))
    dev.off()
    expect_error(diagnoseNoise(1:10, rnorm(10)), "at least 20")
})
