## Freeze dpseg() outputs of version 0.1.3 on the bundled oddata.
## Expected values are in _data/expected.rds (see _data/make_expected.R).

test_that("dpseg() reproduces frozen segment tables (type x jumps x P)", {
    expected <- expected_results()
    cases <- dpseg_cases()
    expect_setequal(names(cases), names(expected$dpseg))
    for (id in names(cases)) {
        got <- run_dpseg_case(cases[[id]])
        exp <- expected$dpseg[[id]]
        expect_equal(got$segments[, c("start", "end")],
                     exp$segments[, c("start", "end")], label = id)
        expect_equal(got$segments, exp$segments, label = id)
        expect_equal(got$S, exp$S, label = id)
        expect_equal(got$imax, exp$imax, label = id)
        expect_equal(got$traceback, exp$traceback, label = id)
    }
})

test_that("dpseg() result object has the documented structure", {
    res <- dpseg(x = od_x(), y = od_y(), P = 1e-4, verb = 0)
    expect_s3_class(res, "dpseg")
    expect_true(all(c("S", "imax", "values", "traceback", "segments",
                      "xy", "removed", "parameters") %in% names(res)))
    expect_named(res$segments, c("x1", "x2", "start", "end", "intercept",
                                 "slope", "r2", "var"))
    expect_equal(res$parameters$P, 1e-4)
    ## segments cover the whole series
    expect_equal(res$segments$start[1], 1)
    expect_equal(res$segments$end[nrow(res$segments)], length(od_x()))
    ## joint segments: each start is the previous end
    expect_equal(res$segments$start[-1], res$segments$end[-nrow(res$segments)])
})

test_that("jumps=TRUE gives disjoint, adjacent segments", {
    res <- dpseg(x = od_x(), y = od_y(), P = 1e-4, jumps = TRUE, verb = 0)
    sg <- res$segments
    expect_equal(sg$start[-1], sg$end[-nrow(sg)] + 1)
})

test_that("print.dpseg runs", {
    res <- dpseg(x = od_x(), y = od_y(), P = 1e-3, verb = 0)
    expect_output(print(res), "segments")
})
