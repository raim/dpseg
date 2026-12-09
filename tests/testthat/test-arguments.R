test_that("unknown score types are rejected", {
    expect_error(dpseg(x = od_x(), y = od_y(), type = "vra", verb = 0),
                 "should be one of")
})

test_that("P must be a single finite number; negative P is allowed", {
    expect_error(dpseg(x = od_x(), y = od_y(), P = c(0, 1), verb = 0),
                 "single finite number")
    expect_error(dpseg(x = od_x(), y = od_y(), P = NA, verb = 0),
                 "single finite number")
    expect_error(dpseg(x = od_x(), y = od_y(), P = "0.1", verb = 0),
                 "single finite number")
    expect_s3_class(suppressWarnings(dpseg(x = od_x(), y = od_y(), P = -0.001, verb = 0)), "dpseg")
})

test_that("non-numeric x or y are rejected", {
    expect_error(dpseg(x = od_x(), y = as.character(od_y()), verb = 0),
                 "'y' must be numeric")
    expect_error(dpseg(x = as.character(od_x()), y = od_y(), verb = 0),
                 "'x' must be numeric")
})

test_that("scoring matrix and custom scoref still bypass the type check", {
    seg <- suppressWarnings(dpseg(x = od_x(), y = od_y(), P = 1e-4, store.matrix = TRUE, verb = 0))
    expect_s3_class(suppressWarnings(dpseg(y = seg$SCR, P = 1e-4, verb = 0)), "dpseg")
})
