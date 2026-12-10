## Arguments, messages, error paths and plots of the exported functions.

test_that("dpseg argument errors and warnings name the argument", {
    d <- sim_xy()
    expect_error(dpseg(d$x, d$y, K = 0, verb = 0), "'K'")
    expect_error(dpseg(d$x, d$y, K = 2.5, verb = 0), "'K'")
    expect_error(dpseg(d$x, d$y, K = c(2, 3), verb = 0), "'K'")
    scr <- function(i, j, x, y, ...) -var(y[i:j])
    expect_error(dpseg(d$x, d$y, K = 2, scoref = scr, verb = 0),
                 "'K' is not available with 'scoref'")
    expect_warning(dpseg(d$x, d$y, K = 2, P = 1, verb = 0),
                   "'P' is not used")
    expect_error(dpseg(d$x, d$y[-1], verb = 0), "lengths differ")
    expect_error(suppressWarnings(dpseg(d$x, rep(NA_real_, 60), verb = 0)),
                 "no finite")
    expect_warning(dpseg(d$x, d$y, weights = rep(1, 60), type = "var",
                         verb = 0), "'weights' are only used")
    expect_error(dpseg(d$x, d$y, weights = rep(1, 59), verb = 0),
                 "'weights' must be numeric")
    expect_error(dpseg(d$x, d$y, weights = c(0, rep(1, 59)), verb = 0),
                 "'weights' must be finite and positive")
    expect_warning(s <- dpseg(d$x, d$y, minl = 10, maxl = 8, verb = 0),
                   "minimal length 10 too long")
    expect_equal(s$parameters$minl, 7)
    ## two data points: minl can not be 2 or more
    w <- capture_warnings(r <- dpseg(1:4, c(1, 2, NA, NA), verb = 0))
    expect_null(r)
    expect_match(w, "not enough data", all = FALSE)
    expect_error(dpseg(y = matrix(0, 5, 5), P = "bic", verb = 0),
                 "needs x/y")
})

test_that("dpseg without x, maxl > N, verbose messages", {
    d <- sim_xy()
    expect_equal(dpseg(y = d$y, P = 0.1, verb = 0)$segments$end,
                 dpseg(d$x, d$y, P = 0.1, verb = 0)$segments$end)
    expect_equal(dpseg(d$x, d$y, maxl = 1000, verb = 0)$parameters$maxl, 60)
    y <- d$y
    y[c(10, 60)] <- c(NA, Inf)
    expect_output(
        expect_warning(s <- dpseg(d$x, y, P = 0.1, verb = 2,
                                  store.matrix = TRUE),
                       "removing 2"),
        "adding back removed data points")
    expect_equal(dim(s$SCR), c(60, 60))
    expect_true(all(is.na(s$SCR[10, ])))
    expect_equal(tail(s$segments$end, 1), 59) # last finite point
    expect_output(dpseg(d$x, d$y, type = "wsse", P = 1, verb = 1),
                  "1/estimateNoise")
    expect_output(dpseg(y = matrix(-1, 5, 5), P = 0, minl = 2, verb = 1),
                  "pre-calculated scoring matrix")
})

test_that("add.lm and addLm add lm fits; print shows long tables", {
    d <- sim_xy()
    s <- dpseg(d$x, d$y, P = 0.1, add.lm = TRUE, verb = 0)
    expect_true(all(c("slope.lm", "intercept.lm", "var.lm") %in%
                    names(s$segments)))
    expect_equal(s$segments$slope, s$segments$slope.lm)
    expect_length(s$fits, nrow(s$segments))
    ## addLm on a matrix result, and on the bare segments table
    m <- dpseg(y = dpseg(d$x, d$y, P = 0.1, store.matrix = TRUE,
                         verb = 0)$SCR, P = 0.1, verb = 0)
    m <- addLm(m, x = d$x, y = d$y)
    expect_equal(m$segments$slope.lm, s$segments$slope.lm)
    t <- addLm(m$segments[, c("start", "end")], x = d$x, y = d$y)
    expect_s3_class(t, "data.frame")
    expect_equal(t$slope.lm, s$segments$slope.lm)
    ## x/y taken from the object
    expect_equal(addLm(s)$segments$slope.lm, s$segments$slope.lm)
    ## print with fewer rows than segments
    s <- dpseg(d$x, d$y, P = -0.01, verb = 0)
    expect_gt(nrow(s$segments), 4)
    expect_output(print(s, n = 4), "\\.\\.\\.")
})

test_that("store.values: K results and missing values", {
    d <- sim_xy()
    expect_warning(dpseg(d$x, d$y, P = 0.1, recursion = dpseg:::recursion_generic,
                         verb = 0),
                   "can't `store.values`")
})

test_that("plot methods run into a null device", {
    pdf(NULL)
    on.exit(dev.off())
    d <- sim_xy()
    s <- dpseg(d$x, d$y, P = 0.1, verb = 0)
    expect_s3_class(plot(s), "data.frame")
    expect_silent(plot(s, delog = TRUE, main = "x", vlines = FALSE,
                       col = 1:3))
    ## no data: error; no fits: warning
    m <- dpseg(y = dpseg(d$x, d$y, P = 0.1, store.matrix = TRUE,
                         verb = 0)$SCR, P = 0.1, verb = 0)
    expect_error(plot(m), "addLm")
    s2 <- s
    s2$segments <- s2$segments[, c("x1", "x2", "start", "end")]
    expect_warning(plot(s2))
    ## penalty path, noise diagnosis
    pp <- penaltyPath(d$x, d$y, type = "sse", P = c(0.1, 100))
    expect_silent(plot(pp, which = 1))
    expect_silent(plot(pp, which = 2, mark = 3, log.P = TRUE))
    expect_silent(plot(diagnoseNoise(d$x, d$y, k = 21)))
})

test_that("movie runs with and without a stored score matrix", {
    pdf(NULL)
    on.exit(dev.off())
    d <- sim_xy()
    s <- dpseg(d$x, d$y, P = 0.1, store.matrix = TRUE, verb = 0)
    expect_output(movie(s, delay = 0, frames = c(10, 60), repeat.last = 1),
                  "generating movie")
    expect_output(movie(s, delay = 0, frames = 30, fix.ylim = FALSE,
                        repeat.last = 0),
                  "generating movie")
    s <- dpseg(d$x, d$y, P = 0.1, verb = 0)
    expect_warning(expect_output(movie(s, delay = 0, frames = 20,
                                       repeat.last = 0)),
                   "store.matrix")
    skip_on_cran()
    ## Windows has its own convert.exe (a file system tool); movie() calls
    ## ImageMagick's convert, so test the export only where that exists
    skip_on_os("windows")
    skip_if(Sys.which("convert") == "", "ImageMagick convert not found")
    im <- suppressWarnings(system2("convert", "-version", stdout = TRUE,
                                   stderr = TRUE))
    skip_if(!any(grepl("ImageMagick", im)), "convert is not ImageMagick")
    s <- dpseg(d$x[1:20], d$y[1:20], P = 0.1, store.matrix = TRUE, verb = 0)
    td <- tempfile()
    dir.create(td)
    expect_output(movie(s, delay = 0, path = td, res = 20, repeat.last = 0),
                  "animation stored")
    expect_true(file.exists(file.path(td, "dpseg_movie.gif")))
    unlink(td, recursive = TRUE)
})

test_that("scanP and estimateP: plots and messages", {
    pdf(NULL)
    on.exit(dev.off())
    d <- sim_xy()
    expect_output(sp <- scanP(d$x, d$y, P = c(0.01, 0.1, 1), plot = TRUE,
                              verb = 1), "running dpseg 3 times")
    expect_equal(dim(sp), c(3, 3))
    expect_output(sp2 <- scanP(d$x, d$y, P = c(0.01, 0.1, 1), plot = TRUE,
                               use.matrix = FALSE, var = FALSE, verb = 1),
                  "\\.\\.\\.")
    expect_equal(sp2[, 2], sp[, 2])
    expect_true(is.finite(estimateP(d$x, d$y, plot = TRUE)))
})

test_that("old dpseg implementation still runs", {
    d <- sim_xy()
    expect_warning(o <- dpseg_old(d$x, d$y, minl = 3, P = 0.1, verb = 0),
                   "deprecated")
    expect_true(is.list(o))
})

test_that("sgtable: segment start and end from a starts vector", {
    expect_equal(unname(sgtable(starts = c(1, 10))[1, ]), c(1, 10))
})

test_that("estimateNoise, selectP and penaltyPath errors", {
    d <- sim_xy()
    expect_equal(estimateNoise(y = d$y), estimateNoise(d$x, d$y))
    expect_error(estimateNoise(d$x, d$y[-1]), "lengths differ")
    expect_error(estimateNoise(d$x, d$y, weights = 1:3), "'weights'")
    expect_error(estimateNoise(1:2, 1:2), "at least 3")
    expect_error(estimateNoise(d$x, d$y, method = "spline", local = TRUE),
                 "spline")
    s2 <- estimateNoise(d$x, d$y, method = "diff", local = TRUE, k = 11)
    expect_length(s2, 60)
    expect_true(all(s2 > 0))
    ## constant y: variance floor
    expect_true(all(estimateNoise(1:20, rep(1, 20), local = TRUE) > 0))
    expect_gt(selectP(y = rep(1, 20)), 0)
    expect_equal(as.numeric(selectP(y = d$y)),
                 as.numeric(selectP(d$x, d$y)))
    ## penaltyPath
    expect_error(penaltyPath(d$x, d$y, P = c(2, 1)), "range")
    expect_error(penaltyPath(d$x, d$y, P = c(0, 1e3), type = "sse",
                             maxrun = 2), "maxrun")
    expect_error(suppressWarnings(penaltyPath(rep(1, 60), d$y,
                                              type = "var")),
                 "default P range")
    expect_output(pp <- penaltyPath(d$x, d$y, type = "sse", verb = 1),
                  "\\.")
    expect_equal(penaltyPath(y = d$y, type = "sse")$path, pp$path)
    ## a narrow range with one segmentation
    one <- penaltyPath(d$x, d$y, type = "sse", P = c(1e4, 2e4))
    expect_equal(one$path$K, 1)
    ## wsse with default local weights
    pw <- penaltyPath(d$x, d$y, type = "wsse", P = c(1, 1e3))
    expect_true(all(diff(pw$path$K) < 0))
    ## a score matrix
    S <- dpseg(d$x, d$y, store.matrix = TRUE, type = "sse", verb = 0)$SCR
    pm <- penaltyPath(y = S, P = c(0.1, 1e3))
    expect_equal(pm$path$K, pp$path$K[pp$path$P.max > 0.1 &
                                      pp$path$P.min < 1e3])
})

test_that("segment_scores and recursionK: matrix, r2, cor, store.matrix", {
    d <- sim_xy()
    segs <- cbind(start = c(1, 21, 41), end = c(20, 40, 60))
    S <- dpseg(d$x, d$y, store.matrix = TRUE, type = "sse", verb = 0)$SCR
    expect_equal(dpseg:::segment_scores(d$x, S, segs),
                 dpseg:::segment_scores(d$x, d$y, segs, type = "sse"))
    r2 <- dpseg:::segment_scores(d$x, d$y, segs, type = "r2")
    cr <- dpseg:::segment_scores(d$x, d$y, segs, type = "cor")
    expect_equal(cr, sqrt(r2 + 1) - 1)
    ## flat segment: r2 and cor are 0 (score -1)
    expect_equal(unname(dpseg:::segment_scores(1:5, rep(2, 5),
                                               cbind(start = 1, end = 5),
                                               type = "r2")), -1)
    expect_error(dpseg:::segment_scores(d$x, d$y, segs, type = "xx"),
                 "unknown score type")
    ## exact K with a stored matrix, also for wsse
    for (type in c("sse", "wsse")) {
        s <- dpseg(d$x, d$y, K = 3, type = type, store.matrix = TRUE,
                   verb = 0)
        expect_equal(dim(s$SCR), c(60, 60), label = type)
    }
    expect_error(dpseg(1:10, rnorm(10), K = 5, minl = 3, verb = 0),
                 "no segmentation into K=5")
})

test_that("C++ scores: flat segments for r2/cor and equal x-values", {
    ## flat data: r2/cor undefined, scored -1 with a warning
    x <- 1:12
    y <- c(rep(1, 6), 1:6)
    for (type in c("r2", "cor"))
        expect_warning(dpseg(x, y, type = type, P = 0, verb = 0),
                       "Syy==0", label = type)
    ## repeated x-values: Sxx==0, scored -Inf with a warning
    x <- c(1, 1, 1, 2:10)
    y <- rnorm(12)
    expect_warning(dpseg(x, y, P = 0, minl = 2, verb = 0), "Sxx==0")
    expect_warning(dpseg(x, y, type = "wsse", weights = rep(1, 12), P = 0,
                         minl = 2, verb = 0), "Sxx==0")
    ## the functor-based K recursion handles them, too
    expect_true(is.finite(dpseg(1:12, c(rep(1, 6), 1:6), K = 2,
                                type = "r2", verb = 0)$score))
    expect_error(dpseg:::recursion_wsse_c(1:5, 1:5, w = 1:4, maxl = 5),
                 "weights must have the same length")
    expect_error(dpseg:::recursion_linreg_K_c(1:5, 1:5, K = 1, maxl = 5,
                                              type = "xx"),
                 "unknown score type")
})

test_that("selectSegment: bare tables, lm columns, empty results", {
    d <- sim_xy()
    s <- dpseg(d$x, d$y, P = 0.1, verb = 0)
    expect_equal(selectSegment(s$segments, "steepest")$segment,
                 selectSegment(s, "steepest")$segment)
    expect_equal(selectSegment(s, "flattest")$segment, 2)
    expect_equal(selectSegment(s, "steepest", absolute = TRUE)$segment, 3)
    expect_equal(nrow(selectSegment(s, minl = 100)), 0)
    expect_equal(nrow(selectSegment(s, r2 = 1.1)), 0)
    m <- s$segments[, c("start", "end")]
    expect_error(selectSegment(m), "addLm")
    m <- addLm(m, x = d$x, y = d$y)
    expect_equal(selectSegment(m)$segment, 3)
})

test_that("diagnoseNoise: argument handling and print branches", {
    d <- sim_xy()
    expect_error(diagnoseNoise(d$x, d$y[-1]), "lengths differ")
    expect_equal(diagnoseNoise(y = d$y, k = 20)$k, 19) # odd window
    expect_equal(diagnoseNoise(1:21, rnorm(21))$k, 19) # window <= N
    ## a level-independent change of the noise along x
    set.seed(7)
    y <- rnorm(300, sd = rep(c(0.2, 2), each = 150))
    dn <- diagnoseNoise(1:300, y)
    expect_true(dn$changing)
    expect_output(print(dn), "wsse")
    ## constant level: slope 0
    dn <- diagnoseNoise(1:50, rep(c(0, 1), 25))
    expect_equal(dn$slope.level, 0)
    expect_output(print(dn))
})

test_that("R recursions: score matrix, stored matrix, default maxl", {
    d <- sim_xy()
    x <- d$x[1:25]
    y <- d$y[1:25]
    c <- dpseg:::recursion_linreg_c(x, y, maxl = 25, P = 0.1, storem = TRUE)
    g <- dpseg:::recursion_generic(x, y, P = 0.1, storem = TRUE)
    expect_equal(g$S, c$S)
    expect_equal(g$SCR, c$SCR)
    m <- dpseg:::recursion_generic(x, c$SCR, P = 0.1, maxl = 25)
    expect_equal(m$S, c$S)
    r <- dpseg:::recursion_linreg(x, y, P = 0.1, storem = TRUE)
    expect_equal(r$S, c$S)
    expect_equal(r$SCR, c$SCR)
    ## adjusted r2 score of the generic recursion
    a <- dpseg:::recursion_generic(x, y, maxl = 25, P = 0.1, type = "r2adj")
    expect_length(a$S, 25)
    ## equal x-values: warning in the R recursion
    w <- capture_warnings(dpseg:::recursion_linreg(c(1, 1, 1, 2:9),
                                                   rnorm(11), minl = 2,
                                                   P = 0))
    expect_match(w, "Sxx==0.0", all = FALSE)
    expect_match(w, "multiple max", all = FALSE)
})

test_that("old dpseg implementation: messages and a stored matrix", {
    d <- sim_xy()
    expect_warning(
        expect_output(o <- dpseg_old(d$x[1:20], d$y[1:20], minl = 3,
                                     P = 0.1, store.matrix = TRUE, verb = 1),
                      "recursion"),
        "deprecated")
    o2 <- suppressWarnings(dpseg_old(d$x[1:20], d$y[1:20], minl = 3,
                                     P = 0.1, EPS = o$EPS))
    expect_equal(o2$segments, o$segments)
})

test_that("diagnoseNoise prints the noise-model recommendation", {
    ok <- oddata$A2 > 0
    dn <- diagnoseNoise(oddata$Time[ok], log(oddata$A2[ok]))
    expect_output(print(dn), "exp\\(y\\)\\^2")
    dn <- diagnoseNoise(1:30, rep(1, 30))
    expect_equal(dn$slope.level, 0)
    expect_equal(dn$rho.level, 0)
})
