## Equivalence of the R and C++ implementations of the recursions.

test_that("recursion_linreg (R) == recursion_linreg_c (C++) for var and r2", {
    d <- sim_xy()
    for (type in c("var", "r2"))
        for (jumps in 0:1) {
            lab <- paste(type, jumps)
            r <- dpseg:::recursion_linreg(d$x, d$y, maxl = 60, jumps = jumps,
                                          P = 0.1, type = type)
            c <- dpseg:::recursion_linreg_c(d$x, d$y, maxl = 60,
                                            jumps = jumps, P = 0.1,
                                            type = type)
            expect_equal(r$S, c$S, label = lab)
            expect_equal(as.numeric(r$imax), as.numeric(c$imax), label = lab)
        }
})

test_that("recursion_linreg (R) == recursion_linreg_c (C++) for type cor", {
    ## Fixed in 0.1.4: the R recursion scored the signed Pearson
    ## correlation, the C++ recursion (and scoreij_cor) its absolute value.
    d <- sim_xy()
    for (jumps in 0:1) {
        r <- dpseg:::recursion_linreg(d$x, d$y, maxl = 60, jumps = jumps,
                                      P = 0.1, type = "cor")
        c <- dpseg:::recursion_linreg_c(d$x, d$y, maxl = 60, jumps = jumps,
                                        P = 0.1, type = "cor")
        expect_equal(r$S, c$S, label = paste("jumps", jumps))
        expect_equal(as.numeric(r$imax), as.numeric(c$imax),
                     label = paste("jumps", jumps))
    }
})

test_that("recursion_generic with type cor matches the C++ recursion", {
    d <- sim_xy()
    g <- dpseg:::recursion_generic(d$x, d$y, maxl = 60, P = 0.1, type = "cor")
    c <- dpseg:::recursion_linreg_c(d$x, d$y, maxl = 60, P = 0.1, type = "cor")
    expect_equal(g$S, c$S)
    expect_equal(as.numeric(g$imax), as.numeric(c$imax))
})

test_that("recursion_generic with type var matches the C++ recursion", {
    d <- sim_xy()
    for (jumps in 0:1) {
        g <- dpseg:::recursion_generic(d$x, d$y, maxl = 60, jumps = jumps,
                                       P = 0.1, type = "var")
        c <- dpseg:::recursion_linreg_c(d$x, d$y, maxl = 60, jumps = jumps,
                                        P = 0.1, type = "var")
        expect_equal(g$S, c$S, label = paste("jumps", jumps))
        expect_equal(as.numeric(g$imax), as.numeric(c$imax),
                     label = paste("jumps", jumps))
    }
})

test_that("dpseg() with scoref uses the generic recursion and agrees", {
    d <- sim_xy()
    scr <- function(i, j, x, y, ...) -var(residuals(lm(y[i:j] ~ x[i:j])))
    expect_output(
        g <- dpseg(d$x, d$y, P = 0.1, scoref = scr, store.values = FALSE,
                   verb = 1),
        "generic recursion")
    c <- dpseg(d$x, d$y, P = 0.1, verb = 0)
    expect_equal(g$segments[, c("start", "end")],
                 c$segments[, c("start", "end")])
})

test_that("recursion_matrix on a stored score matrix reproduces the result", {
    x <- od_x()
    y <- od_y()
    for (jumps in c(FALSE, TRUE)) {
        orig <- dpseg(x = x, y = y, P = 1e-4, jumps = jumps,
                      store.matrix = TRUE, verb = 0)
        expect_equal(dim(orig$SCR), c(length(x), length(x)))

        ## direct call of the internal C++ recursion
        mat <- dpseg:::recursion_matrix(x = seq_len(nrow(orig$SCR)),
                                        y = orig$SCR, maxl = nrow(orig$SCR),
                                        jumps = as.numeric(jumps),
                                        P = 1e-4, minl = 3)
        expect_equal(mat$S, orig$S, label = paste("S, jumps", jumps))
        expect_equal(as.numeric(mat$imax), as.numeric(orig$imax),
                     label = paste("imax, jumps", jumps))

        ## via dpseg(y = SCR)
        re <- dpseg(y = orig$SCR, P = 1e-4, jumps = jumps, verb = 0)
        expect_equal(re$segments[, c("start", "end")],
                     orig$segments[, c("start", "end")],
                     label = paste("segments, jumps", jumps))

        ## addLm restores coordinates and close-to-identical fits
        re <- addLm(re, x = x, y = y)
        expect_equal(re$segments$x1, orig$segments$x1)
        expect_equal(re$segments$slope.lm, orig$segments$slope,
                     tolerance = 1e-6)
    }
})
