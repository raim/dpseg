## Property and known-answer tests: the recursions find the optimum.

## all segmentations of 1..N into K segments of at least minl points;
## jumps=TRUE: disjoint segments, jumps=FALSE: neighbours share a point
brute_segmentations <- function(N, K, minl, jumps) {
    if (K == 1) return(list(cbind(start = 1, end = N)))
    cuts <- if (jumps) 1:(N - 1) else 2:(N - 1)
    if (length(cuts) < K - 1) return(list())
    out <- list()
    for (cc in utils::combn(cuts, K - 1, simplify = FALSE)) {
        st <- if (jumps) c(1, cc + 1) else c(1, cc)
        en <- c(cc, N)
        if (all(en - st + 1 >= minl))
            out[[length(out) + 1]] <- cbind(start = st, end = en)
    }
    out
}

total_score <- function(x, y, segs, type, w)
    sum(dpseg:::segment_scores(x, y, as.matrix(segs[, c("start", "end"), drop = FALSE]),
                               type = type, weights = w))

small_data <- function() {
    set.seed(2)
    list(x = 1:11, y = cumsum(rnorm(11)), w = runif(11, 0.5, 2))
}

test_that("exact K equals brute-force enumeration (all types)", {
    d <- small_data()
    for (type in c("sse", "var", "wsse", "r2", "cor"))
        for (jumps in c(TRUE, FALSE))
            for (minl in 2:3)
                for (K in 1:3) {
                    w <- if (type == "wsse") d$w else NULL
                    lab <- paste(type, jumps, minl, K)
                    s <- dpseg(d$x, d$y, K = K, jumps = jumps, minl = minl,
                               type = type, weights = w, verb = 0)
                    bf <- brute_segmentations(11, K, minl, jumps)
                    sc <- vapply(bf, function(sg)
                        total_score(d$x, d$y, sg, type, w), 1)
                    expect_equal(s$score, max(sc), label = lab)
                    expect_equal(s$segments$end,
                                 as.numeric(bf[[which.max(sc)]][, "end"]),
                                 label = lab)
                }
})

test_that("the penalized optimum equals brute-force enumeration", {
    d <- small_data()
    for (type in c("sse", "var", "wsse"))
        for (jumps in c(TRUE, FALSE))
            for (minl in 2:3)
                for (P in c(0.5, 2, 10)) {
                    w <- if (type == "wsse") d$w else NULL
                    lab <- paste(type, jumps, minl, P)
                    s <- dpseg(d$x, d$y, P = P, jumps = jumps, minl = minl,
                               type = type, weights = w, verb = 0)
                    bf <- unlist(lapply(1:5, function(K)
                        brute_segmentations(11, K, minl, jumps)),
                        recursive = FALSE)
                    sc <- vapply(bf, function(sg)
                        total_score(d$x, d$y, sg, type, w) - nrow(sg) * P, 1)
                    got <- total_score(d$x, d$y, s$segments, type, w) -
                        nrow(s$segments) * P
                    expect_equal(got, max(sc), label = lab)
                }
})

test_that("the optimum beats random segmentations on larger data", {
    d <- sim_xy(3)
    N <- length(d$x)
    set.seed(4)
    for (jumps in c(TRUE, FALSE)) {
        s <- dpseg(d$x, d$y, P = 1, type = "sse", jumps = jumps, verb = 0)
        best <- total_score(d$x, d$y, s$segments, "sse", NULL) -
            nrow(s$segments)
        for (r in 1:200) {
            K <- sample(1:8, 1)
            ## random cut points with segments of at least 3 points
            repeat {
                cuts <- sort(sample(3:(N - 3), K - 1))
                st <- if (jumps) c(1, cuts + 1) else c(1, cuts)
                en <- c(cuts, N)
                if (all(en - st + 1 >= 3)) break
            }
            segs <- cbind(start = st, end = en)
            rnd <- total_score(d$x, d$y, segs, "sse", NULL) - K
            expect_lte(rnd, best + 1e-9)
        }
    }
})

test_that("noiseless piecewise linear data gives the true breakpoints", {
    x <- 1:45
    ## disjoint lines with jumps
    y <- c(2 + 0.5 * x[1:15], 20 - 0.8 * (x[16:30] - 15),
           3 + 0.3 * (x[31:45] - 30))
    for (type in c("sse", "var", "wsse", "r2")) {
        w <- if (type == "wsse") rep(1, 45) else NULL
        s <- dpseg(x, y, P = 1e-3, jumps = TRUE, type = type, weights = w,
                   verb = 0)
        expect_equal(s$segments$end, c(15, 30, 45), label = type)
        expect_equal(s$segments$slope, c(0.5, -0.8, 0.3), label = type)
        s <- dpseg(x, y, K = 3, jumps = TRUE, type = type, weights = w,
                   verb = 0)
        expect_equal(s$segments$end, c(15, 30, 45), label = paste(type, "K"))
    }
    ## continuous lines: neighbouring segments share the kink
    y <- c(0.5 * x[1:15], 7.5 - 0.8 * (x[16:30] - 15))
    y <- c(y, y[30] + 0.3 * (x[31:45] - 30))
    s <- dpseg(x, y, P = 1e-3, type = "sse", verb = 0)
    expect_equal(s$segments$start, c(1, 15, 30))
    expect_equal(s$segments$end, c(15, 30, 45))
})

test_that("segment statistics match lm() and weighted lm()", {
    d <- sim_xy(5)
    set.seed(5)
    w <- runif(60, 0.2, 3)
    for (K in c(NA, 3)) {
        for (type in c("sse", "wsse")) {
            ww <- if (type == "wsse") w else NULL
            s <- if (is.na(K))
                     dpseg(d$x, d$y, P = 2, type = type, weights = ww,
                           jumps = TRUE, verb = 0)
                 else dpseg(d$x, d$y, K = K, type = type, weights = ww,
                            jumps = TRUE, verb = 0)
            for (k in seq_len(nrow(s$segments))) {
                r <- s$segments$start[k]:s$segments$end[k]
                fit <- if (type == "wsse")
                           lm(d$y[r] ~ d$x[r], weights = w[r])
                       else lm(d$y[r] ~ d$x[r])
                lab <- paste(type, K, k)
                expect_equal(s$segments$intercept[k], unname(coef(fit)[1]),
                             label = lab)
                expect_equal(s$segments$slope[k], unname(coef(fit)[2]),
                             label = lab)
                wr <- if (type == "wsse") w[r] else 1
                expect_equal(s$segments$var[k],
                             sum(wr * residuals(fit)^2) / (length(r) - 1),
                             label = lab)
            }
        }
    }
})

test_that("R recursions equal the C++ recursion for every score type", {
    d <- sim_xy(6)
    d <- list(x = d$x[1:35], y = d$y[1:35]) # the generic recursion is slow
    for (type in c("var", "sse", "cor", "r2"))
        for (jumps in 0:1) {
            lab <- paste(type, jumps)
            c <- dpseg:::recursion_linreg_c(d$x, d$y, maxl = 35,
                                            jumps = jumps, P = 0.1,
                                            type = type)
            g <- dpseg:::recursion_generic(d$x, d$y, maxl = 35,
                                           jumps = jumps, P = 0.1,
                                           type = type)
            r <- dpseg:::recursion_linreg(d$x, d$y, maxl = 35,
                                          jumps = jumps, P = 0.1, type = type)
            expect_equal(g$S, c$S, label = paste("generic", lab))
            expect_equal(as.numeric(g$imax), as.numeric(c$imax),
                         label = paste("generic", lab))
            expect_equal(r$S, c$S, label = paste("linreg", lab))
        }
    ## wsse: the generic recursion with a weighted lm() score
    set.seed(6)
    w <- runif(35, 0.2, 3)
    wscore <- function(i, j, x, y, ...)
        -sum(w[i:j] * residuals(lm(y[i:j] ~ x[i:j], weights = w[i:j]))^2)
    for (jumps in 0:1) {
        c <- dpseg:::recursion_wsse_c(d$x, d$y, w = w, maxl = 35,
                                      jumps = jumps, P = 0.5)
        g <- dpseg:::recursion_generic(d$x, d$y, maxl = 35, jumps = jumps,
                                       P = 0.5, scoref = wscore)
        expect_equal(g$S, c$S, label = paste("wsse", jumps))
        expect_equal(as.numeric(g$imax), as.numeric(c$imax),
                     label = paste("wsse", jumps))
    }
})
