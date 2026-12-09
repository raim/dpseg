## Shared test inputs. Used by the tests and by
## _data/make_expected.R, which freezes the 0.1.3 outputs.

od_x <- function() oddata$Time
od_y <- function() log(oddata$A5)

## small simulated piecewise-linear series (3 segments, 60 points)
sim_xy <- function(seed = 1) {
    set.seed(seed)
    x <- 1:60
    y <- c(1:20 * 0.5, 10 - (1:20) * 0.3, 4 + (1:20) * 0.8) +
        stats::rnorm(60, sd = 0.3)
    list(x = x, y = y)
}

## dpseg() regression cases: scoring type x jumps x penalty P
dpseg_cases <- function() {
    Ps <- list(var = c(1e-4, 1e-3), r2 = c(-0.01, 0.01), cor = c(-0.001, 0.001))
    cases <- list()
    for (type in names(Ps))
        for (jumps in c(FALSE, TRUE))
            for (P in Ps[[type]]) {
                id <- paste0(type, "_jumps", jumps, "_P", format(P))
                cases[[id]] <- list(type = type, jumps = jumps, P = P)
            }
    cases
}

run_dpseg_case <- function(case) {
    res <- dpseg(x = od_x(), y = od_y(), type = case$type,
                 jumps = case$jumps, P = case$P, verb = 0)
    list(segments = res$segments, S = res$S, imax = res$imax,
         traceback = res$traceback)
}

scan_grid <- function() c(1e-4, 1e-3, 1e-2)

expected_results <- function()
    readRDS(test_path("_data", "expected.rds"))
