## Regenerates the frozen regression results in expected.rds.
##
## Only re-run this when a change in dpseg's output is INTENDED, and
## review the resulting test diffs before committing. Run from the
## package root with the package installed (or after
## devtools::load_all()):
##
##   Rscript tests/testthat/_data/make_expected.R

library(dpseg)
source(file.path("tests", "testthat", "helper-cases.R"))

expected <- list(
    meta = list(dpseg_version = as.character(utils::packageVersion("dpseg")),
                R_version = R.version.string,
                created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    dpseg = lapply(stats::setNames(nm = names(dpseg_cases())),
                   function(id) run_dpseg_case(dpseg_cases()[[id]])),
    estimateP = estimateP(x = od_x(), y = od_y()),
    scanP = scanP(x = od_x(), y = od_y(), P = scan_grid(),
                  plot = FALSE, verb = 0)
)

saveRDS(expected, file.path("tests", "testthat", "_data", "expected.rds"),
        version = 2)
