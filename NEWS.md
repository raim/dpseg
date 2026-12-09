# dpseg 0.2.0

Ease-of-use release: score and penalty choice, a fixed number of
segments, and selection of single segments. Results of existing calls
do not change, except for an explicit `minl = 2` (see below).

## New features

* `type = "sse"`: the residual sum of squares as score,
  `-(Syy - Sxy^2/Sxx)`, calculated from the running sums in the C++
  recursion (also in the R recursions, for checks). Unlike the default
  `type = "var"` (`"sse"` divided by `n - 1`) it grows with segment
  length, and with `jumps = TRUE` it gives the same break-points as
  `strucchange::breakpoints()`; no precomputed `-SSE` score matrix is
  needed anymore.
* `type = "wsse"` with `dpseg(..., weights = )`: the weighted residual
  sum of squares of a weighted linear regression, `-sum(w * r^2)`, from
  weighted running sums in C++ (also with `K`, `P = "bic"` and
  `penaltyPath()`). With weights `1/sigma_i^2` it handles a noise level
  that changes along x, e.g. log-transformed growth curves or counts,
  where `P = "bic"` with one noise level over-segments the noisy part.
  By default the weights are `1/estimateNoise(x, y, local = TRUE)`.
* `estimateNoise(..., local = TRUE)`: a local noise variance per data
  point from a rolling window of pseudo-residuals (`k = 51`; robust
  clipped mean for method "mad"); `estimateNoise(..., weights = )` for
  weighted pseudo-residuals.
* `dpseg(..., K = )`: the best segmentation into exactly `K` segments,
  by a dynamic programming recursion over the number of segments
  (C++, for all score types and for score matrices). The total score is
  returned as `score`.
* `dpseg(..., P = "bic")`: penalty `P = 3 sigma^2 log(N)` from the data,
  with `type = "sse"` (the default type when `P = "bic"`) or `"wsse"`.
  The rule assumes a constant noise level (documented, with the
  log(OD) example).
* `selectP()`: the penalty rule behind `P = "bic"`, with the factor `c`
  and the noise variance `sigma2` as arguments, and a floor for
  noise-free data.
* `estimateNoise()`: noise variance from the pseudo-residuals of Gasser
  et al. (1986), which remove local linear trends; method `"mad"`
  (default, robust to break-points and outliers), `"diff"` or
  `"spline"` (the value of `estimateP()`, which is unchanged).
* `penaltyPath()`: all distinct segmentations over a range of P (CROPS
  algorithm), with their P intervals, numbers of segments and total
  scores; `plot()` shows the number of segments against P and the
  score against the number of segments ("elbow"), `print()` the table.
* `selectSegment()`: the steepest, flattest, first, last or longest
  segment of a result, optionally only among segments with a minimal
  number of points or r-squared; e.g. the maximal growth rate from the
  steepest segment of log(OD).
* `minl = 2` is now allowed (it was raised to 3 with a warning), for
  custom score matrices, where 2-point segments can be meaningful;
  `minl < 2` is raised to 2. Calls with an explicit `minl = 2` now
  return different results.
* Documented the custom score path, `dpseg(y = SCR)` with a
  user-supplied score matrix (section "Custom scores" in `?dpseg`, and
  a multivariate example with 2-point segments in the vignette).

* New `diagnoseNoise()` checks whether the noise is constant, follows
  the level of the data or changes along x, and whether it is
  autocorrelated, and recommends a score (`type="sse"` or `"wsse"`,
  with noise-model weights) and a penalty rule (`P="bic"` or the
  penalty path). It only recommends; no defaults change. `print` and
  `plot` methods.

## Bug fixes

* `dpseg(..., store.matrix = TRUE)` failed when more than one NA or
  infinite y value was removed; the score matrix is now rebuilt once
  after all removed points are added back.
* With only two finite data points, `minl` could drop to 1; `dpseg`
  now returns `NULL` with the warning "not enough data", as documented.

## Tests

* Property tests: exact K and the penalized optimum equal brute-force
  enumeration on small data (all score types, `jumps` TRUE and FALSE,
  `minl` 2 and 3); the optimum beats random segmentations; noiseless
  piecewise linear data gives the true breakpoints; segment statistics
  equal `lm()` and weighted `lm()`; the R recursions equal the C++
  recursions for every score type, including wsse.
* Tests of argument errors and warnings, plots and `movie()`. Test
  coverage (covr, R and C++) is 98.6%.

## Deprecated and removed

* `dpseg_old()` is deprecated and will be removed in 0.3.0; use
  `dpseg()`.
* Removed unused internal code: the C++ recursions `scoref_c` and
  `scoref_oldc`, the R recursion `recursion_old` with its `scorexy_*`
  helpers, and the unused alternatives in R/old.R (`fitscored`,
  `fitscorel`, `scoref_oldr`). None of them was exported or called by
  `dpseg()`.

## Documentation

* The vignette is split into four: the general introduction
  (`vignette("dpseg")`: theory, the score types including sse and wsse,
  choosing P by rule, a fixed number of segments, the penalty path,
  and the equivalence with `strucchange::breakpoints()`), and three
  applications: `vignette("growthcurves")` (growth rates,
  `selectSegment()`, noise that changes along the curve, wsse),
  `vignette("genomic")` (RNA-seq coverage, count weights, BIC vs the
  penalty path, piecewise linear vs constant) and
  `vignette("customscores")` (score matrices, a Kullback-Leibler score
  for community composition, 2-point segments).
* New example data `rnaseq`: RNA-seq coverage of a yeast locus (2 kB),
  derived from the example data of segmenTier (Machne et al. 2017).
* Suggests strucchange, used in tests that check `type = "sse"`
  against `strucchange::breakpoints()`.

# dpseg 0.1.4

First CRAN release since 0.1.1 (2020); it also contains the unreleased
changes of 0.1.2 and 0.1.3 (summarised below from the git history).

## Bug fixes

* `dpseg()` now checks its arguments: an unknown `type` (e.g. a typo
  such as `"vra"`) is an error instead of silently producing a
  meaningless segmentation; `P` must be a single finite number (negative
  values remain allowed); `x` and `y` must be numeric. Precomputed
  scoring matrices and custom `scoref`/`recursion` are not affected.
* `type = "cor"`: the R recursion `recursion_linreg()` scored the signed
  Pearson correlation, while the default C++ recursion and the generic
  scorer use its absolute value, as documented in the vignette
  (|r| = sqrt(R^2)). All three now agree. The default `dpseg()` path (C++)
  is unchanged, so results of `dpseg()` do not change.
* Package documentation now uses the roxygen `"_PACKAGE"` sentinel
  (`?"dpseg-package"`); this removes the "docType '_PACKAGE' is
  unrecognized" warnings of R CMD check. `?dpseg` documents the function.

## New and improved

* `citation("dpseg")` returns a reference with the CRAN DOI
  10.32614/CRAN.package.dpseg; `CITATION.cff` added for GitHub and Zenodo.
* testthat (edition 3) test suite that freezes the segmentations of
  0.1.3 on `oddata` and checks the R, C++, generic and matrix recursions
  against each other; GitHub Actions R CMD check on Linux, macOS and
  Windows.
* Repository and bug reports moved to GitHub
  (<https://github.com/raim/dpseg>); GitLab stays as a mirror.
* Suggests now lists bookdown and rmarkdown, which the vignette uses.
* Vignette: the introduction credits the problem to Stone (1961) and its
  dynamic programming solution to Bellman (1961); Gluss (1962) and
  Bellman & Roth (1969) added to related work.

## Changes since 0.1.1 (versions 0.1.2 and 0.1.3, not on CRAN)

* `plot.dpseg()`: new argument `vlines`; the model is drawn at
  equispaced points (`res`).
* `print.dpseg()` shows head and tail for many segments.
* `estimateP()` handles ties in x.
* `addLm()` bug fixes.
* `dpseg()` checks that x and y have the same length; horizontal
  (Syy = 0) and vertical (Sxx = 0) segments are handled consistently and
  warned about once.
* Vignette extended: choice of scoring functions, discrete jumps,
  horizontal/vertical lines, correlation and R-squared.
