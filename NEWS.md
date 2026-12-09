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
