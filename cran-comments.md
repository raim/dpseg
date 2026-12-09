## Submission

dpseg 0.1.4: bug fix and maintenance release, the first update since
0.1.1 (2020). See NEWS.md. Repository and bug reports moved to GitHub.

## R CMD check results

0 errors | 0 warnings | n notes

Local: Ubuntu 24.04, R 4.3.3, `R CMD check --as-cran`.
GitHub Actions: ubuntu-latest (release, devel), macos-latest (release),
windows-latest (release). <!-- fill in once the workflow has run -->
win-builder (devel, release): <!-- fill in -->

Notes seen locally that come from the local setup, not the package:

* checking for future file timestamps: unable to verify current time
* compilation flags: '-mno-omit-leaf-frame-pointer' (Ubuntu's R build)
* HTML validation skipped: no command 'tidy' found

## Reverse dependencies

SherlockHolmes (imports dpseg). <!-- check with revdepcheck::revdep_check() -->
The default dpseg() results are unchanged in this release (frozen by the
new tests), so no breakage is expected.
