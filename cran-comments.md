## Submission

First submission of 'mstate2' to CRAN.

## Test environments

* Local: Ubuntu, R 4.3.3 (`R CMD check --as-cran`, vignettes built).
* To do before submitting: win-builder (R-devel and R-release) and R-hub
  (`rhub::rhub_check()`), and update this list with their results.

## R CMD check results

0 errors | 0 warnings | 1 note

* `New submission`.

The vignettes are precompiled (`vignettes/*.Rmd.orig` -> `vignettes/*.Rmd`,
see `vignettes/precompile.R`, excluded from the build) because the DIVINE
analyses take about 25 minutes; the built vignettes only read figures and
printed output, so they check quickly.

Local warnings not related to the package (absent on CRAN machines):
the container has no UTF-8 locale and no `qpdf`.

## Downstream dependencies

None (new package).
