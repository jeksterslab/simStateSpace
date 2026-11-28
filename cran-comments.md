## Release summary

This is a patch update (1.2.16 -> 1.2.17).

- The package is now under the MIT license (was GPL (>= 3)).
- `Depends: R (>= 4.3.0)` (was R >= 4.1.0): on Windows, R 4.2 cannot link the matrix logarithm.
- New functions since 1.2.16: `ExpMat()`, `LogMat()`, `CompanionMat()`, `CTVAR2SSM()`, `SSM2LinSDE()`,
  and `LinSDECovDeltaT()`.
- Bug fix: `SSMInterceptY()` and `LinSDEInterceptY()` had the wrong sign (since 1.2.15).
- All `Sim*` functions share one simulation kernel; the same seed gives the same data as before.
- Faster `as.data.frame()` and `as.matrix()`; the output is the same as before.
- No exported function was removed or renamed.

## Test environments

- Linux (x86_64, Apptainer image), R 4.6.2: `R CMD check --as-cran`, Status: 2 NOTEs, both from the
  local image (non-portable compilation flags set by the image; no HTML Tidy).
- win-builder, Windows (ucrt): R-devel (2026-11-17 r90926), R-release 4.6.2, R-oldrelease 4.5.3:
  Status: OK.
- R-hub (GitHub Actions: rhub 1 essential, rhub 2 memory): TODO, from the runs at PUB.

## R CMD check results

0 errors | 0 warnings | 0 notes (win-builder: R-devel, R-release, R-oldrelease; Linux, R 4.6.2, apart from
the two NOTEs of the local image above).

## Reverse dependencies

Checked with `R CMD check --as-cran` of the CRAN versions against 1.2.16 and 1.2.17:

- bootStateSpace 1.0.3: no new problems (same check results as with 1.2.16)
- cTMed 1.0.10: no new problems (same check results as with 1.2.16)
- fitVARMxID 1.0.6: no new problems (same check results as with 1.2.16)
- metaDyn 1.0.4 (Suggests): no new problems (same check results as with 1.2.16)
