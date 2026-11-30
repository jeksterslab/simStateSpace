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
- R-hub (GitHub Actions, 2026-11-27): ubuntu-release, ubuntu-next, ubuntu-clang, ubuntu-gcc16, nosuggests,
  donttest, gcc-asan, valgrind, rchk, m1-san, atlas, blis, mkl, clang23, gcc16, lto, nold, vnu: Status: OK.
  clang-asan, clang-ubsan, debian-clang: Status: 1 NOTE, the non-portable flag `-Wp,-D_FORTIFY_SOURCE=3` set
  by the R-hub containers, not by the package; no sanitizer errors.

## R CMD check results

0 errors | 0 warnings | 0 notes (win-builder: R-devel, R-release, R-oldrelease; Linux, R 4.6.2, apart from
the two NOTEs of the local image above; R-hub: OK, apart from the
containers' flag NOTE above).

## Reverse dependencies

Checked with `R CMD check --as-cran` of the CRAN versions against 1.2.16 and 1.2.17:

- bootStateSpace 1.0.3: no new problems (same check results as with 1.2.16)
- cTMed 1.0.10: no new problems (same check results as with 1.2.16)
- fitVARMxID 1.0.6: no new problems (same check results as with 1.2.16)
- metaDyn 1.0.4 (Suggests): no new problems (same check results as with 1.2.16)
