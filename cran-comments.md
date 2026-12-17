## Release summary

This is a minor update (1.2.16 -> 1.3.0).

- The package is now under the MIT license (was GPL (>= 3)).
- `Depends: R (>= 4.3.0)` (was R >= 4.1.0): on Windows, R 4.2 cannot link the matrix logarithm.
- New functions since 1.2.16:
  - matrix functions and continuous-time models: `ExpMat()`, `LogMat()`, `CompanionMat()`, `CTVAR2SSM()`,
    `SSM2LinSDE()`, `LinSDECovDeltaT()`;
  - observation schedules and missing data: `ScheduleRandom()`, `ScheduleExp()`, `ScheduleBurst()`, `SimMissing()`;
  - panel models in state space form: `CLPM2SSM()`, `RICLPM2SSM()`, `STARTS2SSM()`, `LCS2SSM()`, `LCMSR2SSM()`,
    `GCLM2SSM()`, `CTPanel2SSM()`, and the simulators `SimSSMRICLPM()`, `SimSSMLCS()`, `SimSSMLCMSR()`;
  - moments and model comparison: `RealizedMoments()`, `SSMMomentsWide()`, `SSMPulse()`, `SSMPseudoTrue()`;
  - model fitting code, returned as text: `SSM2Lavaan()`, `SSM2OpenMx()`, `SSM2Dynr()`. The packages they write code
    for are not needed to run them.
- The continuous-time simulators accept irregular and person-specific intervals (`delta_t`).
- Changed data for simulations with covariates (`type` 1 and 2): the covariate effect on the latent variables starts at
  the second occasion, and in the continuous-time simulators covariates enter the drift. `NEWS.md` describes both.
- More input checks: invalid arguments that gave wrong results or ended the R session are now errors.
- Bug fix: `SSMInterceptY()` and `LinSDEInterceptY()` had the wrong sign (since 1.2.15).
- All `Sim*` functions share one simulation kernel; without covariates (`type = 0`), the same seed gives the same data as
  before.
- Faster `as.data.frame()` and `as.matrix()`; the output is the same as before.
- `Suggests` adds lavaan and OpenMx and drops expm; lavaan and OpenMx are used only in tests that skip on CRAN
  and when a package is not installed. dynr stays in `Suggests` and GNU GSL in `SystemRequirements`, as in
  1.2.16; the tests that fit the code of `SSM2Dynr()` run only where dynr and GSL are installed.
- No exported function was removed or renamed.

## Test environments

- Linux (x86_64, Apptainer image, Ubuntu 26.04), R 4.6.2: `R CMD check --as-cran` (2026-12-10):
  Status: 2 NOTEs, both from the local image (non-portable compilation flags set by the image; no HTML Tidy).
- win-builder, Windows (ucrt), 2026-12-10: R-devel (2026-12-09 r91045), R-release 4.6.2, R-oldrelease 4.5.3:
  Status: OK.
- R-hub: TO RERUN after the public release of the final 1.3.0. 1.2.17 (GitHub Actions, 2026-11-27): ubuntu-release,
  ubuntu-next, ubuntu-clang, ubuntu-gcc16, nosuggests, donttest, gcc-asan, valgrind, rchk, m1-san, atlas, blis,
  mkl, clang23, gcc16, lto, nold, vnu: Status: OK.
  clang-asan, clang-ubsan, debian-clang: Status: 1 NOTE, the non-portable flag `-Wp,-D_FORTIFY_SOURCE=3` set
  by the R-hub containers, not by the package; no sanitizer errors.

## R CMD check results

0 errors | 0 warnings | 0 notes (win-builder: R-devel, R-release, R-oldrelease; Linux, R 4.6.2, apart from
the two NOTEs of the local image above).

## Reverse dependencies

Checked with `R CMD check --as-cran` of the CRAN versions, and of fitVARMxID 1.1.0, against 1.2.16 and
1.3.0 (2026-12-09). The final 1.3.0 changes only the `converged` element of `SSMPseudoTrue()` (new in
this release, used by no reverse dependency) and test skips:

- bootStateSpace 1.0.3: no new problems (same check results as with 1.2.16)
- cTMed 1.0.10: no new problems (same check results as with 1.2.16)
- fitVARMxID 1.0.6: no new problems (same check results as with 1.2.16)
- fitVARMxID 1.1.0: no new problems (Status: OK with both versions)
- metaDyn 1.0.4 (Suggests): no new problems (same check results as with 1.2.16)
