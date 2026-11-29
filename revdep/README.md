# Reverse Dependency Check Results

**Date:** 2026-11-29
**Branch:** ecos-2.0.10 (commit 7899919), ECOSolveR 0.7.0
**Baseline:** ECOSolveR 0.6.2 (CRAN)
**R version:** 4.6.2 (2026-10-29)
**Platform:** aarch64-apple-darwin23 (macOS Golden Gate 27.2.1)

## Summary

14 reverse dependencies checked (9 Imports, 4 Suggests, 1 Enhances).
All 14 are `Status: OK` with ECOSolveR 0.7.0, as they are with 0.6.2.
0 new problems.

## Method

The CRAN source of each package was checked twice with
`R CMD check --no-manual`: once with ECOSolveR 0.6.2 and once with
0.7.0 first on the library path. Each run recorded which ECOSolveR it
loaded.

## Results

| Package | Version | Uses ECOSolveR in | 0.6.2 | 0.7.0 | Tests with 0.7.0 |
|---------|---------|-------------------|-------|-------|------------------|
| BsplineQuantReg | 0.2.6 | Imports | OK | OK | |
| BsplineQuantRegGui | 0.2.3 | Imports | OK | OK | FAIL 0, PASS 2 |
| CVXR | 1.9.3 | Enhances | OK | OK | FAIL 0, PASS 1462 |
| EmpiricalDynamics | 0.1.9 | Suggests | OK | OK | FAIL 0, PASS 296 |
| highOrderPortfolios | 0.1.1 | Imports | OK | OK | FAIL 0, PASS 10 |
| HonestDiD | 0.2.8 | Imports | OK | OK | |
| MOSAlloc | 1.2.6 | Imports | OK | OK | FAIL 0, PASS 88 |
| rdborrow | 0.0.5.1 | Imports | OK | OK | FAIL 0, PASS 662 |
| ROI.plugin.ecos | 1.0-2 | Imports | OK | OK | |
| SCMs | 0.1.1 | Imports | OK | OK | FAIL 0, PASS 399 |
| scpi | 4.0.1 | Imports | OK | OK | FAIL 0, PASS 143 |
| spBPS | 2.0-1 | Suggests | OK | OK | |
| VIM | 7.3.1 | Suggests | OK | OK | |
| WpProj | 0.3.1 | Suggests | OK | OK | FAIL 0, PASS 886 |

The test counts are the same with 0.6.2 for every package. An empty
cell means the package reports no testthat summary.

## Details

### SCMs 0.1.1

When four checks ran at once, the check with 0.7.0 had two test
errors, both `serverSocket(port = 11842)`: "creation of server socket
failed", inside SCMs's own fork-cluster tests
(`test-spec-curve.R:505`, `:538`). That is a port clash between
concurrent checks. Checked alone with 0.7.0, SCMs is `Status: OK`,
FAIL 0, PASS 399.

## Conclusion

ECOSolveR 0.7.0 bundles ECOS 2.0.10 in place of 2.0.7. The change a
user can see is in branch and bound: small mixed-integer problems that
ran to the iteration limit and returned exit flag 10 or 11 now return
0 or 1. No reverse dependency's check or test count changes.
