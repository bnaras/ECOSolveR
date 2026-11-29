## ECOSolveR 0.7.0

This release updates the bundled ECOS solver from 2.0.7 to 2.0.10, the
version the Python interface to ECOS ships. The change a user can see is
in branch and bound: ECOS 2.0.7 took an infeasible node for a solved one
and ran small mixed-integer problems to the iteration limit.

Two points on the bundled code:

* ECOS 2.0.10 calls the C library's `rand()` in its branch and bound.
  Those calls now use R's random number generator (`R_unif_index()`
  between `GetRNGstate()` and `PutRNGstate()`).

* `Authors@R` now names, with `ctb` and `cph` roles, the authors and
  copyright holders of the bundled ECOS, AMD and LDL code, and the new
  `inst/COPYRIGHTS` lists each copyright statement, the files it covers
  and its license. The list comes from an audit of the built tarball.
  The copyright and license headers of the bundled files are unmodified.
  ECOS's own C test suite, which the package never compiled, is no
  longer in the tarball.

## Test environments

* macOS 27.2.1 (aarch64), R 4.6.2, `R CMD check --as-cran`
* Alpine Linux 3.24 (x86_64, musl), R-devel r91005, gcc 15.2.0
* Fedora 44 (x86_64), R-devel r91005 built with gcc 16.2.1 and
  `-fsanitize=address,undefined,bounds-strict` (CRAN's gcc-ASAN/UBSAN
  configuration)
* Ubuntu 24.04 (aarch64, where plain `char` is unsigned), R 4.6.1,
  gcc 13.3.0
* win-builder (Windows, x86_64), R-devel

## R CMD check results

0 errors | 0 warnings | 0 notes on macOS, on Alpine and on win-builder.

On the Fedora sanitizer build there is one WARNING, "Compilation used
the following non-portable flag(s): '-Wno-alloc-size-larger-than'
'-Wno-stringop-truncation'". Those flags are in that R build's own
`CFLAGS` (they are CRAN's), not in the package. The address and
undefined-behavior sanitizers report nothing in the installation, the
examples or the tests.

On the Ubuntu aarch64 image there is one NOTE about '-Wdate-time',
'-Werror=format-security' and '-Wformat', which are in that R build's
`CFLAGS`.

## Reverse dependencies

All 14 reverse dependencies on CRAN (9 Imports, 4 Suggests, 1 Enhances)
were checked with ECOSolveR 0.6.2 and with 0.7.0. All 14 are OK with
both, with the same test counts. Details are in `revdep/README.md` of
the source repository.
