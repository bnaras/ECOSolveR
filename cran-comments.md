## ECOSolveR 0.7.1

This release fixes the installation failure of 0.7.0 on
r-devel-linux-x86_64-fedora-clang ("ar: libamd.a: file format not
recognized"), which Prof. Ripley traced to parallel make.

The cause is in the makefile of the bundled ECOS: its rule for the AMD
objects has two targets, so under parallel make the recipe that builds
`external/amd/libamd.a` and unpacks it ran twice at the same time. That
makefile now has `.NOTPARALLEL:`, so the rule runs once; the sub-makes
in `external/` still compile in parallel. The rule is the same in 0.6.2
and earlier.

Nothing else changes: the C and R sources are those of 0.7.0.

## Test environments

Each installation below was run under parallel make, and each install
log shows the AMD library built once.

* macOS 27.2.1 (aarch64), R 4.6.2, `R CMD check --as-cran`,
  `MAKEFLAGS=-j16`
* Alpine Linux 3.24 (x86_64, musl), R-devel r91005, gcc 15.2.0,
  GNU make 4.4.1, `MAKEFLAGS=-j48`
* Fedora 44 (x86_64), R-devel r91005 built with gcc 16.2.1 and
  `-fsanitize=address,undefined,bounds-strict` (CRAN's gcc-ASAN/UBSAN
  configuration), GNU make 4.4.1, `MAKEFLAGS=-j48`

The submitted tarball was also checked on win-builder (R-devel): OK.

The Ubuntu aarch64 check reported for 0.7.0 was not repeated for this
change to the makefile.

## R CMD check results

0 errors | 0 warnings | 1 note on macOS and on Alpine. The NOTE is
"Days since last update: 1".

On the Fedora sanitizer build there is the same NOTE and one WARNING,
"Compilation used the following non-portable flag(s):
'-Wno-alloc-size-larger-than' '-Wno-stringop-truncation'". Those flags
are in that R build's own `CFLAGS` (they are CRAN's), not in the
package. The address and undefined-behavior sanitizers report nothing
in the installation, the examples or the tests.

## Reverse dependencies

All 14 reverse dependencies on CRAN (9 Imports, 4 Suggests, 1 Enhances)
were checked with ECOSolveR 0.6.2 and with 0.7.0. All 14 are OK with
both, with the same test counts. Details are in `revdep/README.md` of
the source repository. They were not checked again for 0.7.1, which
changes only how the bundled library is built.
