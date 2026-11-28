## R CMD check results

On Arch Linux (x86_64) with R 4.6.2 Patched, `R CMD check --as-cran` on
the source tarball, with the tests and the PDF manual, reported 0 errors,
0 warnings and 2 notes with remote incoming checks enabled. The test
suite ran 38,577 passing expectations with zero failures, warnings or
skips. The network-enabled URL check passed for the package sources.

- The CRAN incoming check identifies a new submission and suggests
  appending `/issues` to `BugReports`. The configured GitLab work-item
  URL returned HTTP 200. The suggested path redirected to sign-in.
- The compilation flags named in the note come from this Arch Linux R
  installation's default `CFLAGS`.

## Test environments

* Local: Arch Linux, R 4.6.2
* GitHub Actions: macOS-latest (R-release)
* GitHub Actions: windows-latest (R-release)
* GitHub Actions: ubuntu-latest (R-release, R-devel, R-oldrel-1)

## Downstream dependencies

None (new package).
