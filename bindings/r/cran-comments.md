## Submission

This is a new submission.

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission.

The local check also reports two notes that are artefacts of the checking
machine rather than the package: "unable to verify current time" (no network
access) and HTML validation messages about `<main>` from an older `tidy`.

## Rust

This package contains Rust source code and follows the CRAN policy in
"Using Rust in CRAN packages":

* `SystemRequirements: Cargo (Rust's package manager), rustc >= 1.82`.
  `configure` and `configure.win` check for `cargo` and `rustc`, look in
  `~/.cargo/bin` as well as on the `PATH`, verify the minimum supported Rust
  version, and report both versions in the installation log before
  compilation starts.
* All Cargo dependencies are vendored in `src/rust/vendor.tar.xz` (18 crates,
  produced by `cargo vendor` and unmodified, so their checksums verify). The
  build unpacks them and compiles with `--offline -j 2`, so nothing is
  downloaded at install time.
* `CARGO_HOME` is set to a temporary directory inside the package's `src/`
  during the build and is removed afterwards; nothing is written to the
  user's home directory.
* The vendored crates are licensed MIT or Apache-2.0; their authors and
  licences are listed in `inst/AUTHORS`, and "Authors of the dependency Rust
  crates" are listed as copyright holders in `Authors@R`.
* Examples, tests and the vignette use at most 2 threads.

## Test environments

`R CMD check --as-cran` on:

* GitHub Actions: ubuntu-latest (R release, R oldrel-1), macos-latest
  (R release), windows-latest (R release)
* Local: macOS 15.1 (aarch64), R 4.4.2, rustc 1.95.0
* Local: Rocky Linux 9 (x86_64), R 4.4, rustc 1.98.1

Also on GitHub Actions: installation with the minimum supported rustc, 1.82,
and a check that the R, Python and command-line interfaces return identical
convergence groups.
