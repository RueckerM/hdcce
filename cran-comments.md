## Resubmission
This is a resubmission. Following the reviewer's comments:
* The options() are restored at the very end chunk of the vignette.

* The example in generate_data() is no longer wrapped in \dontrun{}; it runs
  in well under 5 seconds.
* The example no longer writes to the working directory; the save() calls
  have been removed. No function in the package writes to the file system.

## Submission

This is a new submission. The package implements the estimation and inference
procedures for high-dimensional panel data models with interactive fixed effects
proposed in Ruecker, Vogt, Linton and Walsh (2025), Quantitative Economics
16(4), 1457-1509, <doi:10.3982/QE2308>.

## Test environments

* local: macOS 14, R 4.4.1
* win-builder: R-devel and R-release

## R CMD check results

0 errors | 0 warnings | 1 note

The note is "New submission". 