# ridgeShift: Maintenance and Compatibility

## Development status

This document records maintenance expectations for
ridgeShift version 0.1.2.

The software remains under academic development.
No public or CRAN release is claimed.

## Public API

The eight exported rs_* functions constitute the
documented public interface.

Changes to function arguments, return values,
or documented behavior must be recorded in NEWS.md.

Internal implementation details are not part of
the guaranteed public interface.

## Function documentation

The package currently uses handwritten Rd files.

Each exported function must have a corresponding
parseable Rd file with an alias, usage, arguments,
and a return-value section.

When public function arguments or returned objects
change, the corresponding help files must be reviewed.

Roxygen2 migration is optional.

A future migration should preserve documented usage,
examples, returned values, and namespace behavior.

## Test independence

Regression tests should not depend on test-file order,
untracked local files, or objects created by other tests.

Tests should use reproducible random seeds where needed.

Global RNG settings must be restored when restoration
is part of the tested functionality.

Temporary files and graphics devices should be cleaned
up after the tests using them.

The Stage 22 audit exercises the complete tests in
normal and reversed test-file order.

These tests provide evidence of order robustness,
but do not establish independence in every environment.

## Supported R versions

The development DESCRIPTION does not contain a Depends field.
No explicit minimum R version was identified in the development DESCRIPTION.

The development environment uses R 4.4.1.

Compatibility with historical R releases is not
established merely by successful checks on newer R.

Before public distribution, verify the intended
oldest supported R release with an actual interpreter,
or declare a minimum version supported by evidence.

## Continuous integration

The existing GitHub Actions workflow is maintained
locally and is not modified by this update.

Hosted continuous integration has not yet been run.

The workflow should be executed and reviewed before
claiming hosted automated compatibility.

GitHub publication remains deferred.

## Statistical and research integrity

Maintenance updates must not silently change model
updating methods, statistical assumptions, selection
rules, simulation designs, or research results.

## Version 0.1.2 maintenance contract

The maintenance-development implementation preserves
the public interfaces and statistical methodology
of the original research package.

### Allocation arithmetic

Let `m` denote the target-development sample size and `a`
the adaptation proportion. The adaptation sample size follows
mathematical flooring of `x = m * a`, with stabilization
near integer boundaries. Let `r = round(x)` and
`tol = .Machine$double.eps * max(1, abs(x))`.
If `abs(x - r) <= tol`, use `floor(r)`;
otherwise use `floor(x)`. The remaining observations
form the validation sample.

For `m = 660` and `a = 0.70`, the allocation contains
462 adaptation observations and 198 validation observations.
Ordinary rounding does not replace flooring. Products outside
the stated near-integer tolerance retain the flooring convention.
Floating-point inputs within the tolerance cannot in general
distinguish a deliberately noninteger allocation from representation
error at a mathematical integer boundary.

### Graphical rendering and restoration

The package's base R plotting methods adjust margins,
annotation spacing and text scaling to the available
graphics-device dimensions. Allocation sensitivity plots
reserve separate legend space. Risk-comparison plots
adjust scenario labels, subtitles and explanatory footers.

Plots are drawn on the active graphics device. In RStudio,
use the Plots pane. If the available plotting region is
insufficient, the methods return an informative error;
enlarge the device before plotting again.

For stable initialized graphics, the monitored explicit
settings and corresponding margins are restored after rendering
or a plotting error. If base R initializes a previously
uninitialized plotting region, effective character height
and physical margins may be recalculated. Explicit line margins,
character scaling and margin expansion remain the governing
settings. The implementation does not promise preservation
of every derived graphical parameter.

### Report version metadata

Report subtitles obtain the package version from the
loaded namespace using
`as.character(base::getNamespaceVersion("ridgeShift"))`.
Version identification must not depend on a manually
maintained display string.

### Regression and release verification

The accepted numerical and graphical maintenance checkpoints
include regression coverage for integer-boundary allocations,
device-aware rendering, informative plotting-space errors
and graphical-state restoration.

The accepted M2 verification established 944 passing
automated expectations across 60 test blocks and
21 representative plot-device configurations.
Three financial-data plots passed manual visual inspection.
These are checkpoint-specific verification results,
not guarantees for every graphics device or statistical input.

Preserve historical research results and the frozen
0.1.0 archive. Development verification archives
are not designated public releases.

Final manual, vignette and cross-platform release
verification must be completed separately before
designating a maintenance release.

