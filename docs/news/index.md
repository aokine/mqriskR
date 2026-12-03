# Changelog

## mqriskR 0.1.2

CRAN release: 2026-12-01

### Improvements and Corrections

#### Universal Life Insurance (Chapter 16)

- Clarified the AG 38 reserve components returned by
  [`ag38_reserve_ul()`](https://aokine.github.io/mqriskR/reference/ag38_reserve_ul.md).
- Added `total_ag38_reserve`, representing the actual reserve determined
  in Step (8) of the AG 38 procedure.
- Clarified the distinction between the total AG 38 reserve, increased
  basic reserve, and reduced deficiency reserve.
- Updated companion R scripts for Example 16.11 and Exercise 16-13.

#### Documentation

- Updated AG 38 documentation to align with the revised Seventh Edition
  of Models for Quantifying Risk.

#### Testing

- Expanded unit tests to verify AG 38 reserve components under zero and
  nonzero deficiency reserves.
- Updated tests for scalar and vectorized outputs.

### Compatibility

- Retained `final_reserve` as an alias for `increased_basic_reserve` for
  backward compatibility.
- Existing function arguments and numerical calculations remain
  unchanged.
- The AG 38 output includes an additional named field.

## mqriskR 0.1.1

CRAN release: 2026-07-27

### Improvements

#### Life Table Support

- Improved support for life table objects across many actuarial
  functions.
- Made behavior more consistent between life table and parametric
  survival model implementations.

#### Vectorization

- Added vectorized input support to many functions where appropriate.
- Standardized argument recycling across related functions while
  preserving existing scalar behavior.

#### Finite Life Tables

- Improved handling of boundary cases near the limiting age.
- Made insurance and annuity functions behave more consistently for
  finite life tables.

#### Documentation

- Reorganized documentation using descriptive actuarial topic names
  instead of chapter-based names.
- Updated shared documentation pages for improved readability.
- Improved mathematical notation, examples, and parameter descriptions.
- Removed obsolete documentation pages generated from previous
  documentation structures.

#### Code Quality

- Improved consistency across related actuarial functions.
- Reduced duplicated code where practical.
- Enhanced input validation and error handling.

#### Testing

- Expanded test coverage for edge cases and vectorized inputs.
- Improved consistency of package examples and documentation.

### Compatibility

- No breaking changes.
- Existing function names and syntax remain unchanged.
- Code written for previous versions of the package should continue to
  work.
