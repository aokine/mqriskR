# mqriskR

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/mqriskR)](https://CRAN.R-project.org/package=mqriskR)
<!-- badges: end -->

**mqriskR** provides a comprehensive collection of functions for actuarial mathematics and life contingency modeling. It supports actuarial present values, premiums, reserves, pensions, multiple-life models, multiple-decrement models, mortality improvement, and both life table and parametric survival model calculations using standard actuarial notation.


The package is designed to support actuarial education, professional exam preparation, research, and reproducible actuarial analysis.



## Installation

Install the stable release from CRAN:

```r
install.packages("mqriskR")
```

Or install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("aokine/mqriskR")
```

## Example

Compute the actuarial present value of a whole life annuity under a uniform distribution of deaths.

```r
library(mqriskR)

ax(
  x = 40,
  i = 0.05,
  model = "uniform",
  omega = 100
)
```

## Main Features

- Life insurance present values
- Life annuities (discrete, continuous, and m-thly)
- Premium calculations
- Policy reserve calculations
- Pension mathematics
- Survival probabilities
- Multiple-life models
- Multiple-decrement models
- Mortality improvement projections
- Spot interest rate models
- Variable interest models
- Support for both life tables and parametric survival models
- Functions using standard actuarial notation

## Latest Release (Version 0.1.2)

Version 0.1.2 builds on the improvements introduced in
Version 0.1.1, with further refinements to package
functionality, documentation, and numerical examples.

Highlights include:

- Improved support for life table objects
- Expanded vectorized input support
- Improved handling of finite life tables
- More consistent behavior across related functions
- Enhanced input validation and error handling
- Clarified AG 38 reserve calculations for universal life insurance
- Improved documentation and expanded unit test coverage
- Updated companion R scripts to align with the Seventh
  Edition of Models for Quantifying Risk

Existing function arguments and numerical behavior remain
unchanged. The AG 38 reserve calculation now includes an
additional named output for the total AG 38 reserve.

For a complete history of package updates, see [NEWS.md](NEWS.md).

## Intended Audience

The package is intended for:

- Actuarial students preparing for professional examinations
- University instructors teaching actuarial mathematics
- Researchers developing actuarial methods
- Practicing actuaries requiring transparent and reproducible calculations

## Documentation

Complete documentation for all exported functions is available on the pkgdown website:

https://aokine.github.io/mqriskR/

## References

The methods implemented in **mqriskR** are based on standard actuarial references, including:

- Camilli, S. J., Duncan, I., and London, R. L. (2014). *Models for Quantifying Risk* (6th ed.). ACTEX Publications.

- Dickson, D. C. M., Hardy, M. R., and Waters, H. R. (2020). *Actuarial Mathematics for Life Contingent Risks* (2nd ed.). Cambridge University Press.
