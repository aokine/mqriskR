
# mqriskR

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/mqriskR)](https://CRAN.R-project.org/package=mqriskR)
[![Documentation](https://img.shields.io/badge/docs-pkgdown-blue.svg)](https://aokine.github.io/mqriskR/)
<!-- badges: end -->

**mqriskR** is an R package for actuarial mathematics, life
contingency modeling, and quantitative risk analysis.

The package provides a comprehensive collection of functions for
survival models, life tables, insurance and annuity valuation,
premium calculations, policy reserves, multiple-life models,
multiple-decrement models, universal life insurance, profit analysis,
and pension valuation.

Designed around standard actuarial notation, `mqriskR` connects
actuarial theory with practical computation and supports actuarial
education, professional exam preparation, research, and reproducible
actuarial analysis.


## Installation

Install the stable release from CRAN:

```r
install.packages("mqriskR")
```

Alternatively, install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("aokine/mqriskR")
```

Load the package:

```r
library(mqriskR)
```


## Quick Start

### Parametric Survival Models

Compute actuarial present values and net premiums under
De Moivre's mortality model (uniform distribution of deaths).

```r
# Whole life insurance
Ax(
  x = 40,
  i = 0.05,
  model = "uniform",
  omega = 100
)

# Whole life annuity-due
adotx(
  x = 40,
  i = 0.05,
  model = "uniform",
  omega = 100
)

# Annual net premium
Px(
  x = 40,
  i = 0.05,
  model = "uniform",
  omega = 100
)
```

The function names follow standard actuarial notation,
making it easier to translate mathematical expressions
into R computations.


### Life Table Calculations

The package also supports actuarial calculations using
life table data.

```r
# Load the mortality data included with the package
lt_data <- read.csv(
  system.file(
    "extdata", "LifeTable.csv",
    package = "mqriskR"
  )
)

# Close the life table
lt_data_closed <- rbind(
  lt_data,
  data.frame(
    x = max(lt_data$x) + 1,
    lx = 0
  )
)

# Construct a life table object
lt <- life_table(
  x = lt_data_closed$x,
  lx = lt_data_closed$lx
)
```

Many functions support vectorized inputs, allowing
actuarial quantities to be computed simultaneously
for multiple ages.

```r
ages <- c(20, 40, 60, 80)

data.frame(
  Age = ages,
  Ax = Ax(x = ages, i = 0.06, tbl = lt),
  adotx = adotx(x = ages, i = 0.06, tbl = lt),
  Px = Px(x = ages, i = 0.06, tbl = lt)
)
```

This provides a convenient framework for constructing
actuarial tables, comparing insurance contracts, and
investigating the effects of different model assumptions.


## Main Features

### Interest Theory and Survival Models

- Interest and discount calculations
- Parametric survival models
- Mortality and survival probabilities
- Ultimate and select life tables
- Mortality improvement and projections
- Variable and spot interest rate models

### Insurance and Annuity Valuation

- Whole life, term, endowment, pure endowment, and
  deferred insurance
- Whole life, temporary, and deferred life annuities
- Discrete, continuous, and fractional-payment models
- Second moments and variances of insurance present
  value random variables
- Actuarial identities and approximation methods
- Uniform distribution of deaths and Woolhouse
  approximations

### Insurance Pricing and Reserving

- Net premium calculations
- Gross premium calculations incorporating expenses
- Limited-payment insurance premiums
- Expected values and variances of loss random variables
- Prospective and retrospective policy reserves
- Modified and fractional-duration reserves
- Gross premium and expense reserves
- Mortality, interest, and expense gain and loss analysis

### Multiple-Life and Multiple-Decrement Models

- Joint-life and last-survivor models
- Contingent insurance and reversionary annuities
- Multiple-decrement tables and probabilities
- Associated single-decrement models
- Multiple-decrement insurance and annuity valuation
- Multi-state actuarial models

### Advanced Actuarial Applications

- Universal life insurance
- Equity-indexed universal life insurance
- Secondary guarantee reserve calculations
- Profit testing and profitability analysis
- Pension benefit valuation
- Defined benefit and defined contribution pension models
- Pension funding methods

### Computational Capabilities

- Support for both life tables and parametric survival models
- Vectorized calculations across multiple ages and other inputs
- Standard actuarial notation in function names
- Reproducible numerical examples
- Extensive function documentation
- Companion computational scripts


## Learning Resources

The package website provides documentation, tutorials,
computational examples, and practical actuarial applications.

### Getting Started

Begin with the
[Getting Started with mqriskR](https://aokine.github.io/mqriskR/articles/getting-started.html)
vignette for an introduction to the main capabilities
of the package.

### Foundations of Actuarial Modeling

- **[Working with Life Tables](https://aokine.github.io/mqriskR/articles/articles/life-tables.html):**
  Constructing life table objects, computing mortality and
  survival probabilities, and performing vectorized
  actuarial calculations.

- **[Life Insurance and Annuity Valuation](https://aokine.github.io/mqriskR/articles/articles/insurance-annuities.html):**
  Computing actuarial present values, second moments, and
  variances for different insurance and annuity contracts,
  and verifying actuarial identities.

### Insurance Pricing and Reserving

- **[Premiums and Loss Random Variables](https://aokine.github.io/mqriskR/articles/articles/premiums-loss.html):**
  Computing net premiums, analyzing loss random variables,
  and investigating the effects of premium loadings.

- **[Policy Reserves and Future Loss](https://aokine.github.io/mqriskR/articles/articles/reserves.html):**
  Computing policy reserves, examining reserve trajectories,
  and analyzing conditional future loss random variables.

- **[Gross Premiums and Expense Reserves](https://aokine.github.io/mqriskR/articles/articles/gross-premiums-reserves.html):**
  Incorporating expenses into insurance pricing and
  reserving, and investigating alternative expense
  assumptions.

### Actuarial Risk and Applications

- **[Actuarial Risk and Sensitivity Analysis](https://aokine.github.io/mqriskR/articles/articles/risk-sensitivity.html):**
  Investigating the effects of changes in mortality,
  interest rates, and expenses, and examining risk at
  both the individual policy and portfolio levels.

These resources demonstrate how actuarial functions can
be combined to verify theoretical results, investigate
model behavior, perform sensitivity analyses, and develop
more comprehensive actuarial models.

Visit the [Articles](https://aokine.github.io/mqriskR/articles/index.html)
page for the complete collection of available tutorials.


## Companion to Models for Quantifying Risk

The `mqriskR` package serves as a computational companion
to the Seventh Edition of *Models for Quantifying Risk*.

The package supports the integration of R into actuarial
education by allowing readers to:

- Reproduce numerical examples from the textbook
- Verify actuarial formulas and mathematical identities
- Investigate alternative model assumptions
- Perform sensitivity analyses
- Explore actuarial concepts through computational examples
  and graphical illustrations
- Extend textbook examples to more complex actuarial
  applications

Chapter-specific R scripts accompanying the textbook
are included with the package.

For example, the location of the Chapter 8 scripts
can be obtained using:

```r
system.file(
  "scripts", "ch08",
  package = "mqriskR"
)
```

The companion scripts are also available in the
[GitHub repository](https://github.com/aokine/mqriskR).

Although developed in conjunction with the textbook,
`mqriskR` can also be used independently for actuarial
education, research, and professional applications.


## Intended Audience

The package is intended for:

- Actuarial students preparing for professional examinations
- University instructors teaching actuarial mathematics
  and life contingencies
- Researchers developing and evaluating actuarial methods
- Practicing actuaries requiring transparent and
  reproducible calculations
- Other professionals interested in actuarial mathematics
  and quantitative risk modeling


## Documentation

Complete documentation for exported functions is
available on the package website.

- [Package Website](https://aokine.github.io/mqriskR/)
- [Function Reference](https://aokine.github.io/mqriskR/reference/index.html)
- [Articles and Tutorials](https://aokine.github.io/mqriskR/articles/index.html)
- [CRAN Package Page](https://CRAN.R-project.org/package=mqriskR)
- [GitHub Repository](https://github.com/aokine/mqriskR)

Documentation is also available directly within R.

```r
# Package documentation
help(package = "mqriskR")

# Documentation for individual functions
?Ax
?life_table
?Px
?tVx
```


## Latest Release (Version 0.1.2)

Version 0.1.2 builds on the improvements introduced in
Version 0.1.1, with further refinements to package
functionality, documentation, and computational examples.

Recent improvements include:

- Enhanced life table support and vectorized calculations
- Improved handling of finite life tables
- More consistent behavior across related functions
- Enhanced input validation and error handling
- Clarified AG 38 reserve calculations for universal
  life insurance
- Improved documentation and expanded unit test coverage
- Updated companion R scripts to align with the Seventh
  Edition of *Models for Quantifying Risk*

The AG 38 reserve calculation now includes an additional
named output for the total AG 38 reserve, while retaining
the existing output fields for backward compatibility.

For a complete history of package updates, see
[NEWS.md](NEWS.md).


## Citation

If you use `mqriskR` in academic research, publications,
teaching materials, or other scholarly work, please
cite the package.

The recommended citation can be obtained directly in R:

```r
citation("mqriskR")
```

Package DOI:
[10.32614/CRAN.package.mqriskR](https://doi.org/10.32614/CRAN.package.mqriskR)


## References

The methods implemented in **mqriskR** are based on
standard actuarial references, including:

- Camilli, S. J., Duncan, I., and London, R. L. (2014).
  *Models for Quantifying Risk* (6th ed.).
  ACTEX Publications.

- Dickson, D. C. M., Hardy, M. R., and Waters, H. R. (2020).
  *Actuarial Mathematics for Life Contingent Risks* (2nd ed.).
  Cambridge University Press.


## Feedback and Contributions

Feedback, suggestions, and reports of potential issues
are welcome.

Please use the
[GitHub Issues](https://github.com/aokine/mqriskR/issues)
page to report bugs, suggest improvements, or request
additional functionality.


## License

The `mqriskR` package is released under the MIT License.
