# Getting Started with mqriskR

## Overview

The `mqriskR` package provides functions for actuarial risk modeling,
including survival models, life tables, insurance and annuity valuation,
premium calculations, policy reserves, multiple-life models,
multiple-decrement models, mortality improvement projections, universal
life insurance, profit analysis, and pension valuation.

The functions are designed to align with standard actuarial notation and
support teaching, exam preparation, and reproducible actuarial analysis.

This vignette provides a brief introduction to the main capabilities of
the package. More detailed computational examples and practical
applications are available in the accompanying articles on the package
website.

For mathematical derivations and additional actuarial applications, see
*Models for Quantifying Risk*.

## Installation

The `mqriskR` package is available on CRAN and can be installed using:

``` r

install.packages("mqriskR")
```

Once installed, load the package:

``` r

library(mqriskR)
```

Documentation for individual functions can be accessed using the
standard R help system.

``` r

?Ax
?life_table
?Px
```

A complete list of documented functions is available through:

``` r

help(package = "mqriskR")
```

Additional documentation, computational examples, and tutorials are
available on the [package website](https://aokine.github.io/mqriskR/).

## Model Assumptions

Throughout the initial examples, we consider a life aged 40, an annual
effective interest rate of 5%, and De Moivre’s mortality model (uniform
distribution of deaths) with limiting age 100.

For temporary insurance and annuity contracts, we consider a term of 10
years.

``` r

x <- 40
i <- 0.05
omega <- 100
n <- 10
```

Defining these assumptions once makes it easier to modify the underlying
model and investigate how actuarial quantities change under alternative
assumptions.

## Survival Models

We begin by computing survival probabilities under the specified
mortality model.

``` r

# Probability of surviving 10 years
tpx(n, x = x, model = "uniform", omega = omega)
#> [1] 0.8333333
```

This gives the probability that a life aged 40 survives 10 years under
De Moivre’s mortality model with limiting age 100.

Under this model, the survival probability is given by

``` math
{}_{t}p_x = \frac{\omega-x-t}{\omega-x},
\qquad 0 \leq t \leq \omega-x.
```

The corresponding probability of death within the next 10 years can be
obtained as follows:

``` r

1 - tpx(n, x = x, model = "uniform", omega = omega)
#> [1] 0.1666667
```

## Insurance Functions

We next compute actuarial present values for whole life and term
insurance contracts.

``` r

# Whole life insurance
Ax(x = x, i = i,
   model = "uniform", omega = omega)
#> [1] 0.3154882

# 10-year term insurance
Axn1(x = x, n = n, i = i,
     model = "uniform", omega = omega)
#> [1] 0.1286956
```

The first value is the actuarial present value of a whole life insurance
paying 1 at the end of the year of death.

The second value is the actuarial present value of a 10-year term
insurance paying 1 at the end of the year of death, provided death
occurs within the term.

The package also provides functions for other insurance contracts,
including pure endowment, endowment, deferred, continuous, and
fractional-payment insurance, as well as functions for computing second
moments and variances of insurance present value random variables.

## Life Annuities

We now compute actuarial present values for whole life and temporary
life annuities.

``` r

# Whole life annuity-immediate
ax(x = x, i = i,
   model = "uniform", omega = omega)
#> [1] 13.37475

# 10-year temporary annuity-immediate
axn(x = x, n = n, i = i,
    model = "uniform", omega = omega)
#> [1] 7.065505
```

The first value represents the actuarial present value of a whole life
annuity-immediate, while the second represents the actuarial present
value of a 10-year temporary life annuity-immediate.

The corresponding annuity-due values can be computed using:

``` r

# Whole life annuity-due
adotx(x = x, i = i,
      model = "uniform", omega = omega)
#> [1] 14.37475

# 10-year temporary annuity-due
adotxn(x = x, n = n, i = i,
       model = "uniform", omega = omega)
#> [1] 7.553911
```

The package supports a wide range of annuity contracts, including
deferred, continuous, and fractional-payment annuities, together with
commonly used actuarial approximations.

## Premium Calculation

Using the equivalence principle, we compute a level annual net premium
for the 10-year term insurance.

``` r

# Actuarial present value of benefits
Ax_term <- Axn1(
  x = x, n = n, i = i,
  model = "uniform", omega = omega
)

# Actuarial present value of a unit premium annuity
adotx_term <- adotxn(
  x = x, n = n, i = i,
  model = "uniform", omega = omega
)

# Level annual net premium
premium <- Ax_term / adotx_term

premium
#> [1] 0.01703695
```

The equivalence principle requires that the expected present value of
benefits equals the expected present value of premiums.

This corresponds to the actuarial identity

``` math
P_{x:\overline{n}|}^{1}
=
\frac{A_{x:\overline{n}|}^{1}}
{\ddot{a}_{x:\overline{n}|}}.
```

Alternatively, the same premium can be computed directly using the
[`Pxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
function.

``` r

premium_direct <- Pxn1(
  x = x, n = n, i = i,
  model = "uniform", omega = omega
)

premium_direct
#> [1] 0.01703695
```

We can verify that the two approaches produce the same result.

``` r

all.equal(premium, premium_direct)
#> [1] TRUE
```

This illustrates how actuarial quantities can be constructed from their
underlying components or computed directly using dedicated package
functions.

## Reserve Calculation

We now compute a prospective net premium reserve at time $`t=5`$ for the
same 10-year term insurance contract.

``` r

t <- 5

# Actuarial present value of future benefits
Ax_future <- Axn1(
  x = x + t, n = n - t, i = i,
  model = "uniform", omega = omega
)

# Actuarial present value of future unit premiums
adotx_future <- adotxn(
  x = x + t, n = n - t, i = i,
  model = "uniform", omega = omega
)

# Prospective net premium reserve
V_t <- Ax_future - premium * adotx_future

V_t
#> [1] 0.003947702
```

The prospective reserve represents the expected future loss, conditional
on the insured surviving to the valuation time. The reserve is evaluated
immediately before the premium due at that time is paid.

This illustrates the standard prospective reserve formula:

``` math
{}_{t}V_{x:\overline{n}|}^{1}
=
A_{x+t:\overline{n-t}|}^{1}
-
P_{x:\overline{n}|}^{1}
\ddot{a}_{x+t:\overline{n-t}|}.
```

Alternatively, the prospective reserve can be computed directly using
the [`tVxn1()`](https://aokine.github.io/mqriskR/reference/tVxn1.md)
function.

``` r

reserve_direct <- tVxn1(
  x = x, n = n, t = t, i = i,
  model = "uniform", omega = omega
)

reserve_direct
#> [1] 0.003947702
```

We can verify that the two approaches produce the same result.

``` r

all.equal(V_t, reserve_direct)
#> [1] TRUE
```

The package also provides functions for retrospective reserves, modified
reserves, fractional-duration reserves, and reserves for insurance
contracts with expenses.

## Working with Life Tables

In addition to parametric mortality models, `mqriskR` supports actuarial
calculations based on life table data.

The package includes a mortality table that can be loaded and converted
into a life table object.

``` r

# Locate the mortality data included with the package
file_path <- system.file(
  "extdata", "LifeTable.csv",
  package = "mqriskR"
)

# Read the mortality data
lt_data <- read.csv(file_path)

# Ensure that age and number of survivors are numeric
lt_data$x <- as.numeric(lt_data$x)
lt_data$lx <- as.numeric(lt_data$lx)

head(lt_data)
#>   x     lx
#> 1 0 100000
#> 2 1  99172
#> 3 2  99105
#> 4 3  99063
#> 5 4  99031
#> 6 5  99006
```

To close the life table, we append an additional age with zero
survivors.

``` r

lt_data_closed <- rbind(
  lt_data,
  data.frame(
    x = max(lt_data$x) + 1,
    lx = 0
  )
)

# Construct the life table object
lt <- life_table(
  x = lt_data_closed$x,
  lx = lt_data_closed$lx
)
```

The resulting life table object can be supplied to actuarial functions
through the `tbl` argument instead of specifying a parametric mortality
model.

For example, we can compute the actuarial present value of a whole life
insurance for a life aged 40 at an annual effective interest rate of 6%.

``` r

Ax(x = 40, i = 0.06, tbl = lt)
#> [1] 0.1240105
```

### Vectorized Calculations

Many functions in `mqriskR` support vectorized inputs, allowing
actuarial quantities to be evaluated simultaneously for multiple ages.

For example, we can compute whole life insurance values, whole life
annuity-due values, and annual net premiums for several issue ages.

``` r

ages <- c(20, 40, 60, 80)

results <- data.frame(
  x = ages,
  Ax = Ax(x = ages, i = 0.06, tbl = lt),
  adotx = adotx(x = ages, i = 0.06, tbl = lt),
  Px = Px(x = ages, i = 0.06, tbl = lt)
)

results
#>    x         Ax     adotx          Px
#> 1 20 0.04632123 16.848325 0.002749308
#> 2 40 0.12401051 15.475814 0.008013182
#> 3 60 0.30397672 12.296411 0.024720767
#> 4 80 0.60101799  7.048682 0.085266716
```

Vectorization facilitates comparisons across issue ages, the
construction of actuarial tables, and the analysis of large portfolios
of insurance contracts.

More detailed examples of life table construction, vectorized
calculations, and actuarial valuation are provided in the accompanying
website articles.

## Multiple-Decrement Models

The package supports the construction and analysis of multiple-decrement
tables.

Consider a model with two causes of decrement and the following
age-specific decrement probabilities.

``` r

md_ages <- 45:50

qmat <- cbind(
  q1 = c(.011, .012, .013, .014, .015, .016),
  q2 = rep(0.10, 6)
)

md_tbl <- md_table(
  md_ages,
  qmat,
  radix = 1000
)

md_tbl
#>    x    q1  q2  qtau  ptau      ltau        d1        d2      dtau
#> 1 45 0.011 0.1 0.111 0.889 1000.0000 11.000000 100.00000 111.00000
#> 2 46 0.012 0.1 0.112 0.888  889.0000 10.668000  88.90000  99.56800
#> 3 47 0.013 0.1 0.113 0.887  789.4320 10.262616  78.94320  89.20582
#> 4 48 0.014 0.1 0.114 0.886  700.2262  9.803167  70.02262  79.82578
#> 5 49 0.015 0.1 0.115 0.885  620.4004  9.306006  62.04004  71.34605
#> 6 50 0.016 0.1 0.116 0.884  549.0544  8.784870  54.90544  63.69030
```

This table summarizes the multiple-decrement model, including
cause-specific decrement probabilities, total decrement probabilities,
survival probabilities, and the number of lives remaining at each age.

We can also compute survival probabilities under the combined effects of
all causes of decrement.

``` r

npxtau_md(md_tbl, x = 46, n = 3)
#> [1] 0.6978632
```

This gives the probability that a life aged 46 remains in force for
three years when both causes of decrement are considered.

The package also provides functions for associated single-decrement
models, multiple-decrement insurance and annuity valuation, and
multi-state applications.

## Mortality Improvement

The package includes functions for projecting mortality rates under
specified mortality improvement assumptions.

For example, suppose the one-year death probability in 2020 is .02 and
mortality improves at an annual rate of 1%.

``` r

qx_proj(
  qx_base = 0.02,
  AAx = 0.01,
  base_year = 2020,
  proj_year = 2030
)
#> [1] 0.01808764
```

This gives the projected one-year death probability in 2030 after
allowing for mortality improvement between the base year and the
projection year.

Under a constant annual mortality improvement rate, the projected
mortality probability is given by

``` math
q_x^{(2030)}
=
q_x^{(2020)}(1-0.01)^{10}.
```

Mortality improvement assumptions can also be incorporated into
insurance and annuity valuation to investigate the financial
implications of changing mortality patterns.

## Next Steps

This vignette provides a brief introduction to the main capabilities of
`mqriskR`.

More detailed computational examples, graphical illustrations, and
practical applications are available on the [package
website](https://aokine.github.io/mqriskR/).

The accompanying articles cover the following topics:

### Foundations of Actuarial Modeling

- **Working with Life Tables:** Constructing life table objects,
  computing mortality and survival probabilities, and performing
  vectorized actuarial calculations.

- **Life Insurance and Annuity Valuation:** Computing actuarial present
  values, second moments, and variances for different insurance and
  annuity contracts, and verifying important actuarial identities.

### Insurance Pricing and Reserving

- **Premiums and Loss Random Variables:** Computing net premiums,
  analyzing loss random variables, and investigating the effects of
  premium loadings.

- **Policy Reserves and Future Loss:** Computing policy reserves,
  examining reserve trajectories, and analyzing conditional future loss
  random variables.

- **Gross Premiums and Expense Reserves:** Incorporating expenses into
  insurance pricing and reserving, and investigating the effects of
  alternative expense assumptions.

### Actuarial Risk and Applications

- **Actuarial Risk and Sensitivity Analysis:** Investigating the effects
  of changes in mortality, interest rates, and expenses, and examining
  risk at both the individual policy and portfolio levels.

These resources demonstrate how individual actuarial functions can be
combined to verify theoretical results, investigate model behavior,
perform sensitivity analyses, and develop more comprehensive actuarial
models.

For mathematical derivations and further actuarial applications, see
*Models for Quantifying Risk*.

The package source code and accompanying computational scripts are
available in the [GitHub repository](https://github.com/aokine/mqriskR).
