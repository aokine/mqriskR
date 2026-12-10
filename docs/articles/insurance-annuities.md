# Life Insurance and Annuity Valuation

## Introduction

Life insurance and life annuity valuation are central components of
actuarial mathematics. Both involve payments contingent on the future
lifetime of one or more individuals.

Life insurance contracts generally provide benefits upon death or
survival to a specified age, whereas life annuities provide periodic
payments contingent on survival.

The `mqriskR` package provides functions for computing actuarial present
values, second moments, and variances for a wide range of insurance
contracts, together with actuarial present values for various life
annuity contracts.

This article demonstrates how to:

- Compute actuarial present values for major insurance and annuity
  contracts.
- Calculate second moments and variances of insurance present value
  random variables.
- Compare actuarial quantities across issue ages.
- Verify important actuarial identities.
- Derive annuity variances using insurance functions.
- Compare alternative benefit payment arrangements.
- Investigate the effects of changing interest rates.

The examples build on the life table framework introduced in the article
[Working with Life
Tables](https://aokine.github.io/mqriskR/articles/life-tables.md).

## Model Setup

We use the mortality data included with the `mqriskR` package,
corresponding to the female population of the United States for
1989–1991.

``` r

file_path <- system.file(
  "extdata", "LifeTable.csv",
  package = "mqriskR"
)

lt_data <- read.csv(file_path)

lt_data$x <- as.numeric(lt_data$x)
lt_data$lx <- as.numeric(lt_data$lx)

lt_data_closed <- rbind(
  lt_data,
  data.frame(
    x = max(lt_data$x) + 1,
    lx = 0
  )
)

lt <- life_table(
  x = lt_data_closed$x,
  lx = lt_data_closed$lx
)
```

Unless otherwise specified, we use an annual effective interest rate of
6%, an initial age of 40, and a term or deferral period of 20 years.

``` r

i <- 0.06

v <- 1 / (1 + i)

d <- i / (1 + i)

x <- 40

n <- 20

omega <- max(lt_data_closed$x)
```

We also define a vector of valid issue ages for whole life contracts.

``` r

x_vals <- lt_data$x[lt_data$lx > 0]
```

For comparisons involving temporary and deferred contracts, we restrict
the issue ages so that the attained age at the end of the term or
deferral period remains within the life table.

``` r

x_compare <- x_vals[
  x_vals + n < omega
]
```

This restriction ensures that the examples involving deferred contracts
have a valid attained age at the end of the deferral period.

## Life Insurance Valuation

Let $`Z`$ denote the present value random variable associated with an
insurance benefit.

The actuarial present value is

``` math
\operatorname{E}[Z].
```

The second moment is

``` math
\operatorname{E}[Z^2],
```

and the variance is

``` math
\operatorname{Var}(Z)
=
\operatorname{E}[Z^2]
-
\left(\operatorname{E}[Z]\right)^2.
```

The actuarial present value measures the expected discounted cost of the
insurance benefit, whereas the variance measures the variability of that
discounted cost.

### Whole Life Insurance

Consider a whole life insurance paying 1 at the end of the year of
death.

Let $`K_x`$ denote the curtate future lifetime of a life aged $`x`$.

The present value random variable is

``` math
Z = v^{K_x+1}.
```

Its actuarial present value is

``` math
A_x =
\operatorname{E}\left[v^{K_x+1}\right].
```

The second moment is

``` math
{}^2A_x =
\operatorname{E}\left[v^{2(K_x+1)}\right].
```

The variance is therefore

``` math
\operatorname{Var}(Z)
=
{}^2A_x-(A_x)^2.
```

These quantities can be computed directly using the corresponding
package functions.

``` r

Ax_value <- Ax(
  x = x, i = i, tbl = lt
)

A2x_value <- A2x(
  x = x, i = i, tbl = lt
)

var_Ax_value <- var_Ax(
  x = x, i = i, tbl = lt
)

c(
  APV = Ax_value,
  Second_Moment = A2x_value,
  Variance = var_Ax_value
)
#>           APV Second_Moment      Variance 
#>    0.12401051    0.03121214    0.01583353
```

We can verify the variance identity.

``` r

all.equal(
  var_Ax_value,
  A2x_value - Ax_value^2
)
#> [1] TRUE
```

The standard deviation of the present value random variable is

``` r

sqrt(max(0, var_Ax_value))
#> [1] 0.1258313
```

Unlike the actuarial present value, the standard deviation describes the
variability of the discounted benefit across possible future lifetimes.

### Computing Second Moments Using an Adjusted Interest Rate

The second moment of a discrete insurance present value can also be
computed using an adjusted interest rate.

Define $`j`$ such that

``` math
(1+j)^{-1} = v^2.
```

It follows that

``` math
j=(1+i)^2-1.
```

Consequently,

``` math
{}^2A_x(i)=A_x(j).
```

``` r

j <- (1 + i)^2 - 1

j
#> [1] 0.1236

all.equal(
  A2x(x = x, i = i, tbl = lt),
  Ax(x = x, i = j, tbl = lt)
)
#> [1] TRUE
```

This identity provides an alternative approach for computing second
moments and verifying actuarial calculations.

### Term Insurance

Consider an $`n`$-year term insurance paying 1 at the end of the year of
death, provided death occurs within the term.

The present value random variable is

``` math
Z_T =
\begin{cases}
v^{K_x+1}, & K_x<n,\\
0, & K_x\geq n.
\end{cases}
```

The actuarial present value is

``` math
A_{x:\overline{n}|}^{1}
=
\sum_{k=0}^{n-1}
v^{k+1}{}_kp_xq_{x+k}.
```

The actuarial present value, second moment, and variance can be computed
as follows.

``` r

term_APV <- Axn1(
  x = x, n = n, i = i, tbl = lt
)

term_second <- A2xn1(
  x = x, n = n, i = i, tbl = lt
)

term_variance <- var_Axn1(
  x = x, n = n, i = i, tbl = lt
)

c(
  APV = term_APV,
  Second_Moment = term_second,
  Variance = term_variance
)
#>           APV Second_Moment      Variance 
#>    0.03635095    0.01960650    0.01828510
```

Unlike whole life insurance, term insurance does not provide a benefit
if the insured survives beyond the coverage period.

### Pure Endowment

An $`n`$-year pure endowment pays 1 at the end of $`n`$ years, provided
the insured survives to that time.

Its present value random variable is

``` math
Z_P =
\begin{cases}
v^n, & K_x\geq n,\\
0, & K_x<n.
\end{cases}
```

The actuarial present value is

``` math
{}_nE_x=v^n{}_np_x.
```

The second moment is

``` math
\operatorname{E}[Z_P^2]
=
v^{2n}{}_np_x.
```

The variance is

``` math
\operatorname{Var}(Z_P)
=
v^{2n}{}_np_x(1-{}_np_x).
```

These quantities can be computed directly.

``` r

pure_APV <- nEx(
  x = x, n = n, i = i, tbl = lt
)

pure_second <- A2nEx(
  x = x, n = n, i = i, tbl = lt
)

pure_variance <- var_nEx(
  x = x, n = n, i = i, tbl = lt
)

c(
  APV = pure_APV,
  Second_Moment = pure_second,
  Variance = pure_variance
)
#>           APV Second_Moment      Variance 
#>   0.288375911   0.089916972   0.006756306
```

We can verify these results using the underlying survival probability.

``` r

p_survive <- npx(
  lt, x = x, n = n
)

all.equal(
  pure_APV,
  v^n * p_survive
)
#> [1] TRUE

all.equal(
  pure_second,
  v^(2 * n) * p_survive
)
#> [1] TRUE

all.equal(
  pure_variance,
  v^(2 * n) * p_survive *
    (1 - p_survive)
)
#> [1] TRUE
```

### Endowment Insurance

An $`n`$-year endowment insurance combines an $`n`$-year term insurance
with an $`n`$-year pure endowment.

The contract pays 1 at the end of the year of death if death occurs
within the term, or 1 at maturity if the insured survives.

Its present value random variable is

``` math
Z_E=Z_T+Z_P.
```

The actuarial present value is

``` math
A_{x:\overline{n}|}
=
A_{x:\overline{n}|}^{1}
+
{}_nE_x.
```

``` r

endowment_APV <- Axn(
  x = x, n = n, i = i, tbl = lt
)

endowment_second <- A2xn(
  x = x, n = n, i = i, tbl = lt
)

endowment_variance <- var_Axn(
  x = x, n = n, i = i, tbl = lt
)

c(
  APV = endowment_APV,
  Second_Moment = endowment_second,
  Variance = endowment_variance
)
#>           APV Second_Moment      Variance 
#>   0.324726862   0.109523468   0.004075933
```

We can verify the actuarial present value identity.

``` r

all.equal(
  endowment_APV,
  term_APV + pure_APV
)
#> [1] TRUE
```

Because the term insurance and pure endowment benefits are mutually
exclusive,

``` math
Z_TZ_P=0.
```

Consequently,

``` math
\operatorname{E}[Z_E^2]
=
\operatorname{E}[Z_T^2]
+
\operatorname{E}[Z_P^2].
```

``` r

all.equal(
  endowment_second,
  term_second + pure_second
)
#> [1] TRUE
```

However, the variances are not additive.

The covariance between the two components is

``` math
\begin{aligned}
\operatorname{Cov}(Z_T,Z_P)
&=
\operatorname{E}[Z_TZ_P]
-
\operatorname{E}[Z_T]\operatorname{E}[Z_P]\\
&=
-\operatorname{E}[Z_T]\operatorname{E}[Z_P].
\end{aligned}
```

Therefore,

``` math
\begin{aligned}
\operatorname{Var}(Z_E)
={}&
\operatorname{Var}(Z_T)
+
\operatorname{Var}(Z_P)\\
&-
2\operatorname{E}[Z_T]\operatorname{E}[Z_P].
\end{aligned}
```

``` r

cov_term_pure <- -term_APV * pure_APV

all.equal(
  endowment_variance,
  term_variance +
    pure_variance +
    2 * cov_term_pure
)
#> [1] TRUE
```

This example illustrates why covariance must be considered when
combining contingent benefits.

### Deferred Whole Life Insurance

An $`n`$-year deferred whole life insurance pays 1 at the end of the
year of death, provided death occurs after the deferral period.

The present value random variable is

``` math
Z_D =
\begin{cases}
0, & K_x<n,\\
v^{K_x+1}, & K_x\geq n.
\end{cases}
```

Its actuarial present value satisfies

``` math
{}_{n|}A_x
=
{}_nE_x A_{x+n}.
```

The actuarial present value, second moment, and variance can be computed
as follows.

``` r

deferred_APV <- nAx(
  x = x, n = n, i = i, tbl = lt
)

deferred_second <- A2nAx(
  x = x, n = n, i = i, tbl = lt
)

deferred_variance <- var_nAx(
  x = x, n = n, i = i, tbl = lt
)

c(
  APV = deferred_APV,
  Second_Moment = deferred_second,
  Variance = deferred_variance
)
#>           APV Second_Moment      Variance 
#>   0.087659563   0.011605640   0.003921441
```

We can verify the deferred insurance identity.

``` r

all.equal(
  deferred_APV,
  nEx(x = x, n = n, i = i, tbl = lt) *
    Ax(x = x + n, i = i, tbl = lt)
)
#> [1] TRUE
```

A whole life insurance can also be decomposed into a term insurance and
a deferred whole life insurance.

``` math
A_x =
A_{x:\overline{n}|}^{1}
+
{}_{n|}A_x.
```

``` r

all.equal(
  Ax_value,
  term_APV + deferred_APV
)
#> [1] TRUE
```

The corresponding second moments are also additive because the benefits
are mutually exclusive.

``` r

all.equal(
  A2x_value,
  term_second + deferred_second
)
#> [1] TRUE
```

## Comparing Insurance Contracts

The preceding calculations can be summarized in a single table.

``` r

insurance_comparison <- data.frame(
  Contract = c(
    "Whole Life",
    "Term",
    "Pure Endowment",
    "Endowment",
    "Deferred Whole Life"
  ),
  APV = c(
    Ax_value,
    term_APV,
    pure_APV,
    endowment_APV,
    deferred_APV
  ),
  Second_Moment = c(
    A2x_value,
    term_second,
    pure_second,
    endowment_second,
    deferred_second
  ),
  Variance = c(
    var_Ax_value,
    term_variance,
    pure_variance,
    endowment_variance,
    deferred_variance
  )
)

insurance_comparison$SD <- sqrt(
  pmax(0, insurance_comparison$Variance)
)

knitr::kable(
  insurance_comparison,
  digits = 6
)
```

| Contract            |      APV | Second_Moment | Variance |       SD |
|:--------------------|---------:|--------------:|---------:|---------:|
| Whole Life          | 0.124011 |      0.031212 | 0.015834 | 0.125831 |
| Term                | 0.036351 |      0.019606 | 0.018285 | 0.135222 |
| Pure Endowment      | 0.288376 |      0.089917 | 0.006756 | 0.082197 |
| Endowment           | 0.324727 |      0.109523 | 0.004076 | 0.063843 |
| Deferred Whole Life | 0.087660 |      0.011606 | 0.003921 | 0.062621 |

The comparison illustrates that insurance contracts differ not only in
their expected discounted benefits but also in the variability of those
benefits.

A contract with a larger actuarial present value does not necessarily
have a larger variance.

### Comparing Actuarial Present Values Across Ages

We now extend the calculations to multiple issue ages using vectorized
inputs.

``` r

insurance_values <- data.frame(
  x = x_compare,

  Whole_Life = Ax(
    x = x_compare, i = i, tbl = lt
  ),

  Term = Axn1(
    x = x_compare, n = n, i = i, tbl = lt
  ),

  Pure_Endowment = nEx(
    x = x_compare, n = n, i = i, tbl = lt
  ),

  Endowment = Axn(
    x = x_compare, n = n, i = i, tbl = lt
  ),

  Deferred = nAx(
    x = x_compare, n = n, i = i, tbl = lt
  )
)

head(insurance_values)
#>   x Whole_Life        Term Pure_Endowment Endowment   Deferred
#> 1 0 0.02524840 0.011007862      0.3074301 0.3184380 0.01424054
#> 2 1 0.01863763 0.003576971      0.3098365 0.3134135 0.01506065
#> 3 2 0.01909319 0.003287997      0.3098761 0.3131641 0.01580519
#> 4 3 0.01982339 0.003232750      0.3098375 0.3130703 0.01659064
#> 5 4 0.02069645 0.003281010      0.3097613 0.3130423 0.01741544
#> 6 5 0.02169127 0.003405752      0.3096600 0.3130658 0.01828552
```

For graphical comparisons, we convert the results to long format.

``` r

insurance_labels <- c(
  Whole_Life = "Whole Life",
  Term = "Term",
  Pure_Endowment = "Pure Endowment",
  Endowment = "Endowment",
  Deferred = "Deferred Whole Life"
)

insurance_long <- do.call(
  rbind,
  lapply(
    names(insurance_labels),
    function(contract) {

      data.frame(
        x = insurance_values$x,
        Contract = insurance_labels[[contract]],
        APV = insurance_values[[contract]]
      )
    }
  )
)
```

``` r

ggplot(
  insurance_long,
  aes(x = x, y = APV, color = Contract)
) +
  geom_line(linewidth = 1) +
  labs(
    title = "Actuarial Present Values of Insurance Contracts",
    subtitle = "20-year term or deferral period; interest rate = 6%",
    x = "Issue Age",
    y = "Actuarial Present Value",
    color = "Contract"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](insurance-annuities_files/figure-html/unnamed-chunk-23-1.png)

Whole life and term insurance values generally increase with age as
death benefits are expected to be paid sooner or become more likely.

Pure endowment values generally decrease as survival to maturity becomes
less likely.

Deferred whole life insurance values reflect both the probability of
surviving the deferral period and the value of insurance at the attained
age.

### Comparing Variances Across Ages

We can perform a similar comparison using the variances of the insurance
present value random variables.

``` r

insurance_variances <- data.frame(
  x = x_compare,

  Whole_Life = var_Ax(
    x = x_compare, i = i, tbl = lt
  ),

  Term = var_Axn1(
    x = x_compare, n = n, i = i, tbl = lt
  ),

  Pure_Endowment = var_nEx(
    x = x_compare, n = n, i = i, tbl = lt
  ),

  Endowment = var_Axn(
    x = x_compare, n = n, i = i, tbl = lt
  ),

  Deferred = var_nAx(
    x = x_compare, n = n, i = i, tbl = lt
  )
)
```

``` r

variance_long <- do.call(
  rbind,
  lapply(
    names(insurance_labels),
    function(contract) {

      data.frame(
        x = insurance_variances$x,
        Contract = insurance_labels[[contract]],
        Variance = pmax(
          0,
          insurance_variances[[contract]]
        )
      )
    }
  )
)
```

``` r

ggplot(
  variance_long,
  aes(x = x, y = Variance, color = Contract)
) +
  geom_line(linewidth = 1) +
  labs(
    title = "Variability of Insurance Present Values",
    subtitle = "20-year term or deferral period; interest rate = 6%",
    x = "Issue Age",
    y = "Variance of Present Value",
    color = "Contract"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](insurance-annuities_files/figure-html/unnamed-chunk-26-1.png)

The variance curves need not follow the same patterns as the actuarial
present value curves.

For example, an insurance benefit that becomes increasingly certain may
have a higher expected present value but lower variability.

The use of `pmax(0, ...)` removes small negative values that may arise
from floating-point rounding when a theoretical variance is zero.

### Relative Variability

The coefficient of variation is defined as

``` math
\operatorname{CV}(Z)
=
\frac{\sqrt{\operatorname{Var}(Z)}}
{\operatorname{E}[Z]},
```

provided the expected value is positive.

It measures variability relative to the expected present value.

``` r

insurance_comparison$CV <- ifelse(
  insurance_comparison$APV > 0,
  insurance_comparison$SD /
    insurance_comparison$APV,
  NA_real_
)

knitr::kable(
  insurance_comparison[
    , c("Contract", "APV", "SD", "CV")
  ],
  digits = 6
)
```

| Contract            |      APV |       SD |       CV |
|:--------------------|---------:|---------:|---------:|
| Whole Life          | 0.124011 | 0.125831 | 1.014683 |
| Term                | 0.036351 | 0.135222 | 3.719914 |
| Pure Endowment      | 0.288376 | 0.082197 | 0.285033 |
| Endowment           | 0.324727 | 0.063843 | 0.196605 |
| Deferred Whole Life | 0.087660 | 0.062621 | 0.714371 |

The coefficient of variation provides another perspective when comparing
contracts with different expected costs.

It is a relative measure of variability, not a direct measure of capital
requirements or the probability of financial loss.

## Life Annuity Valuation

Life annuities provide periodic payments contingent on the survival of
an individual.

The actuarial present value of a life annuity is the expected discounted
value of its future payments.

### Whole Life Annuities

A whole life annuity-due pays 1 at the beginning of each year while the
annuitant is alive.

Its actuarial present value is

``` math
\ddot{a}_x
=
\sum_{k=0}^{\infty}v^k{}_kp_x.
```

A whole life annuity-immediate pays 1 at the end of each year, provided
the annuitant survives to that time.

Its actuarial present value is

``` math
a_x
=
\sum_{k=1}^{\infty}v^k{}_kp_x.
```

The corresponding package functions are
[`adotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
and
[`ax()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md).

``` r

whole_due <- adotx(
  x = x, i = i, tbl = lt
)

whole_immediate <- ax(
  x = x, i = i, tbl = lt
)

c(
  Annuity_Due = whole_due,
  Annuity_Immediate = whole_immediate
)
#>       Annuity_Due Annuity_Immediate 
#>          15.47581          14.47581
```

The two values satisfy the identity

``` math
\ddot{a}_x=1+a_x.
```

``` r

all.equal(
  whole_due,
  1 + whole_immediate
)
#> [1] TRUE
```

### Temporary Life Annuities

An $`n`$-year temporary life annuity-due provides at most $`n`$ annual
payments, beginning immediately.

Its actuarial present value is

``` math
\ddot{a}_{x:\overline{n}|}
=
\sum_{k=0}^{n-1}v^k{}_kp_x.
```

The corresponding temporary life annuity-immediate has actuarial present
value

``` math
a_{x:\overline{n}|}
=
\sum_{k=1}^{n}v^k{}_kp_x.
```

``` r

temporary_due <- adotxn(
  x = x, n = n, i = i, tbl = lt
)

temporary_immediate <- axn(
  x = x, n = n, i = i, tbl = lt
)

c(
  Annuity_Due = temporary_due,
  Annuity_Immediate = temporary_immediate
)
#>       Annuity_Due Annuity_Immediate 
#>          11.92983          11.21820
```

Unlike the whole life annuity identity, the relationship for temporary
annuities must account for the possible payment at the end of the term.

``` math
\ddot{a}_{x:\overline{n}|}
=
1+a_{x:\overline{n}|}-{}_nE_x.
```

``` r

all.equal(
  temporary_due,
  1 + temporary_immediate - pure_APV
)
#> [1] TRUE
```

### Deferred Life Annuities

An $`n`$-year deferred whole life annuity-due begins payments at time
$`n`$, provided the annuitant survives to that time.

Its actuarial present value is

``` math
{}_{n|}\ddot{a}_x
=
{}_nE_x\ddot{a}_{x+n}.
```

For a deferred whole life annuity-immediate, the first possible payment
occurs at time $`n+1`$.

Its actuarial present value is

``` math
{}_{n|}a_x
=
{}_nE_xa_{x+n}.
```

``` r

deferred_due <- nadotx(
  x = x, n = n, i = i, tbl = lt
)

deferred_immediate <- nax(
  x = x, n = n, i = i, tbl = lt
)

c(
  Annuity_Due = deferred_due,
  Annuity_Immediate = deferred_immediate
)
#>       Annuity_Due Annuity_Immediate 
#>          3.545989          3.257613
```

We can verify the deferred annuity-due identity.

``` r

all.equal(
  deferred_due,
  pure_APV *
    adotx(x = x + n, i = i, tbl = lt)
)
#> [1] TRUE
```

The relationship between the deferred annuity-due and deferred
annuity-immediate is

``` math
{}_{n|}\ddot{a}_x
=
{}_{n|}a_x+{}_nE_x.
```

``` r

all.equal(
  deferred_due,
  deferred_immediate + pure_APV
)
#> [1] TRUE
```

A whole life annuity-due can also be decomposed into a temporary
annuity-due and a deferred whole life annuity-due.

``` math
\ddot{a}_x
=
\ddot{a}_{x:\overline{n}|}
+
{}_{n|}\ddot{a}_x.
```

``` r

all.equal(
  whole_due,
  temporary_due + deferred_due
)
#> [1] TRUE
```

## Comparing Life Annuities

The actuarial present values of the different annuity contracts can be
summarized as follows.

``` r

annuity_comparison <- data.frame(
  Contract = c(
    "Whole Life",
    "Temporary",
    "Deferred Whole Life"
  ),
  Annuity_Due = c(
    whole_due,
    temporary_due,
    deferred_due
  ),
  Annuity_Immediate = c(
    whole_immediate,
    temporary_immediate,
    deferred_immediate
  )
)

knitr::kable(
  annuity_comparison,
  digits = 6
)
```

| Contract            | Annuity_Due | Annuity_Immediate |
|:--------------------|------------:|------------------:|
| Whole Life          |   15.475814 |         14.475814 |
| Temporary           |   11.929825 |         11.218201 |
| Deferred Whole Life |    3.545989 |          3.257613 |

We can extend the annuity-due calculations to multiple issue ages.

``` r

annuity_values <- data.frame(
  x = x_compare,

  Whole_Life = adotx(
    x = x_compare, i = i, tbl = lt
  ),

  Temporary = adotxn(
    x = x_compare, n = n, i = i, tbl = lt
  ),

  Deferred = nadotx(
    x = x_compare, n = n, i = i, tbl = lt
  )
)
```

``` r

annuity_labels <- c(
  Whole_Life = "Whole Life",
  Temporary = "Temporary",
  Deferred = "Deferred Whole Life"
)

annuity_long <- do.call(
  rbind,
  lapply(
    names(annuity_labels),
    function(contract) {

      data.frame(
        x = annuity_values$x,
        Contract = annuity_labels[[contract]],
        APV = annuity_values[[contract]]
      )
    }
  )
)
```

``` r

ggplot(
  annuity_long,
  aes(x = x, y = APV, color = Contract)
) +
  geom_line(linewidth = 1) +
  labs(
    title = "Actuarial Present Values of Life Annuities",
    subtitle = "Annual annuities-due; interest rate = 6%",
    x = "Issue Age",
    y = "Actuarial Present Value",
    color = "Contract"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](insurance-annuities_files/figure-html/unnamed-chunk-39-1.png)

Life annuity values generally decrease with age because the expected
number of future payments decreases.

This contrasts with whole life insurance, where the actuarial present
value generally increases with age as the expected time until benefit
payment decreases.

## Insurance and Annuity Identities

An important feature of actuarial mathematics is the relationship
between insurance and annuity present values.

These identities provide alternative computational approaches and useful
checks on numerical calculations.

### Whole Life Insurance and Annuity-Due

For a whole life insurance and whole life annuity-due based on the same
mortality and interest assumptions,

``` math
A_x+d\ddot{a}_x=1.
```

``` r

Ax_value + d * whole_due
#> [1] 1
```

The identity can be verified across all valid ages simultaneously.

``` r

all.equal(
  Ax(x = x_vals, i = i, tbl = lt) +
    d * adotx(x = x_vals, i = i, tbl = lt),

  rep(1, length(x_vals))
)
#> [1] TRUE
```

### Endowment Insurance and Temporary Annuity-Due

The corresponding identity for an $`n`$-year endowment insurance and
temporary life annuity-due is

``` math
A_{x:\overline{n}|}
+
d\ddot{a}_{x:\overline{n}|}
=
1.
```

``` r

all.equal(
  endowment_APV + d * temporary_due,
  1
)
#> [1] TRUE
```

The identity can also be verified across multiple issue ages.

``` r

all.equal(
  Axn(x = x_compare, n = n, i = i, tbl = lt) +
    d * adotxn(
      x = x_compare, n = n, i = i, tbl = lt
    ),

  rep(1, length(x_compare))
)
#> [1] TRUE
```

### Deferred Insurance and Deferred Annuity-Due

For deferred whole life insurance and a deferred whole life annuity-due,

``` math
{}_{n|}A_x
+
d{}_{n|}\ddot{a}_x
=
{}_nE_x.
```

``` r

all.equal(
  deferred_APV + d * deferred_due,
  pure_APV
)
#> [1] TRUE
```

These relationships can be used to derive annuity values from insurance
values and vice versa.

## Variance of Life Annuity Present Values

The actuarial present value of a life annuity measures its expected
discounted payments.

However, the actual present value depends on the future lifetime of the
annuitant and is therefore a random variable.

Although the package provides dedicated functions for insurance present
value variances, annuity variances can also be calculated using the
relationships between insurance and annuity present value random
variables.

The following calculations assume a positive interest rate, so that
$`d>0`$.

### Whole Life Annuity-Due

Let $`Y`$ denote the present value random variable for a whole life
annuity-due.

Then

``` math
Y=\frac{1-Z}{d},
```

where

``` math
Z=v^{K_x+1}.
```

Consequently,

``` math
\operatorname{E}[Y]
=
\frac{1-A_x}{d},
```

and

``` math
\operatorname{Var}(Y)
=
\frac{\operatorname{Var}(Z)}{d^2}.
```

The variance of the whole life annuity-due can therefore be obtained
directly from the variance of the whole life insurance.

``` r

var_whole_due <- var_Ax(
  x = x, i = i, tbl = lt
) / d^2

var_whole_due
#> [1] 4.94182
```

The second moment can also be obtained using

``` math
\operatorname{E}[Y^2]
=
\frac{1-2A_x+{}^2A_x}{d^2}.
```

``` r

second_whole_due <- (
  1 - 2 * Ax_value + A2x_value
) / d^2

second_whole_due
#> [1] 244.4426
```

We can verify the variance using the second moment.

``` r

all.equal(
  var_whole_due,
  second_whole_due - whole_due^2
)
#> [1] TRUE
```

### Whole Life Annuity-Immediate

The present value random variable for a whole life annuity-immediate is

``` math
Y_I=Y-1.
```

Subtracting a constant does not change the variance.

Therefore,

``` math
\operatorname{Var}(Y_I)
=
\operatorname{Var}(Y).
```

``` r

var_whole_immediate <- var_whole_due

var_whole_immediate
#> [1] 4.94182
```

Although the expected present values of the two annuities differ, their
variances are identical.

### Temporary Life Annuity-Due

Let $`Y_T`$ denote the present value random variable for an $`n`$-year
temporary life annuity-due.

The corresponding insurance random variable is that of an $`n`$-year
endowment insurance.

Thus,

``` math
Y_T=\frac{1-Z_E}{d}.
```

It follows that

``` math
\operatorname{Var}(Y_T)
=
\frac{\operatorname{Var}(Z_E)}{d^2}.
```

``` r

var_temporary_due <- var_Axn(
  x = x, n = n, i = i, tbl = lt
) / d^2

var_temporary_due
#> [1] 1.272144
```

The second moment is

``` math
\operatorname{E}[Y_T^2]
=
\frac{
1-2A_{x:\overline{n}|}
+
{}^2A_{x:\overline{n}|}
}{d^2}.
```

``` r

second_temporary_due <- (
  1 -
    2 * endowment_APV +
    endowment_second
) / d^2

all.equal(
  var_temporary_due,
  second_temporary_due - temporary_due^2
)
#> [1] TRUE
```

### Temporary Life Annuity-Immediate

The relationship between temporary annuity present value random
variables is

``` math
Y_{TI}=Y_T-1+Z_P,
```

where $`Z_P`$ is the pure endowment present value random variable.

Consequently,

``` math
\begin{aligned}
\operatorname{Var}(Y_{TI})
={}&
\operatorname{Var}(Y_T)
+
\operatorname{Var}(Z_P)\\
&+
2\operatorname{Cov}(Y_T,Z_P).
\end{aligned}
```

If the annuitant survives to the end of the term, all $`n`$ annuity-due
payments are made.

Therefore,

``` math
Y_TZ_P=\ddot{a}_{\overline{n}|}Z_P,
```

where

``` math
\ddot{a}_{\overline{n}|}
=
\frac{1-v^n}{d}
```

is the present value of an $`n`$-year annuity-certain-due.

It follows that

``` math
\operatorname{Cov}(Y_T,Z_P)
=
{}_nE_x
\left(
\ddot{a}_{\overline{n}|}
-
\ddot{a}_{x:\overline{n}|}
\right).
```

``` r

annuity_certain_due <- (1 - v^n) / d

cov_temporary_pure <- pure_APV *
  (annuity_certain_due - temporary_due)

var_temporary_immediate <-
  var_temporary_due +
  pure_variance +
  2 * cov_temporary_pure

var_temporary_immediate
#> [1] 1.410568
```

Unlike whole life annuities, temporary annuity-due and annuity-immediate
variances are generally different.

### Deferred Whole Life Annuity-Due

Let $`Y_D`$ denote the present value random variable for an $`n`$-year
deferred whole life annuity-due.

The corresponding relationship is

``` math
Y_D=\frac{Z_P-Z_D}{d},
```

where $`Z_P`$ is the pure endowment present value random variable and
$`Z_D`$ is the deferred insurance present value random variable.

Therefore,

``` math
\begin{aligned}
\operatorname{Var}(Y_D)
=
\frac{1}{d^2}
\big[
&\operatorname{Var}(Z_P)
+
\operatorname{Var}(Z_D)\\
&-
2\operatorname{Cov}(Z_P,Z_D)
\big].
\end{aligned}
```

Because both benefits require survival through the deferral period,

``` math
Z_PZ_D=v^nZ_D.
```

Consequently,

``` math
\operatorname{Cov}(Z_P,Z_D)
=
(v^n-{}_nE_x){}_{n|}A_x.
```

``` r

cov_pure_deferred <-
  (v^n - pure_APV) * deferred_APV

var_deferred_due <- (
  pure_variance +
    deferred_variance -
    2 * cov_pure_deferred
) / d^2

var_deferred_due
#> [1] 2.050641
```

### Deferred Whole Life Annuity-Immediate

The deferred annuity-immediate present value random variable is

``` math
Y_{DI}=Y_D-Z_P.
```

Therefore,

``` math
\begin{aligned}
\operatorname{Var}(Y_{DI})
={}&
\operatorname{Var}(Y_D)
+
\operatorname{Var}(Z_P)\\
&-
2\operatorname{Cov}(Y_D,Z_P).
\end{aligned}
```

Using the deferred annuity-due relationship,

``` math
\operatorname{Cov}(Y_D,Z_P)
=
\frac{
\operatorname{Var}(Z_P)
-
\operatorname{Cov}(Z_D,Z_P)
}{d}.
```

``` r

cov_deferred_annuity_pure <- (
  pure_variance -
    cov_pure_deferred
) / d

var_deferred_immediate <-
  var_deferred_due +
  pure_variance -
  2 * cov_deferred_annuity_pure

var_deferred_immediate
#> [1] 1.891241
```

### Comparing Annuity Variances

The calculated annuity variances can be summarized in a single table.

``` r

annuity_risk <- data.frame(
  Contract = c(
    "Whole Life Annuity-Due",
    "Whole Life Annuity-Immediate",
    "Temporary Annuity-Due",
    "Temporary Annuity-Immediate",
    "Deferred Annuity-Due",
    "Deferred Annuity-Immediate"
  ),

  APV = c(
    whole_due,
    whole_immediate,
    temporary_due,
    temporary_immediate,
    deferred_due,
    deferred_immediate
  ),

  Variance = c(
    var_whole_due,
    var_whole_immediate,
    var_temporary_due,
    var_temporary_immediate,
    var_deferred_due,
    var_deferred_immediate
  )
)

annuity_risk$SD <- sqrt(
  pmax(0, annuity_risk$Variance)
)

annuity_risk$CV <- ifelse(
  annuity_risk$APV > 0,
  annuity_risk$SD / annuity_risk$APV,
  NA_real_
)

knitr::kable(
  annuity_risk,
  digits = 6
)
```

| Contract                     |       APV | Variance |       SD |       CV |
|:-----------------------------|----------:|---------:|---------:|---------:|
| Whole Life Annuity-Due       | 15.475814 | 4.941820 | 2.223020 | 0.143645 |
| Whole Life Annuity-Immediate | 14.475814 | 4.941820 | 2.223020 | 0.153568 |
| Temporary Annuity-Due        | 11.929825 | 1.272144 | 1.127894 | 0.094544 |
| Temporary Annuity-Immediate  | 11.218201 | 1.410568 | 1.187673 | 0.105870 |
| Deferred Annuity-Due         |  3.545989 | 2.050641 | 1.432006 | 0.403838 |
| Deferred Annuity-Immediate   |  3.257613 | 1.891241 | 1.375224 | 0.422157 |

This comparison illustrates how different payment arrangements influence
both the expected present value and the variability of future annuity
payments.

### Verifying Annuity Variances from the Lifetime Distribution

The preceding variance formulas can also be verified directly using the
probability distribution of the curtate future lifetime.

For a life aged $`x`$, the probability that $`K_x=k`$ is

``` math
\Pr(K_x=k)
=
\frac{d_{x+k}}{\ell_x}.
```

``` r

k <- 0:(omega - x - 1)

prob <- dx(lt, x = x + k) /
  lx(lt, x = x)

sum(prob)
#> [1] 1
```

For each possible future lifetime, we can compute the present values of
the corresponding annuity payments.

``` r

Y_whole <- (1 - v^(k + 1)) / d

Y_temporary <- (
  1 - v^pmin(k + 1, n)
) / d

Y_deferred <- Y_whole - Y_temporary

Z_pure <- v^n * (k >= n)

Y_whole_immediate <- Y_whole - 1

Y_temporary_immediate <-
  Y_temporary - 1 + Z_pure

Y_deferred_immediate <-
  Y_deferred - Z_pure
```

Define a function for computing the variance of a discrete random
variable from its probability distribution.

``` r

discrete_variance <- function(values, prob) {

  mean_value <- sum(values * prob)

  sum(
    (values - mean_value)^2 * prob
  )
}
```

We can now compare the variances obtained using the actuarial identities
with those calculated directly from the lifetime distribution.

``` r

direct_variances <- c(
  discrete_variance(Y_whole, prob),

  discrete_variance(
    Y_whole_immediate, prob
  ),

  discrete_variance(
    Y_temporary, prob
  ),

  discrete_variance(
    Y_temporary_immediate, prob
  ),

  discrete_variance(
    Y_deferred, prob
  ),

  discrete_variance(
    Y_deferred_immediate, prob
  )
)

variance_verification <- data.frame(
  Contract = annuity_risk$Contract,
  Identity = annuity_risk$Variance,
  Direct = direct_variances
)

knitr::kable(
  variance_verification,
  digits = 8
)
```

| Contract                     | Identity |   Direct |
|:-----------------------------|---------:|---------:|
| Whole Life Annuity-Due       | 4.941820 | 4.941820 |
| Whole Life Annuity-Immediate | 4.941820 | 4.941820 |
| Temporary Annuity-Due        | 1.272144 | 1.272144 |
| Temporary Annuity-Immediate  | 1.410568 | 1.410568 |
| Deferred Annuity-Due         | 2.050641 | 2.050641 |
| Deferred Annuity-Immediate   | 1.891241 | 1.891241 |

``` r

all.equal(
  annuity_risk$Variance,
  direct_variances
)
#> [1] TRUE
```

This demonstrates how actuarial identities and direct probability
calculations can be used together to verify numerical results.

## Annuity Variances Across Issue Ages

The variance calculations can also be extended to multiple issue ages.

We begin with whole life and temporary annuity-due contracts.

``` r

var_whole_age <- var_Ax(
  x = x_compare, i = i, tbl = lt
) / d^2

var_temporary_age <- var_Axn(
  x = x_compare, n = n, i = i, tbl = lt
) / d^2
```

For deferred annuities, we first compute the required insurance
quantities.

``` r

pure_APV_age <- nEx(
  x = x_compare, n = n, i = i, tbl = lt
)

deferred_APV_age <- nAx(
  x = x_compare, n = n, i = i, tbl = lt
)

var_pure_age <- var_nEx(
  x = x_compare, n = n, i = i, tbl = lt
)

var_deferred_insurance_age <- var_nAx(
  x = x_compare, n = n, i = i, tbl = lt
)

cov_pure_deferred_age <-
  (v^n - pure_APV_age) *
  deferred_APV_age

var_deferred_age <- (
  var_pure_age +
    var_deferred_insurance_age -
    2 * cov_pure_deferred_age
) / d^2
```

The results can be combined for graphical comparison.

``` r

annuity_variance_long <- rbind(

  data.frame(
    x = x_compare,
    Contract = "Whole Life",
    Variance = var_whole_age
  ),

  data.frame(
    x = x_compare,
    Contract = "Temporary",
    Variance = var_temporary_age
  ),

  data.frame(
    x = x_compare,
    Contract = "Deferred Whole Life",
    Variance = var_deferred_age
  )
)

annuity_variance_long$Variance <- pmax(
  0,
  annuity_variance_long$Variance
)
```

``` r

ggplot(
  annuity_variance_long,
  aes(
    x = x,
    y = Variance,
    color = Contract
  )
) +
  geom_line(linewidth = 1) +
  labs(
    title = "Variability of Life Annuity Present Values",
    subtitle = "Annual annuities-due; interest rate = 6%",
    x = "Issue Age",
    y = "Variance of Present Value",
    color = "Contract"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](insurance-annuities_files/figure-html/unnamed-chunk-63-1.png)

The expected present value and the variance describe different aspects
of the annuity obligation.

The expected present value measures the average discounted payments,
whereas the variance reflects the uncertainty associated with the number
and timing of those payments.

## Fractional and Continuous Payments

Insurance and annuity contracts may provide payments more frequently
than once per year.

The package supports annual, fractional-payment, and continuous
valuation models, including commonly used fractional-age approximations.

### Fractional Annuity Payments

Consider a whole life annuity-due with payments made $`m`$ times per
year, each of amount $`1/m`$.

Its actuarial present value is

``` math
\ddot{a}_x^{(m)}
=
\frac{1}{m}
\sum_{k=0}^{\infty}
v^{k/m}{}_{k/m}p_x.
```

Under the uniform distribution of deaths assumption, fractional-age
survival probabilities can be obtained by interpolating between integer
ages.

The package provides dedicated functions for fractional annuity
valuation under this assumption.

``` r

payment_frequencies <- c(1, 2, 4, 12)

fractional_values <- vapply(

  payment_frequencies,

  function(m) {

    if (m == 1) {
      return(
        adotx(x = x, i = i, tbl = lt)
      )
    }

    adotx_m_udd(
      x = x, i = i, m = m, tbl = lt
    )
  },

  numeric(1)
)

fractional_comparison <- data.frame(
  Payments_Per_Year = payment_frequencies,
  APV = fractional_values
)

knitr::kable(
  fractional_comparison,
  digits = 6
)
```

| Payments_Per_Year |      APV |
|------------------:|---------:|
|                 1 | 15.47581 |
|                 2 | 15.22171 |
|                 4 | 15.09568 |
|                12 | 15.01204 |

Increasing the payment frequency changes the timing of annuity payments
and therefore changes their actuarial present value.

### Continuous Life Annuities

A continuous whole life annuity pays at a rate of 1 per year while the
annuitant is alive.

Its actuarial present value is

``` math
\overline{a}_x
=
\int_0^\infty v^t{}_tp_x\,dt.
```

Using the uniform distribution of deaths assumption within each year,

``` r

continuous_annuity <- abarx_udd(
  x = x, i = i, tbl = lt
)

continuous_annuity
#> [1] 14.97034
```

We can compare annual, fractional, and continuous annuity values.

``` r

payment_comparison <- data.frame(
  Payment_Arrangement = c(
    "Annual",
    "Semiannual",
    "Quarterly",
    "Monthly",
    "Continuous"
  ),

  APV = c(
    fractional_values,
    continuous_annuity
  )
)

knitr::kable(
  payment_comparison,
  digits = 6
)
```

| Payment_Arrangement |      APV |
|:--------------------|---------:|
| Annual              | 15.47581 |
| Semiannual          | 15.22171 |
| Quarterly           | 15.09568 |
| Monthly             | 15.01204 |
| Continuous          | 14.97034 |

``` r

payment_comparison$Payment_Arrangement <-
  factor(
    payment_comparison$Payment_Arrangement,
    levels = payment_comparison$Payment_Arrangement
  )

ggplot(
  payment_comparison,
  aes(
    x = Payment_Arrangement,
    y = APV,
    group = 1
  )
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  geom_point(
    size = 3,
    color = "#2166AC"
  ) +
  labs(
    title = "Effect of Annuity Payment Frequency",
    subtitle = "Whole life annuity-due under UDD",
    x = "Payment Arrangement",
    y = "Actuarial Present Value"
  )
```

![](insurance-annuities_files/figure-html/unnamed-chunk-67-1.png)

For a fixed annual payment rate, more frequent annuity-due payments
generally reduce the actuarial present value relative to annual payments
made entirely at the beginning of each year.

### Insurance Benefit Payment Timing

Whole life insurance benefits may be paid at the end of the year of
death, at the end of the fractional period of death, or immediately upon
death.

Under the uniform distribution of deaths assumption, the corresponding
actuarial present values can be compared as follows.

``` r

insurance_timing <- data.frame(
  Payment_Timing = c(
    "End of Year of Death",
    "End of Month of Death",
    "Moment of Death"
  ),

  APV = c(

    Ax_value,

    Ax_m_udd(
      Ax = Ax_value, i = i, m = 12
    ),

    Abarx_udd(
      Ax = Ax_value, i = i
    )
  )
)

knitr::kable(
  insurance_timing,
  digits = 6
)
```

| Payment_Timing        |      APV |
|:----------------------|---------:|
| End of Year of Death  | 0.124011 |
| End of Month of Death | 0.127385 |
| Moment of Death       | 0.127695 |

For positive interest rates, earlier benefit payments have larger
discounted values.

Consequently, insurance benefits paid immediately upon death generally
have larger actuarial present values than benefits paid at the end of
the year of death.

## Interest Rate Sensitivity

Interest rates influence the discounted value of future insurance and
annuity payments.

To investigate this relationship, consider annual effective interest
rates ranging from 1% to 10%.

``` r

interest_rates <- seq(
  0.01, 0.10, by = 0.005
)
```

We evaluate each interest rate separately using
[`vapply()`](https://rdrr.io/r/base/lapply.html).

``` r

interest_sensitivity <- data.frame(

  i = interest_rates,

  Whole_Life_Insurance = vapply(
    interest_rates,
    function(rate) {
      Ax(x = x, i = rate, tbl = lt)
    },
    numeric(1)
  ),

  Whole_Life_Annuity = vapply(
    interest_rates,
    function(rate) {
      adotx(x = x, i = rate, tbl = lt)
    },
    numeric(1)
  )
)
```

``` r

ggplot(
  interest_sensitivity,
  aes(x = i, y = Whole_Life_Insurance)
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Interest Rate Sensitivity of Whole Life Insurance",
    subtitle = "Issue age 40",
    x = "Annual Effective Interest Rate",
    y = "Actuarial Present Value"
  )
```

![](insurance-annuities_files/figure-html/unnamed-chunk-71-1.png)

``` r

ggplot(
  interest_sensitivity,
  aes(x = i, y = Whole_Life_Annuity)
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Interest Rate Sensitivity of Whole Life Annuities",
    subtitle = "Issue age 40",
    x = "Annual Effective Interest Rate",
    y = "Actuarial Present Value"
  )
```

![](insurance-annuities_files/figure-html/unnamed-chunk-72-1.png)

For fixed nonnegative benefit payments, higher interest rates reduce the
actuarial present value of future payments.

### Comparing Relative Interest Rate Sensitivity

Insurance and annuity present values have different scales, making
direct comparisons difficult.

To compare their relative sensitivity, we express each actuarial present
value relative to its value at the baseline interest rate of 6%.

``` r

relative_sensitivity <- rbind(

  data.frame(
    i = interest_rates,
    Contract = "Whole Life Insurance",
    Relative_APV =
      interest_sensitivity$Whole_Life_Insurance /
      Ax_value
  ),

  data.frame(
    i = interest_rates,
    Contract = "Whole Life Annuity-Due",
    Relative_APV =
      interest_sensitivity$Whole_Life_Annuity /
      whole_due
  )
)
```

``` r

ggplot(
  relative_sensitivity,
  aes(
    x = i,
    y = Relative_APV,
    color = Contract
  )
) +
  geom_line(linewidth = 1) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_vline(
    xintercept = i,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Relative Interest Rate Sensitivity",
    subtitle = "Relative to the actuarial present value at 6%",
    x = "Annual Effective Interest Rate",
    y = "Relative Actuarial Present Value",
    color = "Contract"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](insurance-annuities_files/figure-html/unnamed-chunk-74-1.png)

This representation allows contracts with different benefit structures
to be compared on a common scale.

More comprehensive sensitivity analyses, including mortality and
portfolio risk, are developed in the accompanying article on Actuarial
Risk and Sensitivity Analysis.

## Practical Applications

The preceding examples use unit insurance benefits and unit annual
annuity payments.

For practical applications, the results can be scaled to reflect actual
contractual benefit amounts.

If $`Z`$ denotes the present value random variable for a unit benefit
and $`B`$ is a fixed benefit amount, then

``` math
\operatorname{E}[BZ]
=
B\operatorname{E}[Z],
```

and

``` math
\operatorname{Var}(BZ)
=
B^2\operatorname{Var}(Z).
```

The standard deviation scales linearly with the benefit amount.

``` math
\operatorname{SD}(BZ)
=
B\operatorname{SD}(Z),
```

for $`B>0`$.

### Whole Life Insurance

Consider a whole life insurance with a death benefit of 100,000.

``` r

benefit <- 100000

insurance_application <- c(

  Expected_Present_Value =
    benefit * Ax_value,

  Variance =
    benefit^2 * var_Ax_value,

  Standard_Deviation =
    benefit * sqrt(max(0, var_Ax_value))
)

insurance_application
#> Expected_Present_Value               Variance     Standard_Deviation 
#>               12401.05           158335280.90               12583.13
```

### Whole Life Annuity

Consider a whole life annuity-due providing annual payments of 20,000.

``` r

annual_payment <- 20000

annuity_application <- c(

  Expected_Present_Value =
    annual_payment * whole_due,

  Variance =
    annual_payment^2 * var_whole_due,

  Standard_Deviation =
    annual_payment *
      sqrt(max(0, var_whole_due))
)

annuity_application
#> Expected_Present_Value               Variance     Standard_Deviation 
#>           3.095163e+05           1.976728e+09           4.446041e+04
```

These calculations illustrate how actuarial quantities computed for unit
benefits can be used to evaluate actual insurance and annuity
obligations.

The expected present value measures the expected discounted benefit
cost, while the standard deviation provides a measure of uncertainty
around that cost.

Premiums, expenses, policyholder behavior, and other financial
considerations are not included in these benefit-only calculations.

## Summary

This article demonstrates how `mqriskR` can be used to evaluate a wide
range of life insurance and annuity contracts.

The examples illustrate:

- Actuarial present values for whole life, term, pure endowment,
  endowment, and deferred insurance.
- Second moments and variances of insurance present value random
  variables.
- Valuation of whole life, temporary, and deferred life annuities.
- Relationships between insurance and annuity present values.
- Derivation of annuity variances from insurance functions.
- Verification of actuarial results using the lifetime distribution.
- Comparisons across issue ages.
- Fractional and continuous benefit payment arrangements.
- Interest rate sensitivity.
- Scaling actuarial quantities to actual benefit amounts.

These quantities provide the foundation for premium calculations, policy
reserves, loss random variables, and more advanced actuarial risk
analysis.

Additional tutorials and function documentation are available on the
[package website](https://aokine.github.io/mqriskR/).

## Related Functions

### Insurance Functions

| Contract | APV | Second Moment | Variance |
|:---|:---|:---|:---|
| Whole Life | [`Ax()`](https://aokine.github.io/mqriskR/reference/Ax.md) | [`A2x()`](https://aokine.github.io/mqriskR/reference/A2x.md) | [`var_Ax()`](https://aokine.github.io/mqriskR/reference/var_Ax.md) |
| Term | [`Axn1()`](https://aokine.github.io/mqriskR/reference/Axn1.md) | [`A2xn1()`](https://aokine.github.io/mqriskR/reference/A2xn1.md) | [`var_Axn1()`](https://aokine.github.io/mqriskR/reference/var_Axn1.md) |
| Pure Endowment | [`nEx()`](https://aokine.github.io/mqriskR/reference/nEx.md) | [`A2nEx()`](https://aokine.github.io/mqriskR/reference/A2nEx.md) | [`var_nEx()`](https://aokine.github.io/mqriskR/reference/var_nEx.md) |
| Endowment | [`Axn()`](https://aokine.github.io/mqriskR/reference/Axn.md) | [`A2xn()`](https://aokine.github.io/mqriskR/reference/A2xn.md) | [`var_Axn()`](https://aokine.github.io/mqriskR/reference/var_Axn.md) |
| Deferred Whole Life | [`nAx()`](https://aokine.github.io/mqriskR/reference/nAx.md) | [`A2nAx()`](https://aokine.github.io/mqriskR/reference/A2nAx.md) | [`var_nAx()`](https://aokine.github.io/mqriskR/reference/var_nAx.md) |

### Annuity Functions

| Contract | Annuity-Due | Annuity-Immediate |
|:---|:---|:---|
| Whole Life | [`adotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md) | [`ax()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md) |
| Temporary | [`adotxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md) | [`axn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md) |
| Deferred Whole Life | [`nadotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md) | [`nax()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md) |

### Fractional and Continuous Valuation

| Function | Description |
|:---|:---|
| [`adotx_m_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md) | Fractional whole life annuity-due under UDD |
| [`abarx_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md) | Continuous whole life annuity under UDD |
| [`Ax_m_udd()`](https://aokine.github.io/mqriskR/reference/Ax_m_udd.md) | Fractional whole life insurance under UDD |
| [`Abarx_udd()`](https://aokine.github.io/mqriskR/reference/Abarx_udd.md) | Continuous whole life insurance under UDD |

For detailed function arguments, additional valuation methods, and
computational examples, consult the [function
reference](https://aokine.github.io/mqriskR/reference/index.html).
