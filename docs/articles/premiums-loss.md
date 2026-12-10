# Premiums and Loss Random Variables

## Introduction

The valuation of life insurance and annuity benefits provides the
foundation for determining insurance premiums.

While actuarial present values describe the expected discounted value of
future benefits, premium calculations also account for the expected
discounted value of future premium payments.

The difference between the present value of benefits and the present
value of premiums defines the insurer’s loss random variable.

The `mqriskR` package provides functions for calculating net premiums
and evaluating the expected value and variance of loss random variables
under various insurance arrangements.

This article demonstrates how to:

- Calculate net premiums using the equivalence principle.
- Compute expected losses and loss variances.
- Compare premiums across insurance contracts and issue ages.
- Investigate the effects of premium loading.
- Examine the probability and magnitude of financial loss.
- Derive loss moments using existing actuarial functions.
- Compare alternative premium payment arrangements.
- Scale unit-benefit calculations to actual insurance amounts.

The examples build on the concepts introduced in [Working with Life
Tables](https://aokine.github.io/mqriskR/articles/life-tables.md) and
[Life Insurance and Annuity
Valuation](https://aokine.github.io/mqriskR/articles/insurance-annuities.md).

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
6%, an issue age of 40, and a term or deferral period of 20 years.

``` r

i <- 0.06

v <- 1 / (1 + i)

d <- i / (1 + i)

x <- 40

n <- 20

omega <- max(lt_data_closed$x)
```

We also define vectors of valid issue ages for subsequent comparisons.

``` r

x_vals <- lt_data$x[lt_data$lx > 0]

x_compare <- x_vals[
  x_vals + n < omega
]
```

All calculations initially assume a unit insurance benefit, annual
premiums payable in advance, and no expenses or policy lapses.

## The Equivalence Principle

Let $`Z`$ denote the present value random variable associated with
insurance benefits, and let $`Y`$ denote the present value random
variable associated with a unit premium payment stream.

If $`P`$ is the annual premium, the insurer’s loss random variable at
issue is

``` math
L_0=Z-PY.
```

Its expected value is

``` math
\operatorname{E}[L_0]
=
\operatorname{E}[Z]
-
P\operatorname{E}[Y].
```

Under the equivalence principle, the net premium is determined such that

``` math
\operatorname{E}[L_0]=0.
```

Consequently,

``` math
P=
\frac{\operatorname{E}[Z]}
{\operatorname{E}[Y]}.
```

The equivalence principle balances the expected present value of
benefits against the expected present value of premiums.

However, it does not eliminate the uncertainty associated with the
actual financial outcome of an individual insurance contract.

### Variance of the Loss Random Variable

For a fixed premium $`P`$,

``` math
\begin{aligned}
\operatorname{Var}(L_0)
={}&
\operatorname{Var}(Z)
+
P^2\operatorname{Var}(Y)\\
&-
2P\operatorname{Cov}(Z,Y).
\end{aligned}
```

The covariance term is important because insurance benefits and premium
payments generally depend on the same underlying future lifetime.

For example, an early death may result in a relatively large discounted
insurance benefit and relatively few premium payments.

Conversely, a long future lifetime may result in a smaller discounted
insurance benefit and a larger number of premium payments.

## Whole Life Insurance

Consider a whole life insurance paying 1 at the end of the year of
death, with annual premiums payable at the beginning of each year while
the insured is alive.

### Calculating the Net Premium

The annual net premium is

``` math
P_x=
\frac{A_x}{\ddot{a}_x}.
```

We first compute the actuarial present values of benefits and premium
payments.

``` r

Ax_value <- Ax(
  x = x, i = i, tbl = lt
)

adotx_value <- adotx(
  x = x, i = i, tbl = lt
)

P_manual <- Ax_value / adotx_value

P_manual
#> [1] 0.008013182
```

The
[`Px()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
function computes the annual net premium directly.

``` r

P_whole <- Px(
  x = x, i = i, tbl = lt
)

P_whole
#> [1] 0.008013182
```

We can verify the equivalence of the two approaches.

``` r

all.equal(
  P_whole,
  P_manual
)
#> [1] TRUE
```

### Expected Loss at Issue

The expected loss at issue is

``` math
\operatorname{E}[L_0]
=
A_x-P_x\ddot{a}_x.
```

Under the equivalence principle, this quantity is zero.

The
[`EL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
function computes the expected loss for a specified premium.

``` r

mean_loss_whole <- EL0x(
  x = x,
  i = i,
  P = P_whole,
  tbl = lt
)

mean_loss_whole
#> [1] 1.387779e-17
```

We can verify the result directly.

``` r

all.equal(
  mean_loss_whole,
  Ax_value - P_whole * adotx_value
)
#> [1] TRUE

all.equal(
  mean_loss_whole,
  0
)
#> [1] TRUE
```

Small nonzero values may arise from floating-point rounding.

### Variance of Loss at Issue

The whole life insurance and annuity-due present value random variables
satisfy

``` math
Y=\frac{1-Z}{d}.
```

Substituting into the loss random variable,

``` math
\begin{aligned}
L_0
&=Z-PY\\
&=Z-P\left(\frac{1-Z}{d}\right)\\
&=\left(1+\frac{P}{d}\right)Z
-\frac{P}{d}.
\end{aligned}
```

Consequently,

``` math
\operatorname{Var}(L_0)
=
\left(1+\frac{P}{d}\right)^2
\operatorname{Var}(Z).
```

The
[`varL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
function computes this variance directly.

``` r

var_loss_whole <- varL0x(
  x = x,
  i = i,
  P = P_whole,
  tbl = lt
)

var_loss_whole
#> [1] 0.02063383
```

We can verify the result using the insurance variance.

``` r

var_benefit_whole <- var_Ax(
  x = x, i = i, tbl = lt
)

all.equal(
  var_loss_whole,
  (1 + P_whole / d)^2 *
    var_benefit_whole
)
#> [1] TRUE
```

The standard deviation of the loss random variable is

``` r

sqrt(max(0, var_loss_whole))
#> [1] 0.1436448
```

Although the expected loss is zero, the variance is generally positive.

The equivalence principle therefore ensures actuarial balance in
expectation, rather than a zero financial loss for every possible future
lifetime.

## Term Insurance

Consider an $`n`$-year term insurance paying 1 at the end of the year of
death if death occurs within the term.

Annual premiums are payable in advance while the insured is alive, for
at most $`n`$ years.

### Calculating the Net Premium

The annual net premium is

``` math
P_{x:\overline{n}|}^{1}
=
\frac{
A_{x:\overline{n}|}^{1}
}{
\ddot{a}_{x:\overline{n}|}
}.
```

``` r

term_APV <- Axn1(
  x = x, n = n, i = i, tbl = lt
)

temporary_due <- adotxn(
  x = x, n = n, i = i, tbl = lt
)

P_term <- Pxn1(
  x = x, n = n, i = i, tbl = lt
)

P_term
#> [1] 0.003047065
```

We can verify the premium calculation.

``` r

all.equal(
  P_term,
  term_APV / temporary_due
)
#> [1] TRUE
```

### Expected Loss and Variance

The expected loss is

``` math
\operatorname{E}[L_0]
=
A_{x:\overline{n}|}^{1}
-
P\ddot{a}_{x:\overline{n}|}.
```

The corresponding expected loss and variance can be computed using
[`EL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
and
[`varL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md).

``` r

mean_loss_term <- EL0xn1(
  x = x,
  n = n,
  i = i,
  P = P_term,
  tbl = lt
)

var_loss_term <- varL0xn1(
  x = x,
  n = n,
  i = i,
  P = P_term,
  tbl = lt
)

c(
  Premium = P_term,
  Expected_Loss = mean_loss_term,
  Variance = var_loss_term,
  SD = sqrt(max(0, var_loss_term))
)
#>       Premium Expected_Loss      Variance            SD 
#>   0.003047065   0.000000000   0.020306720   0.142501649
```

Under the equivalence principle,

``` r

all.equal(
  mean_loss_term,
  0
)
#> [1] TRUE
```

### Understanding the Variance

Let $`Z_T`$ denote the term insurance present value random variable and
$`Z_P`$ the pure endowment present value random variable.

The temporary annuity-due random variable satisfies

``` math
Y_T=\frac{1-Z_T-Z_P}{d}.
```

Therefore,

``` math
L_0=
\left(1+\frac{P}{d}\right)Z_T
+
\frac{P}{d}Z_P
-
\frac{P}{d}.
```

Because the term insurance and pure endowment benefits are mutually
exclusive,

``` math
\operatorname{Cov}(Z_T,Z_P)
=
-\operatorname{E}[Z_T]\operatorname{E}[Z_P].
```

It follows that

``` math
\begin{aligned}
\operatorname{Var}(L_0)
={}&
\left(1+\frac{P}{d}\right)^2
\operatorname{Var}(Z_T)\\
&+
\left(\frac{P}{d}\right)^2
\operatorname{Var}(Z_P)\\
&+
2\left(1+\frac{P}{d}\right)
\frac{P}{d}
\operatorname{Cov}(Z_T,Z_P).
\end{aligned}
```

We can verify the package calculation using this relationship.

``` r

pure_APV <- nEx(
  x = x, n = n, i = i, tbl = lt
)

var_term_benefit <- var_Axn1(
  x = x, n = n, i = i, tbl = lt
)

var_pure_benefit <- var_nEx(
  x = x, n = n, i = i, tbl = lt
)

cov_term_pure <- -term_APV * pure_APV

var_loss_term_manual <-
  (1 + P_term / d)^2 *
    var_term_benefit +
  (P_term / d)^2 *
    var_pure_benefit +
  2 * (1 + P_term / d) *
    (P_term / d) *
    cov_term_pure

all.equal(
  var_loss_term,
  var_loss_term_manual
)
#> [1] "Mean relative difference: 0.05760548"
```

## Endowment Insurance

An $`n`$-year endowment insurance pays 1 at the end of the year of death
if death occurs within the term, or 1 at maturity if the insured
survives.

Annual premiums are payable in advance while the insured is alive, for
at most $`n`$ years.

### Calculating the Net Premium

The annual net premium is

``` math
P_{x:\overline{n}|}
=
\frac{
A_{x:\overline{n}|}
}{
\ddot{a}_{x:\overline{n}|}
}.
```

``` r

endowment_APV <- Axn(
  x = x, n = n, i = i, tbl = lt
)

P_endowment <- Pxn(
  x = x, n = n, i = i, tbl = lt
)

P_endowment
#> [1] 0.02721975
```

``` r

all.equal(
  P_endowment,
  endowment_APV / temporary_due
)
#> [1] TRUE
```

### Expected Loss and Variance

The expected loss and variance can be computed directly.

``` r

mean_loss_endowment <- EL0xn(
  x = x,
  n = n,
  i = i,
  P = P_endowment,
  tbl = lt
)

var_loss_endowment <- varL0xn(
  x = x,
  n = n,
  i = i,
  P = P_endowment,
  tbl = lt
)

c(
  Premium = P_endowment,
  Expected_Loss = mean_loss_endowment,
  Variance = var_loss_endowment,
  SD = sqrt(max(0, var_loss_endowment))
)
#>       Premium Expected_Loss      Variance            SD 
#>   0.027219750   0.000000000   0.008938571   0.094544018
```

The endowment insurance and temporary annuity-due random variables
satisfy

``` math
Y_T=\frac{1-Z_E}{d}.
```

Consequently,

``` math
L_0=
\left(1+\frac{P}{d}\right)Z_E
-
\frac{P}{d}.
```

The variance is therefore

``` math
\operatorname{Var}(L_0)
=
\left(1+\frac{P}{d}\right)^2
\operatorname{Var}(Z_E).
```

``` r

all.equal(
  var_loss_endowment,

  (1 + P_endowment / d)^2 *
    var_Axn(
      x = x, n = n, i = i, tbl = lt
    )
)
#> [1] TRUE
```

## Pure Endowment

An $`n`$-year pure endowment pays 1 at the end of $`n`$ years if the
insured survives to that time.

We assume that annual premiums are payable in advance while the insured
is alive, for at most $`n`$ years.

### Calculating the Net Premium

The annual net premium is

``` math
P_{\text{PE}}
=
\frac{{}_nE_x}
{\ddot{a}_{x:\overline{n}|}}.
```

``` r

P_pure <- PnEx(
  x = x, n = n, i = i, tbl = lt
)

P_pure
#> [1] 0.02417268
```

``` r

all.equal(
  P_pure,
  pure_APV / temporary_due
)
#> [1] TRUE
```

### Expected Loss

Although a dedicated expected loss function for pure endowments is not
currently provided, the expected loss can be computed using existing
actuarial functions.

``` math
\operatorname{E}[L_0]
=
{}_nE_x
-
P\ddot{a}_{x:\overline{n}|}.
```

``` r

mean_loss_pure <-
  pure_APV -
  P_pure * temporary_due

mean_loss_pure
#> [1] 0
```

### Variance of Loss

The loss random variable is

``` math
L_0=Z_P-PY_T.
```

Its variance is

``` math
\begin{aligned}
\operatorname{Var}(L_0)
={}&
\operatorname{Var}(Z_P)
+
P^2\operatorname{Var}(Y_T)\\
&-
2P\operatorname{Cov}(Z_P,Y_T).
\end{aligned}
```

Using the insurance-annuity identity,

``` math
\operatorname{Var}(Y_T)
=
\frac{\operatorname{Var}(Z_E)}{d^2}.
```

If the insured survives to maturity, all $`n`$ premium payments are
made.

Consequently,

``` math
\operatorname{Cov}(Z_P,Y_T)
=
{}_nE_x
\left(
\ddot{a}_{\overline{n}|}
-
\ddot{a}_{x:\overline{n}|}
\right),
```

where

``` math
\ddot{a}_{\overline{n}|}
=
\frac{1-v^n}{d}.
```

The required quantities can be computed as follows.

``` r

annuity_certain_due <- (1 - v^n) / d

var_temporary_due <- var_Axn(
  x = x, n = n, i = i, tbl = lt
) / d^2

cov_pure_annuity <- pure_APV *
  (annuity_certain_due - temporary_due)

var_loss_pure <-
  var_pure_benefit +
  P_pure^2 * var_temporary_due -
  2 * P_pure * cov_pure_annuity

c(
  Premium = P_pure,
  Expected_Loss = mean_loss_pure,
  Variance = var_loss_pure,
  SD = sqrt(max(0, var_loss_pure))
)
#>       Premium Expected_Loss      Variance            SD 
#>   0.024172685   0.000000000   0.004316892   0.065703058
```

This example illustrates how loss moments can be derived by combining
existing package functions with actuarial identities.

## Deferred Whole Life Insurance

An $`n`$-year deferred whole life insurance pays 1 at the end of the
year of death, provided death occurs after the deferral period.

Its actuarial present value is

``` math
{}_{n|}A_x
=
{}_nE_x A_{x+n}.
```

``` r

deferred_APV <- nAx(
  x = x, n = n, i = i, tbl = lt
)
```

Unlike the benefit payment arrangement, the premium payment arrangement
is not uniquely determined by the deferral period.

Several premium payment arrangements are possible.

### Premiums Payable Throughout Life

Suppose premiums are payable annually in advance while the insured is
alive, including during the deferral period.

The annual net premium is

``` math
P_{\text{D,life}}
=
\frac{{}_{n|}A_x}{\ddot{a}_x}.
```

``` r

P_deferred_life <-
  deferred_APV / adotx_value

P_deferred_life
#> [1] 0.005664294
```

### Premiums Payable During the Deferral Period

Alternatively, premiums may be payable only during the first $`n`$
years, provided the insured remains alive.

The annual net premium is

``` math
P_{\text{D,temp}}
=
\frac{{}_{n|}A_x}
{\ddot{a}_{x:\overline{n}|}}.
```

``` r

P_deferred_temp <-
  deferred_APV / temporary_due

P_deferred_temp
#> [1] 0.007347933
```

### Premiums Payable After the Deferral Period

A third arrangement provides for premium payments beginning at time
$`n`$, conditional on survival.

The annual net premium is

``` math
P_{\text{D,deferred}}
=
\frac{{}_{n|}A_x}
{{}_{n|}\ddot{a}_x}.
```

``` r

deferred_due <- nadotx(
  x = x, n = n, i = i, tbl = lt
)

P_deferred_after <-
  deferred_APV / deferred_due

P_deferred_after
#> [1] 0.02472077
```

Because both the benefits and premiums are deferred, the common survival
and discounting factor cancels.

Consequently,

``` math
P_{\text{D,deferred}}
=
\frac{A_{x+n}}{\ddot{a}_{x+n}}.
```

``` r

all.equal(
  P_deferred_after,

  Px(
    x = x + n,
    i = i,
    tbl = lt
  )
)
#> [1] TRUE
```

### Comparing Premium Payment Arrangements

``` r

deferred_premium_comparison <- data.frame(
  Arrangement = c(
    "Throughout Life",
    "During Deferral Period",
    "After Deferral Period"
  ),

  Premium = c(
    P_deferred_life,
    P_deferred_temp,
    P_deferred_after
  )
)

knitr::kable(
  deferred_premium_comparison,
  digits = 6
)
```

| Arrangement            |  Premium |
|:-----------------------|---------:|
| Throughout Life        | 0.005664 |
| During Deferral Period | 0.007348 |
| After Deferral Period  | 0.024721 |

Although the insurance benefit is identical in all three cases, the
annual premiums differ because the timing and expected number of premium
payments differ.

### Loss Moments for Deferred Insurance

Consider the first arrangement, where premiums are payable throughout
life.

The expected loss is

``` math
\operatorname{E}[L_0]
=
{}_{n|}A_x-P\ddot{a}_x.
```

Let $`Z_D`$ denote the deferred insurance present value random variable
and $`Z_W`$ the whole life insurance present value random variable.

Since

``` math
Y_W=\frac{1-Z_W}{d},
```

we have

``` math
\operatorname{Cov}(Z_D,Y_W)
=
-\frac{\operatorname{Cov}(Z_D,Z_W)}{d}.
```

Furthermore, because $`Z_W=Z_T+Z_D`$ and $`Z_TZ_D=0`$,

``` math
Z_DZ_W=Z_D^2.
```

Therefore,

``` math
\operatorname{Cov}(Z_D,Z_W)
=
\operatorname{E}[Z_D^2]
-
\operatorname{E}[Z_D]\operatorname{E}[Z_W].
```

The variance of the loss random variable can be computed using these
relationships.

``` r

deferred_second <- A2nAx(
  x = x, n = n, i = i, tbl = lt
)

var_deferred_benefit <- var_nAx(
  x = x, n = n, i = i, tbl = lt
)

var_whole_due <- var_benefit_whole / d^2

cov_deferred_whole_insurance <-
  deferred_second -
  deferred_APV * Ax_value

cov_deferred_whole_annuity <-
  -cov_deferred_whole_insurance / d

mean_loss_deferred <-
  deferred_APV -
  P_deferred_life * adotx_value

var_loss_deferred <-
  var_deferred_benefit +
  P_deferred_life^2 * var_whole_due -
  2 * P_deferred_life *
    cov_deferred_whole_annuity

c(
  Premium = P_deferred_life,
  Expected_Loss = mean_loss_deferred,
  Variance = var_loss_deferred,
  SD = sqrt(max(0, var_loss_deferred))
)
#>       Premium Expected_Loss      Variance            SD 
#>   0.005664294   0.000000000   0.004227083   0.065016023
```

Different premium payment arrangements produce different loss
distributions, even when the insurance benefits are identical.

## Comparing Insurance Premiums and Loss Moments

We can summarize the preceding calculations for the five major insurance
contracts.

For deferred insurance, we use the arrangement in which premiums are
payable throughout life.

``` r

premium_comparison <- data.frame(
  Contract = c(
    "Whole Life",
    "Term",
    "Pure Endowment",
    "Endowment",
    "Deferred Whole Life"
  ),

  Premium = c(
    P_whole,
    P_term,
    P_pure,
    P_endowment,
    P_deferred_life
  ),

  Expected_Loss = c(
    mean_loss_whole,
    mean_loss_term,
    mean_loss_pure,
    mean_loss_endowment,
    mean_loss_deferred
  ),

  Variance = c(
    var_loss_whole,
    var_loss_term,
    var_loss_pure,
    var_loss_endowment,
    var_loss_deferred
  )
)

premium_comparison$SD <- sqrt(
  pmax(0, premium_comparison$Variance)
)

knitr::kable(
  premium_comparison,
  digits = 6
)
```

| Contract            |  Premium | Expected_Loss | Variance |       SD |
|:--------------------|---------:|--------------:|---------:|---------:|
| Whole Life          | 0.008013 |             0 | 0.020634 | 0.143645 |
| Term                | 0.003047 |             0 | 0.020307 | 0.142502 |
| Pure Endowment      | 0.024173 |             0 | 0.004317 | 0.065703 |
| Endowment           | 0.027220 |             0 | 0.008939 | 0.094544 |
| Deferred Whole Life | 0.005664 |             0 | 0.004227 | 0.065016 |

All five contracts have an expected loss of zero under the equivalence
principle, apart from possible numerical rounding.

However, their premiums and loss variances differ because of differences
in benefit structures and premium payment arrangements.

### Relationship Between Term, Pure Endowment, and Endowment Premiums

An endowment insurance combines a term insurance and a pure endowment.

When all three contracts use the same premium payment arrangement,

``` math
P_{x:\overline{n}|}
=
P_{x:\overline{n}|}^{1}
+
P_{\text{PE}}.
```

``` r

all.equal(
  P_endowment,
  P_term + P_pure
)
#> [1] TRUE
```

This follows directly from the additivity of the actuarial present
values of benefits and the common premium annuity denominator.

## Comparing Net Premiums Across Issue Ages

Many premium functions in `mqriskR` support vectorized calculations.

We can compute premiums simultaneously for a range of issue ages.

``` r

premium_values <- data.frame(
  x = x_compare,

  Whole_Life = Px(
    x = x_compare,
    i = i,
    tbl = lt
  ),

  Term = Pxn1(
    x = x_compare,
    n = n,
    i = i,
    tbl = lt
  ),

  Pure_Endowment = PnEx(
    x = x_compare,
    n = n,
    i = i,
    tbl = lt
  ),

  Endowment = Pxn(
    x = x_compare,
    n = n,
    i = i,
    tbl = lt
  ),

  Deferred = nAx(
    x = x_compare,
    n = n,
    i = i,
    tbl = lt
  ) / adotx(
    x = x_compare,
    i = i,
    tbl = lt
  )
)

head(premium_values)
#>   x  Whole_Life         Term Pure_Endowment  Endowment     Deferred
#> 1 0 0.001466173 0.0009142037     0.02553209 0.02644630 0.0008269474
#> 2 1 0.001074995 0.0002948938     0.02554364 0.02583853 0.0008686800
#> 3 2 0.001101783 0.0002709717     0.02553762 0.02580860 0.0009120474
#> 4 3 0.001144772 0.0002663822     0.02553096 0.02579734 0.0009580852
#> 5 4 0.001196255 0.0002703479     0.02552364 0.02579399 0.0010066130
#> 6 5 0.001255031 0.0002806359     0.02551616 0.02579680 0.0010579780
```

For graphical comparisons, we convert the results to long format.

``` r

premium_labels <- c(
  Whole_Life = "Whole Life",
  Term = "Term",
  Pure_Endowment = "Pure Endowment",
  Endowment = "Endowment",
  Deferred = "Deferred Whole Life"
)

premium_long <- do.call(
  rbind,
  lapply(
    names(premium_labels),
    function(contract) {

      data.frame(
        x = premium_values$x,
        Contract = premium_labels[[contract]],
        Premium = premium_values[[contract]]
      )
    }
  )
)
```

``` r

ggplot(
  premium_long,
  aes(
    x = x,
    y = Premium,
    color = Contract
  )
) +
  geom_line(linewidth = 1) +
  labs(
    title = "Annual Net Premiums by Issue Age",
    subtitle = "20-year term or deferral period; interest rate = 6%",
    x = "Issue Age",
    y = "Annual Net Premium per Unit Benefit",
    color = "Contract"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](premiums-loss_files/figure-html/unnamed-chunk-36-1.png)

Premiums reflect both the expected discounted benefits and the expected
discounted premium payments.

For example, whole life insurance premiums generally increase with issue
age because death benefits are expected to be paid sooner and fewer
premium payments are expected to be received.

## Comparing Loss Variances Across Issue Ages

We can also compare the variability of loss random variables across
issue ages.

We begin with contracts for which dedicated loss variance functions are
available.

``` r

loss_variance_values <- data.frame(
  x = x_compare,

  Whole_Life = varL0x(
    x = x_compare,
    i = i,
    P = premium_values$Whole_Life,
    tbl = lt
  ),

  Term = varL0xn1(
    x = x_compare,
    n = n,
    i = i,
    P = premium_values$Term,
    tbl = lt
  ),

  Endowment = varL0xn(
    x = x_compare,
    n = n,
    i = i,
    P = premium_values$Endowment,
    tbl = lt
  )
)
```

The remaining loss variances can be computed using the relationships
developed earlier.

``` r

pure_APV_age <- nEx(
  x = x_compare,
  n = n,
  i = i,
  tbl = lt
)

temporary_due_age <- adotxn(
  x = x_compare,
  n = n,
  i = i,
  tbl = lt
)

var_pure_age <- var_nEx(
  x = x_compare,
  n = n,
  i = i,
  tbl = lt
)

var_temporary_due_age <- var_Axn(
  x = x_compare,
  n = n,
  i = i,
  tbl = lt
) / d^2

cov_pure_annuity_age <-
  pure_APV_age *
  (annuity_certain_due - temporary_due_age)

loss_variance_values$Pure_Endowment <-
  var_pure_age +
  premium_values$Pure_Endowment^2 *
    var_temporary_due_age -
  2 * premium_values$Pure_Endowment *
    cov_pure_annuity_age
```

For deferred whole life insurance,

``` r

deferred_APV_age <- nAx(
  x = x_compare,
  n = n,
  i = i,
  tbl = lt
)

deferred_second_age <- A2nAx(
  x = x_compare,
  n = n,
  i = i,
  tbl = lt
)

whole_APV_age <- Ax(
  x = x_compare,
  i = i,
  tbl = lt
)

var_deferred_age <- var_nAx(
  x = x_compare,
  n = n,
  i = i,
  tbl = lt
)

var_whole_due_age <- var_Ax(
  x = x_compare,
  i = i,
  tbl = lt
) / d^2

cov_deferred_annuity_age <- -(
  deferred_second_age -
    deferred_APV_age * whole_APV_age
) / d

loss_variance_values$Deferred <-
  var_deferred_age +
  premium_values$Deferred^2 *
    var_whole_due_age -
  2 * premium_values$Deferred *
    cov_deferred_annuity_age
```

We combine the results for graphical comparison.

``` r

loss_variance_long <- do.call(
  rbind,
  lapply(
    names(premium_labels),
    function(contract) {

      data.frame(
        x = loss_variance_values$x,
        Contract = premium_labels[[contract]],
        Variance = pmax(
          0,
          loss_variance_values[[contract]]
        )
      )
    }
  )
)
```

``` r

ggplot(
  loss_variance_long,
  aes(
    x = x,
    y = Variance,
    color = Contract
  )
) +
  geom_line(linewidth = 1) +
  labs(
    title = "Variance of Loss by Issue Age",
    subtitle = "Net premiums determined using the equivalence principle",
    x = "Issue Age",
    y = "Variance of Loss at Issue",
    color = "Contract"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](premiums-loss_files/figure-html/unnamed-chunk-41-1.png)

Although the expected loss is zero for every contract under the
equivalence principle, the variability of loss may differ substantially
across contracts and issue ages.

## Premium Loading

The equivalence principle determines a premium that balances the
expected present values of benefits and premium payments.

In practice, insurers may charge premiums that exceed the net premium to
account for expenses, uncertainty, profit objectives, and other
financial considerations.

In this section, we consider a simple illustrative loading applied
directly to the net premium.

Let $`P^*`$ denote the net premium determined using the equivalence
principle.

We define a loaded premium by

``` math
P_\theta=(1+\theta)P^*,
```

where $`\theta`$ is the proportional premium loading.

This is a simplified premium loading model rather than a complete gross
premium calculation.

### Effect on Expected Loss

For whole life insurance,

``` math
\operatorname{E}[L_0]
=
A_x-P_\theta\ddot{a}_x.
```

Substituting the loaded premium,

``` math
\begin{aligned}
\operatorname{E}[L_0]
&=
A_x-(1+\theta)P^*\ddot{a}_x\\
&=
A_x-(1+\theta)A_x\\
&=-\theta A_x.
\end{aligned}
```

Therefore, a positive loading produces a negative expected loss,
representing an expected gain under the assumed model.

Consider a premium that is 10% greater than the net premium.

``` r

theta <- 0.10

P_loaded <- (1 + theta) * P_whole

mean_loss_loaded <- EL0x(
  x = x,
  i = i,
  P = P_loaded,
  tbl = lt
)

c(
  Net_Premium = P_whole,
  Loaded_Premium = P_loaded,
  Expected_Loss = mean_loss_loaded
)
#>    Net_Premium Loaded_Premium  Expected_Loss 
#>    0.008013182    0.008814500   -0.012401051
```

``` r

all.equal(
  mean_loss_loaded,
  -theta * Ax_value
)
#> [1] TRUE
```

### Effect on Loss Variance

For whole life insurance,

``` math
\operatorname{Var}(L_0)
=
\left(1+\frac{P}{d}\right)^2
\operatorname{Var}(Z).
```

Substituting the loaded premium,

``` math
\operatorname{Var}(L_0)
=
\left(
1+\frac{(1+\theta)P^*}{d}
\right)^2
\operatorname{Var}(Z).
```

For a positive interest rate and a nondegenerate insurance present value
random variable, the loss variance increases as the premium increases.

``` r

var_loss_loaded <- varL0x(
  x = x,
  i = i,
  P = P_loaded,
  tbl = lt
)

loading_comparison <- data.frame(
  Premium_Basis = c(
    "Net Premium",
    "10% Loaded Premium"
  ),

  Premium = c(
    P_whole,
    P_loaded
  ),

  Expected_Loss = c(
    mean_loss_whole,
    mean_loss_loaded
  ),

  Variance = c(
    var_loss_whole,
    var_loss_loaded
  )
)

loading_comparison$SD <- sqrt(
  pmax(0, loading_comparison$Variance)
)

knitr::kable(
  loading_comparison,
  digits = 6
)
```

| Premium_Basis      |  Premium | Expected_Loss | Variance |       SD |
|:-------------------|---------:|--------------:|---------:|---------:|
| Net Premium        | 0.008013 |      0.000000 | 0.020634 | 0.143645 |
| 10% Loaded Premium | 0.008815 |     -0.012401 | 0.021149 | 0.145426 |

This illustrates an important distinction between expected financial
outcomes and variability.

A higher premium improves the expected financial outcome for the
insurer, but it can also increase the variance of the loss random
variable.

This does not imply that charging a higher premium necessarily increases
the insurer’s downside risk.

## Sensitivity to Premium Loading

We now investigate the effect of alternative premium loading levels.

The loading ranges from -20% to 50%.

Negative values represent premiums below the equivalence premium, while
positive values represent premiums above it.

``` r

loading_levels <- seq(
  -0.20, 0.50, by = 0.01
)

loading_sensitivity <- data.frame(
  Loading = loading_levels,

  Premium =
    (1 + loading_levels) * P_whole
)
```

The expected loss and variance can be computed for each premium.

``` r

loading_sensitivity$Expected_Loss <- vapply(
  loading_sensitivity$Premium,

  function(premium) {
    EL0x(
      x = x,
      i = i,
      P = premium,
      tbl = lt
    )
  },

  numeric(1)
)

loading_sensitivity$Variance <- vapply(
  loading_sensitivity$Premium,

  function(premium) {
    varL0x(
      x = x,
      i = i,
      P = premium,
      tbl = lt
    )
  },

  numeric(1)
)

loading_sensitivity$SD <- sqrt(
  pmax(0, loading_sensitivity$Variance)
)
```

### Expected Loss by Premium Loading

``` r

ggplot(
  loading_sensitivity,
  aes(
    x = Loading,
    y = Expected_Loss
  )
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Expected Loss and Premium Loading",
    subtitle = "Whole life insurance issued at age 40",
    x = "Premium Loading",
    y = "Expected Loss at Issue"
  )
```

![](premiums-loss_files/figure-html/unnamed-chunk-47-1.png)

The expected loss decreases linearly as the premium loading increases.

At a loading of zero, the expected loss is zero under the equivalence
principle.

### Variance by Premium Loading

``` r

ggplot(
  loading_sensitivity,
  aes(
    x = Loading,
    y = Variance
  )
) +
  geom_line(
    linewidth = 1,
    color = "#B2182B"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Loss Variance and Premium Loading",
    subtitle = "Whole life insurance issued at age 40",
    x = "Premium Loading",
    y = "Variance of Loss at Issue"
  )
```

![](premiums-loss_files/figure-html/unnamed-chunk-48-1.png)

The variance increases with premium loading under the assumptions of
this example.

Unlike the expected loss, the variance is a quadratic function of the
premium.

### Standard Deviation by Premium Loading

``` r

ggplot(
  loading_sensitivity,
  aes(
    x = Loading,
    y = SD
  )
) +
  geom_line(
    linewidth = 1,
    color = "#B2182B"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Standard Deviation and Premium Loading",
    x = "Premium Loading",
    y = "Standard Deviation of Loss"
  )
```

![](premiums-loss_files/figure-html/unnamed-chunk-49-1.png)

For whole life insurance with positive interest and nonnegative
premiums,

``` math
\operatorname{SD}(L_0)
=
\left(1+\frac{P}{d}\right)
\operatorname{SD}(Z).
```

The standard deviation therefore increases linearly with the premium.

## Distribution of the Loss Random Variable

Expected values and variances summarize important characteristics of a
loss distribution.

However, they do not describe the complete distribution.

Using the underlying life table, we can calculate the probability and
financial outcome associated with every possible curtate future
lifetime.

### Distribution of the Curtate Future Lifetime

For a life aged $`x`$,

``` math
\Pr(K_x=k)
=
\frac{d_{x+k}}{\ell_x}.
```

``` r

k <- 0:(omega - x - 1)

prob <- dx(
  lt, x = x + k
) / lx(
  lt, x = x
)

sum(prob)
#> [1] 1
```

Because the life table is closed, the probabilities sum to one.

### Present Values of Benefits and Premiums

For whole life insurance,

``` math
Z=v^{K_x+1},
```

and

``` math
Y=\frac{1-v^{K_x+1}}{d}.
```

For each possible value of $`K_x`$,

``` r

Z_whole <- v^(k + 1)

Y_whole <- (
  1 - v^(k + 1)
) / d
```

The corresponding loss values under the net and loaded premiums are

``` r

loss_net <- Z_whole -
  P_whole * Y_whole

loss_loaded <- Z_whole -
  P_loaded * Y_whole

loss_distribution <- data.frame(
  k = k,
  Probability = prob,
  Benefit_PV = Z_whole,
  Premium_Annuity = Y_whole,
  Net_Loss = loss_net,
  Loaded_Loss = loss_loaded
)

head(loss_distribution)
#>   k Probability Benefit_PV Premium_Annuity  Net_Loss Loaded_Loss
#> 1 0 0.001422197  0.9433962        1.000000 0.9353830   0.9345817
#> 2 1 0.001525254  0.8899964        1.943396 0.8744237   0.8728664
#> 3 2 0.001659229  0.8396193        2.833393 0.8169148   0.8146443
#> 4 3 0.001793204  0.7920937        3.673012 0.7626612   0.7597179
#> 5 4 0.001958097  0.7472582        4.465106 0.7114785   0.7079005
#> 6 5 0.002164212  0.7049605        5.212364 0.6631929   0.6590162
```

### Verifying the Loss Moments

The expected loss can be calculated directly from the probability
distribution.

``` r

mean_direct <- sum(
  loss_net * prob
)

variance_direct <- sum(
  (loss_net - mean_direct)^2 * prob
)

all.equal(
  mean_direct,
  mean_loss_whole
)
#> [1] TRUE

all.equal(
  variance_direct,
  var_loss_whole
)
#> [1] TRUE
```

We can also verify the results for the loaded premium.

``` r

mean_loaded_direct <- sum(
  loss_loaded * prob
)

variance_loaded_direct <- sum(
  (loss_loaded - mean_loaded_direct)^2 *
    prob
)

all.equal(
  mean_loaded_direct,
  mean_loss_loaded
)
#> [1] TRUE

all.equal(
  variance_loaded_direct,
  var_loss_loaded
)
#> [1] TRUE
```

These calculations provide an independent verification of the loss
moment functions.

### Visualizing Loss by Future Lifetime

``` r

loss_by_lifetime <- rbind(

  data.frame(
    k = k,
    Premium_Basis = "Net Premium",
    Loss = loss_net
  ),

  data.frame(
    k = k,
    Premium_Basis = "10% Loaded Premium",
    Loss = loss_loaded
  )
)
```

``` r

ggplot(
  loss_by_lifetime,
  aes(
    x = k,
    y = Loss,
    color = Premium_Basis
  )
) +
  geom_line(linewidth = 1) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  labs(
    title = "Loss by Curtate Future Lifetime",
    subtitle = "Whole life insurance issued at age 40",
    x = "Curtate Future Lifetime",
    y = "Present Value of Loss",
    color = "Premium Basis"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](premiums-loss_files/figure-html/unnamed-chunk-56-1.png)

An early death generally produces a positive loss because relatively few
premium payments have been received.

A longer future lifetime generally produces a negative loss because more
premiums have been received and the death benefit is more heavily
discounted.

For every possible future lifetime, the loss under the loaded premium is
smaller than the corresponding loss under the net premium.

### Visualizing the Loss Distribution

The loss random variable has a discrete distribution determined by the
possible curtate future lifetimes.

``` r

loss_distribution_long <- rbind(

  data.frame(
    Loss = loss_net,
    Probability = prob,
    Premium_Basis = "Net Premium"
  ),

  data.frame(
    Loss = loss_loaded,
    Probability = prob,
    Premium_Basis = "10% Loaded Premium"
  )
)
```

``` r

ggplot(
  loss_distribution_long,
  aes(
    x = Loss,
    y = Probability
  )
) +
  geom_segment(
    aes(
      xend = Loss,
      y = 0,
      yend = Probability
    ),
    color = "#2166AC",
    linewidth = 0.5
  ) +
  geom_point(
    color = "#2166AC",
    size = 1
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  facet_wrap(
    ~ Premium_Basis,
    ncol = 1
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Distribution of Loss at Issue",
    x = "Present Value of Loss",
    y = "Probability"
  )
```

![](premiums-loss_files/figure-html/unnamed-chunk-58-1.png)

The distribution illustrates how premium loading changes the financial
outcomes associated with possible future lifetimes.

## Probability of Financial Loss

An insurer may also be interested in the probability that the present
value of benefits exceeds the present value of premiums.

This probability is

``` math
\Pr(L_0>0).
```

Using the discrete loss distribution, it can be calculated by summing
the probabilities associated with positive loss values.

``` r

prob_loss_net <- sum(
  prob[loss_net > 0]
)

prob_loss_loaded <- sum(
  prob[loss_loaded > 0]
)

c(
  Net_Premium = prob_loss_net,
  Loaded_Premium = prob_loss_loaded
)
#>    Net_Premium Loaded_Premium 
#>      0.2859440      0.2643946
```

The equivalence principle does not imply that the probability of loss is
50%.

It balances the expected magnitudes of gains and losses, rather than
their respective probabilities.

### Expected Positive Loss

Another useful measure is the expected positive part of the loss random
variable.

``` math
\operatorname{E}[L_0^+]
=
\operatorname{E}[\max(L_0,0)].
```

This quantity measures the unconditional expected magnitude of positive
losses.

``` r

expected_positive_net <- sum(
  pmax(loss_net, 0) * prob
)

expected_positive_loaded <- sum(
  pmax(loss_loaded, 0) * prob
)

c(
  Net_Premium = expected_positive_net,
  Loaded_Premium = expected_positive_loaded
)
#>    Net_Premium Loaded_Premium 
#>     0.04615059     0.04329234
```

### Expected Gain

The expected magnitude of negative losses can be expressed as

``` math
\operatorname{E}[L_0^-]
=
\operatorname{E}[\max(-L_0,0)].
```

``` r

expected_gain_net <- sum(
  pmax(-loss_net, 0) * prob
)

expected_gain_loaded <- sum(
  pmax(-loss_loaded, 0) * prob
)

c(
  Net_Premium = expected_gain_net,
  Loaded_Premium = expected_gain_loaded
)
#>    Net_Premium Loaded_Premium 
#>     0.04615059     0.05569340
```

Since

``` math
L_0=L_0^+-L_0^-,
```

we have

``` math
\operatorname{E}[L_0]
=
\operatorname{E}[L_0^+]
-
\operatorname{E}[L_0^-].
```

Under the equivalence principle, the expected positive loss equals the
expected magnitude of gains.

``` r

all.equal(
  expected_positive_net,
  expected_gain_net
)
#> [1] TRUE
```

### Conditional Expected Loss

Conditional on a positive loss occurring, its expected magnitude is

``` math
\operatorname{E}[L_0\mid L_0>0]
=
\frac{
\operatorname{E}[L_0^+]
}{
\Pr(L_0>0)
},
```

provided the probability of positive loss is nonzero.

``` r

conditional_loss_net <- if (
  prob_loss_net > 0
) {
  expected_positive_net /
    prob_loss_net
} else {
  NA_real_
}

conditional_loss_loaded <- if (
  prob_loss_loaded > 0
) {
  expected_positive_loaded /
    prob_loss_loaded
} else {
  NA_real_
}
```

We can summarize the different loss measures.

``` r

loss_measures <- data.frame(
  Premium_Basis = c(
    "Net Premium",
    "10% Loaded Premium"
  ),

  Expected_Loss = c(
    mean_loss_whole,
    mean_loss_loaded
  ),

  SD = sqrt(
    pmax(
      0,
      c(
        var_loss_whole,
        var_loss_loaded
      )
    )
  ),

  Probability_of_Loss = c(
    prob_loss_net,
    prob_loss_loaded
  ),

  Expected_Positive_Loss = c(
    expected_positive_net,
    expected_positive_loaded
  ),

  Conditional_Expected_Loss = c(
    conditional_loss_net,
    conditional_loss_loaded
  )
)

knitr::kable(
  loss_measures,
  digits = 6
)
```

| Premium_Basis | Expected_Loss | SD | Probability_of_Loss | Expected_Positive_Loss | Conditional_Expected_Loss |
|:---|---:|---:|---:|---:|---:|
| Net Premium | 0.000000 | 0.143645 | 0.285944 | 0.046151 | 0.161397 |
| 10% Loaded Premium | -0.012401 | 0.145426 | 0.264395 | 0.043292 | 0.163741 |

These measures describe different aspects of financial risk.

The variance measures overall dispersion around the mean, whereas the
probability of loss and expected positive loss focus specifically on
unfavorable financial outcomes.

## Premium Loading and Downside Risk

The preceding calculations suggest that increasing the premium may
increase the variance of loss while reducing downside risk.

We investigate this relationship across the full range of premium
loading levels.

### Probability of Loss by Premium Loading

``` r

loading_sensitivity$Probability_of_Loss <-
  vapply(

    loading_sensitivity$Premium,

    function(premium) {

      loss <- Z_whole -
        premium * Y_whole

      sum(prob[loss > 0])
    },

    numeric(1)
  )
```

``` r

ggplot(
  loading_sensitivity,
  aes(
    x = Loading,
    y = Probability_of_Loss
  )
) +
  geom_step(
    linewidth = 1,
    color = "#2166AC"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Probability of Loss and Premium Loading",
    x = "Premium Loading",
    y = "Probability of Positive Loss"
  )
```

![](premiums-loss_files/figure-html/unnamed-chunk-66-1.png)

The probability of positive loss is a nonincreasing function of the
premium.

Because the loss distribution is discrete, the probability changes in
steps as the premium increases.

### Expected Positive Loss by Premium Loading

``` r

loading_sensitivity$Expected_Positive_Loss <-
  vapply(

    loading_sensitivity$Premium,

    function(premium) {

      loss <- Z_whole -
        premium * Y_whole

      sum(
        pmax(loss, 0) * prob
      )
    },

    numeric(1)
  )
```

``` r

ggplot(
  loading_sensitivity,
  aes(
    x = Loading,
    y = Expected_Positive_Loss
  )
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Expected Positive Loss and Premium Loading",
    x = "Premium Loading",
    y = "Expected Positive Loss"
  )
```

![](premiums-loss_files/figure-html/unnamed-chunk-68-1.png)

The expected positive loss also decreases or remains unchanged as the
premium increases.

### Comparing Variability and Downside Risk

To compare the different risk measures on a common scale, we express
each measure relative to its value under the net premium.

``` r

relative_risk <- rbind(

  data.frame(
    Loading = loading_levels,
    Measure = "Loss Variance",
    Relative_Value =
      loading_sensitivity$Variance /
      var_loss_whole
  ),

  data.frame(
    Loading = loading_levels,
    Measure = "Probability of Loss",
    Relative_Value =
      loading_sensitivity$Probability_of_Loss /
      prob_loss_net
  ),

  data.frame(
    Loading = loading_levels,
    Measure = "Expected Positive Loss",
    Relative_Value =
      loading_sensitivity$Expected_Positive_Loss /
      expected_positive_net
  )
)
```

``` r

ggplot(
  relative_risk,
  aes(
    x = Loading,
    y = Relative_Value,
    color = Measure
  )
) +
  geom_line(linewidth = 1) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_vline(
    xintercept = 0,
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
    title = "Premium Loading and Alternative Risk Measures",
    subtitle = "Relative to the equivalence premium",
    x = "Premium Loading",
    y = "Relative Risk Measure",
    color = "Measure"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](premiums-loss_files/figure-html/unnamed-chunk-70-1.png)

This comparison illustrates why variance alone may not provide a
complete description of insurance risk.

Increasing the premium can simultaneously:

- Reduce the expected loss.
- Increase the variance of loss.
- Reduce or leave unchanged the probability of positive loss.
- Reduce or leave unchanged the expected positive loss.

For two premiums $`P_2>P_1`$,

``` math
L_0(P_2)-L_0(P_1)
=
-(P_2-P_1)Y.
```

Since $`Y`$ is nonnegative,

``` math
L_0(P_2)\leq L_0(P_1)
```

for every possible realization of the future lifetime.

Thus, increasing the premium improves the insurer’s financial outcome
for every possible future lifetime under the assumed model.

The increase in variance reflects greater dispersion, not necessarily
greater exposure to unfavorable financial outcomes.

These conclusions assume that mortality, benefits, premium payment
arrangements, and policyholder behavior remain unchanged.

## Direct Verification Across Insurance Contracts

The direct probability approach can also be applied to other insurance
contracts.

This provides a common framework for verifying the loss moments derived
earlier.

### Insurance Benefit Present Values

For each possible future lifetime,

``` r

Z_term <- v^(k + 1) * (k < n)

Z_pure <- v^n * (k >= n)

Z_endowment <- Z_term + Z_pure

Z_deferred <- v^(k + 1) * (k >= n)
```

The temporary premium annuity present value is

``` r

Y_temporary <- (
  1 - v^pmin(k + 1, n)
) / d
```

### Loss Random Variables

``` r

loss_term <- Z_term -
  P_term * Y_temporary

loss_pure <- Z_pure -
  P_pure * Y_temporary

loss_endowment <- Z_endowment -
  P_endowment * Y_temporary

loss_deferred <- Z_deferred -
  P_deferred_life * Y_whole
```

### A General Loss Summary Function

We define a reusable function for summarizing a discrete loss random
variable.

``` r

summarize_loss <- function(loss, prob) {

  mean_loss <- sum(
    loss * prob
  )

  variance <- sum(
    (loss - mean_loss)^2 * prob
  )

  prob_loss <- sum(
    prob[loss > 0]
  )

  expected_positive <- sum(
    pmax(loss, 0) * prob
  )

  c(
    Expected_Loss = mean_loss,
    Variance = variance,
    SD = sqrt(max(0, variance)),
    Probability_of_Loss = prob_loss,
    Expected_Positive_Loss = expected_positive
  )
}
```

We apply the function to all five insurance contracts.

``` r

loss_list <- list(
  "Whole Life" = loss_net,
  "Term" = loss_term,
  "Pure Endowment" = loss_pure,
  "Endowment" = loss_endowment,
  "Deferred Whole Life" = loss_deferred
)

direct_loss_summary <- t(
  vapply(
    loss_list,
    summarize_loss,
    numeric(5),
    prob = prob
  )
)

knitr::kable(
  direct_loss_summary,
  digits = 6
)
```

|  | Expected_Loss | Variance | SD | Probability_of_Loss | Expected_Positive_Loss |
|:---|---:|---:|---:|---:|---:|
| Whole Life | 0 | 0.020634 | 0.143645 | 0.285944 | 0.046151 |
| Term | 0 | 0.019137 | 0.138336 | 0.075139 | 0.034263 |
| Pure Endowment | 0 | 0.004317 | 0.065703 | 0.924861 | 0.016565 |
| Endowment | 0 | 0.008939 | 0.094544 | 0.067503 | 0.017844 |
| Deferred Whole Life | 0 | 0.004227 | 0.065016 | 0.367555 | 0.024925 |

The variances can be compared with those computed using package
functions and actuarial identities.

``` r

all.equal(
  unname(direct_loss_summary[, "Variance"]),
  premium_comparison$Variance
)
#> [1] "Mean relative difference: 0.02043162"
```

The direct probability approach is particularly useful when dedicated
functions are not available for a particular insurance arrangement.

## Limited-Payment Whole Life Insurance

A whole life insurance contract may require premiums to be paid for a
limited number of years rather than throughout life.

Suppose premiums are payable annually in advance for at most $`h`$ years
while the insured is alive.

The annual net premium is

``` math
{}_hP_x=
\frac{A_x}
{\ddot{a}_{x:\overline{h}|}}.
```

The benefit remains a whole life insurance benefit, while the premium
payment stream is a temporary life annuity.

### Comparing Premium Payment Periods

Consider premium payment periods of 10, 20, and 30 years.

``` r

payment_periods <- c(
  10, 20, 30
)

limited_premiums <- vapply(

  payment_periods,

  function(h) {

    Ax_value / adotxn(
      x = x,
      n = h,
      i = i,
      tbl = lt
    )
  },

  numeric(1)
)

limited_payment_comparison <- data.frame(
  Payment_Period = c(
    "10 Years",
    "20 Years",
    "30 Years",
    "Throughout Life"
  ),

  Premium = c(
    limited_premiums,
    P_whole
  )
)

knitr::kable(
  limited_payment_comparison,
  digits = 6
)
```

| Payment_Period  |  Premium |
|:----------------|---------:|
| 10 Years        | 0.016010 |
| 20 Years        | 0.010395 |
| 30 Years        | 0.008807 |
| Throughout Life | 0.008013 |

Shorter premium payment periods generally require larger annual premiums
because the same insurance benefit must be financed through fewer
expected premium payments.

### Loss Variability Under Limited Payments

For a limited-payment contract, the premium annuity present value random
variable is

``` math
Y_h=
\frac{1-v^{\min(K_x+1,h)}}{d}.
```

The corresponding loss random variable is

``` math
L_0=Z-{}_hP_xY_h.
```

We can evaluate the loss distribution directly.

``` r

limited_loss_summary <- do.call(
  rbind,

  lapply(
    payment_periods,

    function(h) {

      premium <- Ax_value /
        adotxn(
          x = x,
          n = h,
          i = i,
          tbl = lt
        )

      Y_h <- (
        1 - v^pmin(k + 1, h)
      ) / d

      loss <- Z_whole -
        premium * Y_h

      measures <- summarize_loss(
        loss, prob
      )

      data.frame(
        Payment_Period = h,
        Premium = premium,
        Expected_Loss =
          measures[["Expected_Loss"]],
        Variance =
          measures[["Variance"]],
        Probability_of_Loss =
          measures[["Probability_of_Loss"]],
        Expected_Positive_Loss =
          measures[["Expected_Positive_Loss"]]
      )
    }
  )
)

knitr::kable(
  limited_loss_summary,
  digits = 6
)
```

| Payment_Period | Premium | Expected_Loss | Variance | Probability_of_Loss | Expected_Positive_Loss |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.016010 | 0 | 0.017105 | 0.285944 | 0.041066 |
| 20 | 0.010395 | 0 | 0.018421 | 0.285944 | 0.042122 |
| 30 | 0.008807 | 0 | 0.019500 | 0.285944 | 0.043629 |

Changing the premium payment period affects not only the annual premium
but also the distribution of financial outcomes.

The package also provides dedicated limited-payment premium functions,
including
[`tPx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md),
[`tPxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md),
and
[`tPxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md).

## Fractional Premium Payments

Insurance premiums may be payable more frequently than once per year.

Suppose a whole life insurance benefit remains payable at the end of the
year of death, but premiums are payable $`m`$ times per year while the
insured is alive.

If $`P^{(m)}`$ denotes the annualized premium, each individual premium
payment is $`P^{(m)}/m`$.

Under the equivalence principle,

``` math
P^{(m)}
=
\frac{A_x}
{\ddot{a}_x^{(m)}}.
```

Using the uniform distribution of deaths assumption, we can compute the
fractional premium annuity values and corresponding annualized premiums.

``` r

payment_frequencies <- c(
  1, 2, 4, 12
)

fractional_premiums <- vapply(

  payment_frequencies,

  function(m) {

    premium_annuity <- if (m == 1) {

      adotx_value

    } else {

      adotx_m_udd(
        x = x,
        i = i,
        m = m,
        tbl = lt
      )
    }

    Ax_value / premium_annuity
  },

  numeric(1)
)

fractional_premium_comparison <- data.frame(
  Payments_Per_Year =
    payment_frequencies,

  Annualized_Premium =
    fractional_premiums,

  Premium_Per_Payment =
    fractional_premiums /
    payment_frequencies
)

knitr::kable(
  fractional_premium_comparison,
  digits = 6
)
```

| Payments_Per_Year | Annualized_Premium | Premium_Per_Payment |
|------------------:|-------------------:|--------------------:|
|                 1 |           0.008013 |            0.008013 |
|                 2 |           0.008147 |            0.004073 |
|                 4 |           0.008215 |            0.002054 |
|                12 |           0.008261 |            0.000688 |

The annualized premium and the amount of each individual premium payment
are different quantities.

When the death benefit timing is held fixed, more frequent premium
payments generally require a larger annualized premium than annual
premiums paid entirely at the beginning of each year.

This reflects differences in the timing and survival contingency of
premium payments.

## Interest Rate Sensitivity of Net Premiums

Interest rates affect both the actuarial present value of benefits and
the actuarial present value of premium payments.

Consequently, changes in interest rates influence the net premium.

``` r

interest_rates <- seq(
  0.01, 0.10, by = 0.005
)

premium_interest <- data.frame(
  i = interest_rates,

  Whole_Life = vapply(
    interest_rates,
    function(rate) {
      Px(
        x = x,
        i = rate,
        tbl = lt
      )
    },
    numeric(1)
  ),

  Term = vapply(
    interest_rates,
    function(rate) {
      Pxn1(
        x = x,
        n = n,
        i = rate,
        tbl = lt
      )
    },
    numeric(1)
  ),

  Endowment = vapply(
    interest_rates,
    function(rate) {
      Pxn(
        x = x,
        n = n,
        i = rate,
        tbl = lt
      )
    },
    numeric(1)
  )
)
```

``` r

premium_interest_long <- rbind(

  data.frame(
    i = interest_rates,
    Contract = "Whole Life",
    Premium = premium_interest$Whole_Life
  ),

  data.frame(
    i = interest_rates,
    Contract = "Term",
    Premium = premium_interest$Term
  ),

  data.frame(
    i = interest_rates,
    Contract = "Endowment",
    Premium = premium_interest$Endowment
  )
)
```

``` r

ggplot(
  premium_interest_long,
  aes(
    x = i,
    y = Premium,
    color = Contract
  )
) +
  geom_line(linewidth = 1) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Interest Rate Sensitivity of Net Premiums",
    subtitle = "Issue age 40; 20-year temporary contracts",
    x = "Annual Effective Interest Rate",
    y = "Annual Net Premium",
    color = "Contract"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](premiums-loss_files/figure-html/unnamed-chunk-82-1.png)

The sensitivity of premiums to interest rates depends on the relative
timing of benefit and premium payments.

More comprehensive analyses of interest and mortality assumptions are
developed in the article on Actuarial Risk and Sensitivity Analysis.

## Practical Application

The preceding examples use unit insurance benefits.

For an insurance benefit of amount $`B`$, the corresponding annual
premium is

``` math
P_B=BP.
```

The loss random variable also scales linearly.

``` math
L_{0,B}=BL_0.
```

Consequently,

``` math
\operatorname{E}[L_{0,B}]
=
B\operatorname{E}[L_0],
```

and

``` math
\operatorname{Var}(L_{0,B})
=
B^2\operatorname{Var}(L_0).
```

The standard deviation scales linearly with the benefit amount.

Consider a whole life insurance with a death benefit of 100,000.

``` r

benefit <- 100000

practical_comparison <- data.frame(
  Premium_Basis = c(
    "Net Premium",
    "10% Loaded Premium"
  ),

  Annual_Premium = benefit * c(
    P_whole,
    P_loaded
  ),

  Expected_Loss = benefit * c(
    mean_loss_whole,
    mean_loss_loaded
  ),

  SD = benefit * sqrt(
    pmax(
      0,
      c(
        var_loss_whole,
        var_loss_loaded
      )
    )
  ),

  Probability_of_Loss = c(
    prob_loss_net,
    prob_loss_loaded
  ),

  Expected_Positive_Loss = benefit * c(
    expected_positive_net,
    expected_positive_loaded
  )
)

knitr::kable(
  practical_comparison,
  digits = 2
)
```

| Premium_Basis | Annual_Premium | Expected_Loss | SD | Probability_of_Loss | Expected_Positive_Loss |
|:---|---:|---:|---:|---:|---:|
| Net Premium | 801.32 | 0.00 | 14364.48 | 0.29 | 4615.06 |
| 10% Loaded Premium | 881.45 | -1240.11 | 14542.62 | 0.26 | 4329.23 |

The probability of positive loss is unchanged when both the insurance
benefit and premium are multiplied by the same positive constant.

However, the magnitude and variability of the financial outcomes
increase proportionally when measured in monetary units.

These calculations describe discounted financial outcomes over the
lifetime of the contract.

They do not represent a one-year solvency assessment or a complete
measure of insurance profitability.

## Summary

This article demonstrates how `mqriskR` can be used to calculate
insurance premiums and analyze the associated loss random variables.

The examples illustrate:

- Net premium calculations using the equivalence principle.
- Expected losses and loss variances for major insurance contracts.
- Derivation of loss moments using insurance-annuity relationships.
- Comparisons across issue ages.
- The effects of premium loading.
- Direct calculation of loss distributions from life table data.
- Probability and expected magnitude of positive losses.
- Limited and fractional premium payment arrangements.
- Interest rate sensitivity.
- Scaling actuarial quantities to actual insurance benefit amounts.

An important conclusion is that the expected loss, variance, and
downside risk measures describe different characteristics of the loss
distribution.

A comprehensive understanding of insurance risk requires consideration
of these different perspectives.

The next article on Policy Reserves and Future Loss extends these
concepts from the time of issue to subsequent policy durations.

Additional tutorials and function documentation are available on the
[package website](https://aokine.github.io/mqriskR/).

## Related Functions

### Net Premium Functions

| Contract | Function |
|:---|:---|
| Whole Life Insurance | [`Px()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |
| Term Insurance | [`Pxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |
| Pure Endowment | [`PnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |
| Endowment Insurance | [`Pxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |
| Deferred Whole Life Insurance | [`PnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |

### Loss Random Variable Functions

| Contract | Expected Loss | Variance |
|:---|:---|:---|
| Whole Life | [`EL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | [`varL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |
| Term | [`EL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | [`varL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |
| Endowment | [`EL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | [`varL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |

### Additional Premium Functions

| Function | Description |
|:---|:---|
| [`tPx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Limited-payment whole life premium |
| [`tPxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Limited-payment endowment premium |
| [`tPxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Limited-payment term insurance premium |
| [`Px_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Fractional whole life premium |
| [`Pxn_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Fractional endowment premium |
| [`Pxn1_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Fractional term insurance premium |

For detailed information about premium payment conventions, function
arguments, and additional valuation methods, consult the [function
reference](https://aokine.github.io/mqriskR/reference/index.html).
