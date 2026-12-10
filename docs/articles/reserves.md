# Policy Reserves and Future Loss

## Introduction

Insurance premiums are determined at policy issue using assumptions
about future benefits, premium payments, mortality, and interest.

As time progresses, the insurer’s remaining financial obligations change
because some benefits and premiums have already been paid, while others
remain payable in the future.

Policy reserves provide a framework for evaluating these remaining
financial obligations.

Under the prospective approach, a policy reserve is calculated as the
expected present value of future benefits less the expected present
value of future premiums, conditional on the policy remaining in force.

The `mqriskR` package provides functions for calculating policy reserves
and evaluating the expected value and variance of future loss random
variables.

This article demonstrates how to:

- Calculate prospective net premium reserves.
- Evaluate expected future losses and their variances.
- Compare reserves across policy durations and issue ages.
- Verify reserve recursion relationships.
- Calculate retrospective reserves.
- Derive future loss moments for different insurance contracts.
- Examine the effects of premium loading.
- Construct conditional future loss distributions.
- Investigate reserve sensitivity to interest rates.
- Extend individual policy calculations to insurance portfolios.

The examples build on the concepts introduced in [Life Insurance and
Annuity
Valuation](https://aokine.github.io/mqriskR/articles/insurance-annuities.md)
and [Premiums and Loss Random
Variables](https://aokine.github.io/mqriskR/articles/premiums-loss.md).

The focus of this article is on net premium reserves and benefit-premium
loss models. Expenses and gross premium reserves are considered
separately.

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
6%, an issue age of 40, a policy duration of 10 years, and a term or
deferral period of 20 years.

``` r

i <- 0.06

v <- 1 / (1 + i)

d <- i / (1 + i)

x <- 40

t <- 10

n <- 20

omega <- max(lt_data_closed$x)
```

We also define the valid issue ages.

``` r

x_vals <- lt_data$x[lt_data$lx > 0]
```

All calculations initially assume a unit insurance benefit, annual
premiums payable in advance, no expenses, and no policy lapses.

## The Prospective Reserve

Let $`L_t`$ denote the future loss random variable at policy duration
$`t`$, conditional on the insured being alive and the policy remaining
in force.

Let $`Z_t`$ denote the present value of future benefits at time $`t`$,
and let $`Y_t`$ denote the present value of future unit premium
payments.

For a fixed annual premium $`P`$,

``` math
L_t=Z_t-PY_t.
```

The expected future loss is

``` math
\operatorname{E}[L_t]
=
\operatorname{E}[Z_t]
-
P\operatorname{E}[Y_t].
```

When $`P`$ is the original net premium and the valuation assumptions are
consistent with the premium basis, the prospective net premium reserve
is

``` math
{}_tV
=
\operatorname{E}[L_t].
```

The variance of future loss is

``` math
\begin{aligned}
\operatorname{Var}(L_t)
={}&
\operatorname{Var}(Z_t)
+
P^2\operatorname{Var}(Y_t)\\
&-
2P\operatorname{Cov}(Z_t,Y_t).
\end{aligned}
```

The reserve measures the expected value of the remaining financial
obligation, whereas the variance measures the uncertainty associated
with that obligation.

### Valuation Timing

For the annual premium contracts considered in this article, reserves
are evaluated immediately before the premium due at time $`t`$, provided
the policy remains in force.

The premium due at time $`t`$ is therefore included among future premium
payments.

At policy issue, the reserve immediately before the first premium is
zero under the equivalence principle.

Immediately after receiving the first premium, but before any other cash
flows, the reserve increases by the amount of that premium.

Valuation timing must be specified consistently when comparing reserves
and future loss random variables.

### Original Premium versus Attained-Age Premium

An important distinction in reserve calculations is that the original
contractual premium is retained.

Although mortality calculations at duration $`t`$ are based on attained
age $`x+t`$, the premium is not recalculated as if a new policy were
issued at that age.

Recalculating the premium using the attained age would generally produce
a different insurance contract and would not measure the remaining
obligation under the original contract.

## Whole Life Insurance

Consider a whole life insurance paying 1 at the end of the year of
death, with annual premiums payable in advance while the insured is
alive.

### Calculating the Original Net Premium

The original annual net premium is

``` math
P_x=
\frac{A_x}{\ddot{a}_x}.
```

``` r

P_whole <- Px(
  x = x,
  i = i,
  tbl = lt
)

P_whole
#> [1] 0.008013182
```

This premium remains fixed throughout the life of the contract.

### Calculating the Prospective Reserve

At duration $`t`$, the insured has attained age $`x+t`$.

The prospective net premium reserve is

``` math
{}_tV_x
=
A_{x+t}
-
P_x\ddot{a}_{x+t}.
```

We first compute the reserve directly from the actuarial present values.

``` r

Ax_future <- Ax(
  x = x + t,
  i = i,
  tbl = lt
)

adotx_future <- adotx(
  x = x + t,
  i = i,
  tbl = lt
)

reserve_manual <-
  Ax_future -
  P_whole * adotx_future

reserve_manual
#> [1] 0.08569546
```

The [`tVx()`](https://aokine.github.io/mqriskR/reference/tVx.md)
function computes the prospective net premium reserve directly.

``` r

reserve_whole <- tVx(
  x = x,
  t = t,
  i = i,
  tbl = lt
)

reserve_whole
#> [1] 0.08569546
```

We can verify the equivalence of the two approaches.

``` r

all.equal(
  reserve_whole,
  reserve_manual
)
#> [1] TRUE
```

### Expected Future Loss

The future loss random variable at duration $`t`$ is

``` math
L_t
=
Z_{x+t}
-
P_xY_{x+t}.
```

The expected future loss can be computed using
[`ELtx()`](https://aokine.github.io/mqriskR/reference/ELtx.md).

``` r

mean_future_loss <- ELtx(
  x = x,
  t = t,
  i = i,
  P = P_whole,
  tbl = lt
)

mean_future_loss
#> [1] 0.08569546
```

The expected future loss equals the prospective net premium reserve.

``` r

all.equal(
  reserve_whole,
  mean_future_loss
)
#> [1] TRUE
```

This relationship provides a probabilistic interpretation of the
prospective reserve.

### Variance of Future Loss

The whole life insurance and annuity-due random variables satisfy

``` math
Y_{x+t}
=
\frac{1-Z_{x+t}}{d}.
```

Consequently,

``` math
L_t
=
\left(1+\frac{P_x}{d}\right)
Z_{x+t}
-
\frac{P_x}{d}.
```

It follows that

``` math
\operatorname{Var}(L_t)
=
\left(1+\frac{P_x}{d}\right)^2
\operatorname{Var}(Z_{x+t}).
```

The [`varLtx()`](https://aokine.github.io/mqriskR/reference/varLtx.md)
function computes this variance directly.

``` r

var_future_loss <- varLtx(
  x = x,
  t = t,
  i = i,
  P = P_whole,
  tbl = lt
)

var_future_loss
#> [1] 0.03448302
```

We can verify the result using the insurance variance at the attained
age.

``` r

all.equal(
  var_future_loss,

  (1 + P_whole / d)^2 *
    var_Ax(
      x = x + t,
      i = i,
      tbl = lt
    )
)
#> [1] TRUE
```

The standard deviation of future loss is

``` r

sd_future_loss <- sqrt(
  max(0, var_future_loss)
)

sd_future_loss
#> [1] 0.1856961
```

The reserve and standard deviation describe different characteristics of
the remaining financial obligation.

``` r

c(
  Original_Premium = P_whole,
  Reserve = reserve_whole,
  Expected_Future_Loss = mean_future_loss,
  Variance = var_future_loss,
  SD = sd_future_loss
)
#>     Original_Premium              Reserve Expected_Future_Loss 
#>          0.008013182          0.085695458          0.085695458 
#>             Variance                   SD 
#>          0.034483025          0.185696055
```

### An Alternative Reserve Identity

Using

``` math
A_{x+t}+d\ddot{a}_{x+t}=1,
```

the prospective reserve can also be expressed as

``` math
{}_tV_x
=
1-(d+P_x)\ddot{a}_{x+t}.
```

Under the equivalence principle,

``` math
d+P_x
=
\frac{1}{\ddot{a}_x}.
```

Therefore,

``` math
{}_tV_x
=
1-
\frac{\ddot{a}_{x+t}}
{\ddot{a}_x}.
```

``` r

all.equal(
  reserve_whole,

  1 -
    adotx(
      x = x + t,
      i = i,
      tbl = lt
    ) /
    adotx(
      x = x,
      i = i,
      tbl = lt
    )
)
#> [1] TRUE
```

This identity expresses the reserve in terms of the relationship between
the original and remaining premium annuity values.

## Reserve Development Over Policy Duration

We now investigate how the reserve and future loss variance change over
the lifetime of a whole life insurance contract.

The issue age remains fixed at 40, while policy duration varies.

We restrict the calculations to durations at which the insured can still
be alive.

``` r

durations <- 0:(omega - x - 1)
```

For each duration, the original premium remains unchanged.

``` r

reserve_development <- data.frame(
  t = durations,
  Attained_Age = x + durations,

  Reserve = vapply(
    durations,
    function(tt) {

      Ax(
        x = x + tt,
        i = i,
        tbl = lt
      ) -
        P_whole * adotx(
          x = x + tt,
          i = i,
          tbl = lt
        )
    },
    numeric(1)
  ),

  Variance = vapply(
    durations,
    function(tt) {

      (1 + P_whole / d)^2 *
        var_Ax(
          x = x + tt,
          i = i,
          tbl = lt
        )
    },
    numeric(1)
  )
)

reserve_development$SD <- sqrt(
  pmax(0, reserve_development$Variance)
)

head(reserve_development)
#>   t Attained_Age      Reserve   Variance        SD
#> 1 0           40 1.387779e-17 0.02063383 0.1436448
#> 2 1           41 7.081848e-03 0.02181507 0.1476993
#> 3 2           42 1.449545e-02 0.02306544 0.1518731
#> 4 3           43 2.223201e-02 0.02436857 0.1561044
#> 5 4           44 3.031301e-02 0.02573600 0.1604244
#> 6 5           45 3.873138e-02 0.02715306 0.1647819
```

The reserve at issue is zero, apart from possible numerical rounding.

``` r

all.equal(
  reserve_development$Reserve[1],
  0
)
#> [1] TRUE
```

### Reserve by Policy Duration

``` r

ggplot(
  reserve_development,
  aes(x = t, y = Reserve)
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
  labs(
    title = "Whole Life Insurance Reserve Development",
    subtitle = "Issue age 40; interest rate = 6%",
    x = "Policy Duration (Years)",
    y = "Prospective Net Premium Reserve"
  )
```

![](reserves_files/figure-html/unnamed-chunk-18-1.png)

The reserve generally increases as the insured ages because the expected
time until benefit payment decreases and fewer future premiums are
expected to be received.

However, the precise development of reserves depends on the underlying
mortality pattern and valuation assumptions.

### Future Loss Variance by Policy Duration

``` r

ggplot(
  reserve_development,
  aes(x = t, y = Variance)
) +
  geom_line(
    linewidth = 1,
    color = "#B2182B"
  ) +
  labs(
    title = "Variance of Future Loss by Policy Duration",
    subtitle = "Whole life insurance issued at age 40",
    x = "Policy Duration (Years)",
    y = "Variance of Future Loss"
  )
```

![](reserves_files/figure-html/unnamed-chunk-19-1.png)

The variance of future loss does not necessarily increase or decrease
monotonically with policy duration.

As the insured approaches the limiting age, the remaining benefit and
premium payment timing becomes increasingly certain.

At the final age with positive survivors, death occurs within one year
with probability one under the closed life table.

The future loss is then deterministic, and its theoretical variance is
zero.

### Reserve and Standard Deviation

The reserve and standard deviation are expressed in the same units,
allowing them to be compared directly.

``` r

reserve_risk_long <- rbind(

  data.frame(
    t = durations,
    Measure = "Reserve",
    Value = reserve_development$Reserve
  ),

  data.frame(
    t = durations,
    Measure = "Standard Deviation",
    Value = reserve_development$SD
  )
)

ggplot(
  reserve_risk_long,
  aes(
    x = t,
    y = Value,
    color = Measure
  )
) +
  geom_line(linewidth = 1) +
  labs(
    title = "Expected Future Loss and Its Variability",
    subtitle = "Whole life insurance issued at age 40",
    x = "Policy Duration (Years)",
    y = "Present Value per Unit Benefit",
    color = "Measure"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](reserves_files/figure-html/unnamed-chunk-20-1.png)

A larger reserve does not necessarily imply greater uncertainty.

The reserve measures the expected remaining obligation, whereas the
standard deviation measures the variability of that obligation.

### Identifying the Duration of Maximum Uncertainty

We can identify the policy duration at which the future loss variance is
largest.

``` r

max_variance_row <- which.max(
  reserve_development$Variance
)

reserve_development[
  max_variance_row,
  c(
    "t",
    "Attained_Age",
    "Reserve",
    "Variance",
    "SD"
  )
]
#>     t Attained_Age   Reserve   Variance        SD
#> 31 30           70 0.3605749 0.05276998 0.2297172
```

This duration need not coincide with the duration at which the reserve
is largest.

The calculation illustrates how reserve adequacy and uncertainty can be
investigated as separate characteristics of an insurance obligation.

## Comparing Reserves Across Issue Ages

The preceding examples hold the issue age fixed and vary the policy
duration.

An alternative analysis holds the policy duration fixed and compares
policies issued at different ages.

These are distinct comparisons because the original premium depends on
the issue age.

We consider reserves at duration 10 for a range of issue ages.

``` r

t <- 10

x_res <- x_vals[
  x_vals + t < omega
]
```

The original premiums are calculated separately for each issue age.

``` r

premium_age <- Px(
  x = x_res,
  i = i,
  tbl = lt
)
```

We then compute the reserves and future loss moments.

``` r

reserve_age <- data.frame(
  x = x_res,

  Attained_Age = x_res + t,

  Premium = premium_age,

  Reserve = tVx(
    x = x_res,
    t = t,
    i = i,
    tbl = lt
  ),

  Expected_Future_Loss = ELtx(
    x = x_res,
    t = t,
    i = i,
    P = premium_age,
    tbl = lt
  ),

  Variance = varLtx(
    x = x_res,
    t = t,
    i = i,
    P = premium_age,
    tbl = lt
  )
)

reserve_age$SD <- sqrt(
  pmax(0, reserve_age$Variance)
)

head(reserve_age)
#>   x Attained_Age     Premium     Reserve Expected_Future_Loss    Variance
#> 1 0           10 0.001466173 0.002782031          0.002782031 0.003348461
#> 2 1           11 0.001074995 0.011059113          0.011059113 0.003564060
#> 3 2           12 0.001101783 0.012253882          0.012253882 0.003860927
#> 4 3           13 0.001144772 0.013242958          0.013242958 0.004168147
#> 5 4           14 0.001196255 0.014163671          0.014163671 0.004486240
#> 6 5           15 0.001255031 0.015002173          0.015002173 0.004777583
#>           SD
#> 1 0.05786589
#> 2 0.05969975
#> 3 0.06213636
#> 4 0.06456119
#> 5 0.06697940
#> 6 0.06912006
```

The reserve and expected future loss should agree across all valid issue
ages.

``` r

all.equal(
  reserve_age$Reserve,
  reserve_age$Expected_Future_Loss
)
#> [1] TRUE
```

### Reserve by Issue Age

``` r

ggplot(
  reserve_age,
  aes(x = x, y = Reserve)
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  labs(
    title = "Whole Life Insurance Reserves by Issue Age",
    subtitle = "Policy duration = 10 years",
    x = "Issue Age",
    y = "Prospective Net Premium Reserve"
  )
```

![](reserves_files/figure-html/unnamed-chunk-26-1.png)

### Future Loss Variance by Issue Age

``` r

ggplot(
  reserve_age,
  aes(x = x, y = Variance)
) +
  geom_line(
    linewidth = 1,
    color = "#B2182B"
  ) +
  labs(
    title = "Future Loss Variance by Issue Age",
    subtitle = "Policy duration = 10 years",
    x = "Issue Age",
    y = "Variance of Future Loss"
  )
```

![](reserves_files/figure-html/unnamed-chunk-27-1.png)

These graphs compare different insurance contracts evaluated at the same
policy duration.

Unlike the reserve development analysis, both the original premium and
attained age change across observations.

### Comparing Selected Issue Ages

``` r

selected_ages <- c(
  20, 40, 60, 80
)

knitr::kable(
  reserve_age[
    reserve_age$x %in% selected_ages,
  ],
  digits = 6
)
```

|     |   x | Attained_Age |  Premium |  Reserve | Expected_Future_Loss | Variance |       SD |
|:----|----:|-------------:|---------:|---------:|---------------------:|---------:|---------:|
| 21  |  20 |           30 | 0.002749 | 0.030810 |             0.030810 | 0.010073 | 0.100365 |
| 41  |  40 |           50 | 0.008013 | 0.085695 |             0.085695 | 0.034483 | 0.185696 |
| 61  |  60 |           70 | 0.024721 | 0.195243 |             0.195243 | 0.083587 | 0.289114 |
| 81  |  80 |           90 | 0.085267 | 0.380483 |             0.380483 | 0.130303 | 0.360975 |

The results illustrate how issue age influences the premium, reserve,
and uncertainty associated with the remaining insurance obligation.

## Term Insurance

Consider an $`n`$-year term insurance paying 1 at the end of the year of
death, provided death occurs within the term.

Annual premiums are payable in advance while the insured is alive, for
at most $`n`$ years.

### Original Net Premium

``` r

P_term <- Pxn1(
  x = x,
  n = n,
  i = i,
  tbl = lt
)

P_term
#> [1] 0.003047065
```

### Prospective Reserve

For $`0\leq t<n`$, the remaining coverage period is $`n-t`$ years.

The prospective reserve is

``` math
{}_tV_{x:\overline{n}|}^{1}
=
A_{x+t:\overline{n-t}|}^{1}
-
P_{x:\overline{n}|}^{1}
\ddot{a}_{x+t:\overline{n-t}|}.
```

``` r

reserve_term_manual <- Axn1(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
) -
  P_term * adotxn(
    x = x + t,
    n = n - t,
    i = i,
    tbl = lt
  )

reserve_term_manual
#> [1] 0.0152829
```

The dedicated reserve function is
[`tVxn1()`](https://aokine.github.io/mqriskR/reference/tVxn1.md).

``` r

reserve_term <- tVxn1(
  x = x,
  n = n,
  t = t,
  i = i,
  tbl = lt
)

all.equal(
  reserve_term,
  reserve_term_manual
)
#> [1] TRUE
```

### Expected Future Loss and Variance

Although a dedicated conditional future loss function for term insurance
is not currently provided, we can use the corresponding loss-at-issue
functions.

The remaining contract is equivalent to an $`(n-t)`$-year term insurance
issued at age $`x+t`$, but with the original contractual premium.

``` r

mean_future_term <- EL0xn1(
  x = x + t,
  n = n - t,
  i = i,
  P = P_term,
  tbl = lt
)

var_future_term <- varL0xn1(
  x = x + t,
  n = n - t,
  i = i,
  P = P_term,
  tbl = lt
)

c(
  Reserve = reserve_term,
  Expected_Future_Loss = mean_future_term,
  Variance = var_future_term,
  SD = sqrt(max(0, var_future_term))
)
#>              Reserve Expected_Future_Loss             Variance 
#>           0.01528290           0.01528290           0.02949328 
#>                   SD 
#>           0.17173607
```

``` r

all.equal(
  reserve_term,
  mean_future_term
)
#> [1] TRUE
```

This illustrates how existing loss moment functions can be used to
evaluate future losses at subsequent policy durations.

### Reserve Development

At the end of the coverage period, no further benefits or premiums
remain payable for a surviving policyholder.

The reserve at expiration is therefore zero.

``` r

term_durations <- 0:n

term_development <- data.frame(
  t = term_durations,

  Reserve = vapply(
    term_durations,
    function(tt) {

      if (tt == n) {
        return(0)
      }

      Axn1(
        x = x + tt,
        n = n - tt,
        i = i,
        tbl = lt
      ) -
        P_term * adotxn(
          x = x + tt,
          n = n - tt,
          i = i,
          tbl = lt
        )
    },
    numeric(1)
  ),

  Variance = vapply(
    term_durations,
    function(tt) {

      if (tt == n) {
        return(0)
      }

      varL0xn1(
        x = x + tt,
        n = n - tt,
        i = i,
        P = P_term,
        tbl = lt
      )
    },
    numeric(1)
  )
)
```

``` r

ggplot(
  term_development,
  aes(x = t, y = Reserve)
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  geom_point(
    size = 1.5,
    color = "#2166AC"
  ) +
  labs(
    title = "Term Insurance Reserve Development",
    subtitle = "20-year term insurance issued at age 40",
    x = "Policy Duration (Years)",
    y = "Prospective Net Premium Reserve"
  )
```

![](reserves_files/figure-html/unnamed-chunk-35-1.png)

Term insurance reserves often increase during the earlier policy years
and subsequently decline as the remaining coverage period becomes
shorter.

The reserve ultimately reaches zero when the contract expires.

## Endowment Insurance

An $`n`$-year endowment insurance pays 1 at the end of the year of death
if death occurs within the term, or 1 at maturity if the insured
survives.

### Original Net Premium

``` r

P_endowment <- Pxn(
  x = x,
  n = n,
  i = i,
  tbl = lt
)

P_endowment
#> [1] 0.02721975
```

### Prospective Reserve

For $`0\leq t<n`$,

``` math
{}_tV_{x:\overline{n}|}
=
A_{x+t:\overline{n-t}|}
-
P_{x:\overline{n}|}
\ddot{a}_{x+t:\overline{n-t}|}.
```

``` r

reserve_endowment_manual <- Axn(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
) -
  P_endowment * adotxn(
    x = x + t,
    n = n - t,
    i = i,
    tbl = lt
  )

reserve_endowment <- tVxn(
  x = x,
  n = n,
  t = t,
  i = i,
  tbl = lt
)

all.equal(
  reserve_endowment,
  reserve_endowment_manual
)
#> [1] TRUE
```

### Expected Future Loss and Variance

As with term insurance, the remaining contract can be evaluated using
the loss-at-issue functions at the attained age, with the remaining term
and original premium.

``` r

mean_future_endowment <- EL0xn(
  x = x + t,
  n = n - t,
  i = i,
  P = P_endowment,
  tbl = lt
)

var_future_endowment <- varL0xn(
  x = x + t,
  n = n - t,
  i = i,
  P = P_endowment,
  tbl = lt
)

c(
  Reserve = reserve_endowment,
  Expected_Future_Loss = mean_future_endowment,
  Variance = var_future_endowment,
  SD = sqrt(max(0, var_future_endowment))
)
#>              Reserve Expected_Future_Loss             Variance 
#>           0.35801757           0.35801757           0.00416617 
#>                   SD 
#>           0.06454587
```

``` r

all.equal(
  reserve_endowment,
  mean_future_endowment
)
#> [1] TRUE
```

### Reserve Development

At maturity, immediately before the maturity benefit is paid, the
reserve for a surviving policyholder is equal to the unit maturity
benefit.

Immediately after payment, the contract terminates and the reserve
becomes zero.

For the following calculations, the reserve at duration $`n`$ is
measured immediately before the maturity payment.

``` r

endowment_development <- data.frame(
  t = 0:n,

  Reserve = vapply(
    0:n,
    function(tt) {

      if (tt == n) {
        return(1)
      }

      Axn(
        x = x + tt,
        n = n - tt,
        i = i,
        tbl = lt
      ) -
        P_endowment * adotxn(
          x = x + tt,
          n = n - tt,
          i = i,
          tbl = lt
        )
    },
    numeric(1)
  ),

  Variance = vapply(
    0:n,
    function(tt) {

      if (tt == n) {
        return(0)
      }

      varL0xn(
        x = x + tt,
        n = n - tt,
        i = i,
        P = P_endowment,
        tbl = lt
      )
    },
    numeric(1)
  )
)
```

``` r

ggplot(
  endowment_development,
  aes(x = t, y = Reserve)
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  labs(
    title = "Endowment Insurance Reserve Development",
    subtitle = "20-year endowment insurance issued at age 40",
    x = "Policy Duration (Years)",
    y = "Prospective Net Premium Reserve"
  )
```

![](reserves_files/figure-html/unnamed-chunk-41-1.png)

Unlike term insurance, endowment insurance provides a benefit at
maturity for a surviving policyholder.

The reserve therefore approaches the maturity benefit as the contract
approaches maturity.

## Pure Endowment

An $`n`$-year pure endowment pays 1 at the end of $`n`$ years, provided
the insured survives to that time.

We assume annual premiums are payable in advance while the insured is
alive, for at most $`n`$ years.

### Original Net Premium

``` r

P_pure <- PnEx(
  x = x,
  n = n,
  i = i,
  tbl = lt
)

P_pure
#> [1] 0.02417268
```

### Prospective Reserve

For $`0\leq t<n`$,

``` math
{}_tV_{\mathrm{PE}}
=
{}_{n-t}E_{x+t}
-
P_{\mathrm{PE}}
\ddot{a}_{x+t:\overline{n-t}|}.
```

``` r

pure_future <- nEx(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
)

temporary_due_future <- adotxn(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
)

reserve_pure_manual <-
  pure_future -
  P_pure * temporary_due_future

reserve_pure_manual
#> [1] 0.3427347
```

The corresponding package reserve function is
[`tVnEx()`](https://aokine.github.io/mqriskR/reference/tVnEx.md).

``` r

reserve_pure <- tVnEx(
  x = x,
  n = n,
  t = t,
  i = i,
  tbl = lt
)

all.equal(
  reserve_pure,
  reserve_pure_manual
)
#> [1] TRUE
```

### Expected Future Loss and Variance

Let $`Z_P`$ denote the remaining pure endowment present value random
variable and $`Y_T`$ the remaining temporary premium annuity.

The future loss random variable is

``` math
L_t=Z_P-P_{\mathrm{PE}}Y_T.
```

Its expected value is

``` math
\operatorname{E}[L_t]
=
{}_{n-t}E_{x+t}
-
P_{\mathrm{PE}}
\ddot{a}_{x+t:\overline{n-t}|}.
```

Its variance is

``` math
\begin{aligned}
\operatorname{Var}(L_t)
={}&
\operatorname{Var}(Z_P)
+
P_{\mathrm{PE}}^2
\operatorname{Var}(Y_T)\\
&-
2P_{\mathrm{PE}}
\operatorname{Cov}(Z_P,Y_T).
\end{aligned}
```

The variance of the remaining temporary annuity can be obtained from the
corresponding endowment insurance variance.

``` r

var_pure_future <- var_nEx(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
)

var_temporary_future <- var_Axn(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
) / d^2
```

The covariance is

``` math
\operatorname{Cov}(Z_P,Y_T)
=
{}_{n-t}E_{x+t}
\left(
\ddot{a}_{\overline{n-t}|}
-
\ddot{a}_{x+t:\overline{n-t}|}
\right).
```

``` r

annuity_certain_future <-
  (1 - v^(n - t)) / d

cov_pure_future <-
  pure_future *
  (
    annuity_certain_future -
      temporary_due_future
  )
```

The future loss moments can now be calculated.

``` r

mean_future_pure <- reserve_pure_manual

var_future_pure <-
  var_pure_future +
  P_pure^2 * var_temporary_future -
  2 * P_pure * cov_pure_future

c(
  Reserve = reserve_pure,
  Expected_Future_Loss = mean_future_pure,
  Variance = var_future_pure,
  SD = sqrt(max(0, var_future_pure))
)
#>              Reserve Expected_Future_Loss             Variance 
#>           0.34273467           0.34273467           0.01281292 
#>                   SD 
#>           0.11319419
```

This example extends the pure endowment loss moment calculations
developed in the previous article to subsequent policy durations.

### Reserve Development

``` r

pure_development <- data.frame(
  t = 0:n,

  Reserve = vapply(
    0:n,
    function(tt) {

      if (tt == n) {
        return(1)
      }

      nEx(
        x = x + tt,
        n = n - tt,
        i = i,
        tbl = lt
      ) -
        P_pure * adotxn(
          x = x + tt,
          n = n - tt,
          i = i,
          tbl = lt
        )
    },
    numeric(1)
  )
)
```

At maturity, the reserve is equal to the unit benefit immediately before
payment, conditional on survival.

## Deferred Whole Life Insurance

An $`n`$-year deferred whole life insurance pays 1 at the end of the
year of death, provided death occurs after the deferral period.

For this example, we assume annual premiums are payable in advance
throughout life, including during the deferral period.

Other premium payment arrangements are possible and would result in
different reserve calculations.

### Original Net Premium

The original premium is

``` math
P_D
=
\frac{{}_{n|}A_x}
{\ddot{a}_x}.
```

``` r

P_deferred <- nAx(
  x = x,
  n = n,
  i = i,
  tbl = lt
) /
  adotx(
    x = x,
    i = i,
    tbl = lt
  )

P_deferred
#> [1] 0.005664294
```

### Reserve During the Deferral Period

For $`0\leq t<n`$, the remaining deferral period is $`n-t`$ years.

The prospective reserve is

``` math
{}_tV_D
=
{}_{n-t|}A_{x+t}
-
P_D\ddot{a}_{x+t}.
```

``` r

reserve_deferred <- nAx(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
) -
  P_deferred * adotx(
    x = x + t,
    i = i,
    tbl = lt
  )

reserve_deferred
#> [1] 0.08031172
```

### Reserve After the Deferral Period

Once the deferral period has ended, the remaining benefit is equivalent
to an ordinary whole life insurance benefit.

For $`t\geq n`$,

``` math
{}_tV_D
=
A_{x+t}
-
P_D\ddot{a}_{x+t}.
```

The original deferred insurance premium continues to apply.

For example, at duration 25,

``` r

t_after <- 25

reserve_deferred_after <- Ax(
  x = x + t_after,
  i = i,
  tbl = lt
) -
  P_deferred * adotx(
    x = x + t_after,
    i = i,
    tbl = lt
  )

reserve_deferred_after
#> [1] 0.3045096
```

### Expected Future Loss and Variance

During the deferral period, the future loss random variable is

``` math
L_t=Z_D-P_DY_W,
```

where $`Z_D`$ is the remaining deferred insurance present value and
$`Y_W`$ is the remaining whole life premium annuity.

The expected future loss is the prospective reserve.

The variance can be calculated using

``` math
\begin{aligned}
\operatorname{Var}(L_t)
={}&
\operatorname{Var}(Z_D)
+
P_D^2\operatorname{Var}(Y_W)\\
&-
2P_D\operatorname{Cov}(Z_D,Y_W).
\end{aligned}
```

``` r

deferred_future <- nAx(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
)

deferred_second_future <- A2nAx(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
)

var_deferred_future <- var_nAx(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
)

whole_future <- Ax(
  x = x + t,
  i = i,
  tbl = lt
)

var_whole_annuity_future <- var_Ax(
  x = x + t,
  i = i,
  tbl = lt
) / d^2
```

Using the covariance relationship developed in the previous article,

``` math
\operatorname{Cov}(Z_D,Y_W)
=
-\frac{
\operatorname{E}[Z_D^2]
-
\operatorname{E}[Z_D]\operatorname{E}[Z_W]
}{d}.
```

``` r

cov_deferred_future <- -(
  deferred_second_future -
    deferred_future * whole_future
) / d

mean_future_deferred <- reserve_deferred

var_future_deferred <-
  var_deferred_future +
  P_deferred^2 * var_whole_annuity_future -
  2 * P_deferred * cov_deferred_future

c(
  Reserve = reserve_deferred,
  Expected_Future_Loss = mean_future_deferred,
  Variance = var_future_deferred,
  SD = sqrt(max(0, var_future_deferred))
)
#>              Reserve Expected_Future_Loss             Variance 
#>           0.08031172           0.08031172           0.01378338 
#>                   SD 
#>           0.11740263
```

After the deferral period, the whole life loss moment relationships
apply using the original deferred insurance premium.

``` r

mean_deferred_after <- ELtx(
  x = x,
  t = t_after,
  i = i,
  P = P_deferred,
  tbl = lt
)

var_deferred_after <- varLtx(
  x = x,
  t = t_after,
  i = i,
  P = P_deferred,
  tbl = lt
)

all.equal(
  reserve_deferred_after,
  mean_deferred_after
)
#> [1] TRUE
```

### Reserve Development

We define a reusable function that accounts for the two phases of the
contract.

``` r

deferred_reserve <- function(tt) {

  benefit_APV <- if (tt < n) {

    nAx(
      x = x + tt,
      n = n - tt,
      i = i,
      tbl = lt
    )

  } else {

    Ax(
      x = x + tt,
      i = i,
      tbl = lt
    )
  }

  benefit_APV -
    P_deferred * adotx(
      x = x + tt,
      i = i,
      tbl = lt
    )
}
```

``` r

deferred_development <- data.frame(
  t = durations,

  Reserve = vapply(
    durations,
    deferred_reserve,
    numeric(1)
  )
)
```

``` r

ggplot(
  deferred_development,
  aes(x = t, y = Reserve)
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  geom_vline(
    xintercept = n,
    linetype = "dashed",
    color = "gray50"
  ) +
  labs(
    title = "Deferred Whole Life Insurance Reserve Development",
    subtitle = "20-year deferral period",
    x = "Policy Duration (Years)",
    y = "Prospective Net Premium Reserve"
  )
```

![](reserves_files/figure-html/unnamed-chunk-57-1.png)

The dashed vertical line indicates the end of the deferral period.

Before this point, the remaining insurance benefit is deferred. After
this point, the remaining benefit is an ordinary whole life insurance
benefit.

## Comparing Reserves Across Insurance Contracts

We can summarize the reserves and future loss moments for the five
insurance contracts at duration 10.

``` r

reserve_comparison <- data.frame(
  Contract = c(
    "Whole Life",
    "Term",
    "Pure Endowment",
    "Endowment",
    "Deferred Whole Life"
  ),

  Original_Premium = c(
    P_whole,
    P_term,
    P_pure,
    P_endowment,
    P_deferred
  ),

  Reserve = c(
    reserve_whole,
    reserve_term,
    reserve_pure,
    reserve_endowment,
    reserve_deferred
  ),

  Expected_Future_Loss = c(
    mean_future_loss,
    mean_future_term,
    mean_future_pure,
    mean_future_endowment,
    mean_future_deferred
  ),

  Variance = c(
    var_future_loss,
    var_future_term,
    var_future_pure,
    var_future_endowment,
    var_future_deferred
  )
)

reserve_comparison$SD <- sqrt(
  pmax(0, reserve_comparison$Variance)
)

knitr::kable(
  reserve_comparison,
  digits = 6
)
```

| Contract | Original_Premium | Reserve | Expected_Future_Loss | Variance | SD |
|:---|---:|---:|---:|---:|---:|
| Whole Life | 0.008013 | 0.085695 | 0.085695 | 0.034483 | 0.185696 |
| Term | 0.003047 | 0.015283 | 0.015283 | 0.029493 | 0.171736 |
| Pure Endowment | 0.024173 | 0.342735 | 0.342735 | 0.012813 | 0.113194 |
| Endowment | 0.027220 | 0.358018 | 0.358018 | 0.004166 | 0.064546 |
| Deferred Whole Life | 0.005664 | 0.080312 | 0.080312 | 0.013783 | 0.117403 |

The results illustrate how different benefit and premium payment
arrangements affect both the expected remaining obligation and its
variability.

### Reserve Development Across Contracts

For comparison, we restrict all five contracts to the first 20 policy
years.

``` r

reserve_long <- rbind(

  data.frame(
    t = 0:n,
    Contract = "Whole Life",
    Reserve =
      reserve_development$Reserve[
        reserve_development$t <= n
      ]
  ),

  data.frame(
    t = term_development$t,
    Contract = "Term",
    Reserve = term_development$Reserve
  ),

  data.frame(
    t = pure_development$t,
    Contract = "Pure Endowment",
    Reserve = pure_development$Reserve
  ),

  data.frame(
    t = endowment_development$t,
    Contract = "Endowment",
    Reserve = endowment_development$Reserve
  ),

  data.frame(
    t = 0:n,
    Contract = "Deferred Whole Life",
    Reserve =
      deferred_development$Reserve[
        deferred_development$t <= n
      ]
  )
)
```

``` r

ggplot(
  reserve_long,
  aes(
    x = t,
    y = Reserve,
    color = Contract
  )
) +
  geom_line(linewidth = 1) +
  labs(
    title = "Reserve Development Across Insurance Contracts",
    subtitle = "Issue age 40; interest rate = 6%",
    x = "Policy Duration (Years)",
    y = "Prospective Net Premium Reserve",
    color = "Contract"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](reserves_files/figure-html/unnamed-chunk-60-1.png)

The different reserve patterns reflect differences in the timing and
contingency of benefit and premium payments.

For endowment and pure endowment contracts, the final plotted reserve is
measured immediately before the maturity benefit is paid.

### Comparing Future Loss Variances

``` r

variance_comparison <- rbind(

  data.frame(
    t = 0:n,
    Contract = "Whole Life",
    Variance =
      reserve_development$Variance[
        reserve_development$t <= n
      ]
  ),

  data.frame(
    t = term_development$t,
    Contract = "Term",
    Variance = term_development$Variance
  ),

  data.frame(
    t = endowment_development$t,
    Contract = "Endowment",
    Variance = endowment_development$Variance
  )
)

ggplot(
  variance_comparison,
  aes(
    x = t,
    y = Variance,
    color = Contract
  )
) +
  geom_line(linewidth = 1) +
  labs(
    title = "Future Loss Variance Across Insurance Contracts",
    subtitle = "Issue age 40; interest rate = 6%",
    x = "Policy Duration (Years)",
    y = "Variance of Future Loss",
    color = "Contract"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](reserves_files/figure-html/unnamed-chunk-61-1.png)

The variability of future loss depends on the remaining benefits, future
premiums, and the uncertainty associated with their payment.

At expiration or maturity, the remaining obligation for a surviving
policyholder becomes deterministic.

### Reserve Additivity

Because an endowment insurance combines a term insurance and a pure
endowment, and the premium payment arrangements are identical,

``` math
P_{x:\overline{n}|}
=
P_{x:\overline{n}|}^{1}
+
P_{\mathrm{PE}}.
```

The corresponding prospective reserves are also additive.

``` math
{}_tV_{x:\overline{n}|}
=
{}_tV_{x:\overline{n}|}^{1}
+
{}_tV_{\mathrm{PE}}.
```

``` r

all.equal(
  reserve_endowment,
  reserve_term + reserve_pure
)
#> [1] TRUE
```

We can verify this relationship across all policy durations.

``` r

all.equal(
  endowment_development$Reserve,

  term_development$Reserve +
    pure_development$Reserve
)
#> [1] TRUE
```

However, the variances of the future loss random variables are not
generally additive because the losses depend on the same future
lifetime.

## Reserve Recursion

Prospective reserves at successive policy durations are connected
through a reserve recursion relationship.

For whole life insurance with annual premiums payable in advance and a
unit benefit payable at the end of the year of death,

``` math
({}_tV_x+P_x)(1+i)
=
q_{x+t}
+
p_{x+t}{}_{t+1}V_x.
```

The left-hand side represents the reserve and premium accumulated with
interest over the policy year.

The right-hand side represents the expected death benefit and the
expected reserve required for surviving policyholders.

### Verifying the Reserve Recursion

Consider policy duration 10.

``` r

V_t <- tVx(
  x = x,
  t = t,
  i = i,
  tbl = lt
)

V_next <- tVx(
  x = x,
  t = t + 1,
  i = i,
  tbl = lt
)

q_attained <- qx_tab(
  lt,
  x = x + t
)

p_attained <- npx(
  lt,
  x = x + t,
  n = 1
)
```

The two sides of the reserve recursion are

``` r

lhs <- (V_t + P_whole) * (1 + i)

rhs <- q_attained +
  p_attained * V_next

c(
  Left_Hand_Side = lhs,
  Right_Hand_Side = rhs
)
#>  Left_Hand_Side Right_Hand_Side 
#>      0.09933116      0.09933116
```

``` r

all.equal(
  lhs,
  rhs
)
#> [1] TRUE
```

### Computing Reserves Recursively

When $`p_{x+t}>0`$, the reserve recursion can be rearranged as

``` math
{}_{t+1}V_x
=
\frac{
({}_tV_x+P_x)(1+i)-q_{x+t}
}{
p_{x+t}
}.
```

Starting with $`{}_0V_x=0`$, we can calculate successive reserves.

For numerical illustration, we restrict the recursion to the first 30
policy years.

``` r

max_duration <- 30

recursive_reserves <- numeric(
  max_duration + 1
)

recursive_reserves[1] <- 0

for (tt in 0:(max_duration - 1)) {

  q <- qx_tab(
    lt,
    x = x + tt
  )

  p <- npx(
    lt,
    x = x + tt,
    n = 1
  )

  recursive_reserves[tt + 2] <- (
    (
      recursive_reserves[tt + 1] +
        P_whole
    ) * (1 + i) - q
  ) / p
}
```

We compare the recursively calculated reserves with the prospective
reserves.

``` r

prospective_reserves <-
  reserve_development$Reserve[
    reserve_development$t <= max_duration
  ]

all.equal(
  recursive_reserves,
  prospective_reserves
)
#> [1] TRUE
```

``` r

recursion_comparison <- data.frame(
  t = 0:max_duration,
  Recursive = recursive_reserves,
  Prospective = prospective_reserves
)

head(recursion_comparison, 10)
#>    t   Recursive  Prospective
#> 1  0 0.000000000 1.387779e-17
#> 2  1 0.007081848 7.081848e-03
#> 3  2 0.014495446 1.449545e-02
#> 4  3 0.022232008 2.223201e-02
#> 5  4 0.030313007 3.031301e-02
#> 6  5 0.038731379 3.873138e-02
#> 7  6 0.047470384 4.747038e-02
#> 8  7 0.056522968 5.652297e-02
#> 9  8 0.065901891 6.590189e-02
#> 10 9 0.075621026 7.562103e-02
```

Reserve recursion provides an alternative computational approach and a
useful way to verify prospective reserve calculations.

Forward recursion may accumulate numerical errors at advanced ages,
particularly when survival probabilities become small.

## Retrospective Reserves

A retrospective reserve evaluates accumulated past premiums less
accumulated past benefits, allocated among surviving policyholders.

Under consistent mortality, interest, and premium assumptions,
prospective and retrospective net premium reserves are equal.

### Retrospective Reserve Formula

For a whole life insurance with annual premiums payable in advance,

``` math
{}_tV_x^{\mathrm{ret}}
=
\frac{
P_x
\displaystyle\sum_{k=0}^{t-1}
(1+i)^{t-k}{}_kp_x
-
\displaystyle\sum_{k=0}^{t-1}
(1+i)^{t-k-1}{}_kp_xq_{x+k}
}{
{}_tp_x
}.
```

The numerator represents the expected accumulated premiums less expected
accumulated death benefits, per original policy.

Dividing by $`{}_tp_x`$ allocates the accumulated fund among surviving
policies.

### Direct Calculation

``` r

k_past <- 0:(t - 1)

survival_past <- lx(
  lt,
  x = x + k_past
) /
  lx(
    lt,
    x = x
  )

death_past <- dx(
  lt,
  x = x + k_past
) /
  lx(
    lt,
    x = x
  )
```

The accumulated premiums are

``` r

accumulated_premiums <- P_whole *
  sum(
    (1 + i)^(t - k_past) *
      survival_past
  )

accumulated_premiums
#> [1] 0.1111556
```

The accumulated death benefits are

``` r

accumulated_benefits <- sum(
  (1 + i)^(t - k_past - 1) *
    death_past
)

accumulated_benefits
#> [1] 0.02731565
```

The survival probability to duration $`t`$ is

``` r

survival_to_t <- npx(
  lt,
  x = x,
  n = t
)
```

The retrospective reserve is

``` r

reserve_retrospective <- (
  accumulated_premiums -
    accumulated_benefits
) / survival_to_t

reserve_retrospective
#> [1] 0.08569546
```

We can verify its equivalence to the prospective reserve.

``` r

all.equal(
  reserve_retrospective,
  reserve_whole
)
#> [1] TRUE
```

The package also provides dedicated retrospective reserve functions,
including
[`tVx_ret()`](https://aokine.github.io/mqriskR/reference/tVx_ret.md),
[`tVxn_ret()`](https://aokine.github.io/mqriskR/reference/tVxn_ret.md),
and
[`tVxn1_ret()`](https://aokine.github.io/mqriskR/reference/tVxn1_ret.md).

The direct calculation illustrates the actuarial principles underlying
these functions.

## Effect of Premium Loading on Future Loss

In the previous article, we considered premiums that differ from the
equivalence premium.

We now examine how premium loading affects the remaining financial
obligation at subsequent policy durations.

Let

``` math
P_\theta=(1+\theta)P_x.
```

The future loss random variable is

``` math
L_t(\theta)
=
Z_{x+t}
-
(1+\theta)P_xY_{x+t}.
```

Its expected value is

``` math
\begin{aligned}
\operatorname{E}[L_t(\theta)]
&=
A_{x+t}
-
(1+\theta)P_x\ddot{a}_{x+t}\\
&=
{}_tV_x
-
\theta P_x\ddot{a}_{x+t}.
\end{aligned}
```

A positive premium loading therefore reduces the expected future loss,
provided all other assumptions remain unchanged.

The prospective expected loss calculated using a loaded premium should
not be confused with the traditional net premium reserve.

### Comparing Net and Loaded Premiums

Consider a premium that is 10% greater than the original net premium.

``` r

theta <- 0.10

P_loaded <- (1 + theta) * P_whole

mean_future_loaded <- ELtx(
  x = x,
  t = t,
  i = i,
  P = P_loaded,
  tbl = lt
)

var_future_loaded <- varLtx(
  x = x,
  t = t,
  i = i,
  P = P_loaded,
  tbl = lt
)
```

``` r

all.equal(
  mean_future_loaded,

  reserve_whole -
    theta * P_whole * adotx_future
)
#> [1] TRUE
```

The results can be summarized as follows.

``` r

future_loading_comparison <- data.frame(
  Premium_Basis = c(
    "Net Premium",
    "10% Loaded Premium"
  ),

  Premium = c(
    P_whole,
    P_loaded
  ),

  Expected_Future_Loss = c(
    mean_future_loss,
    mean_future_loaded
  ),

  Variance = c(
    var_future_loss,
    var_future_loaded
  )
)

future_loading_comparison$SD <- sqrt(
  pmax(
    0,
    future_loading_comparison$Variance
  )
)

knitr::kable(
  future_loading_comparison,
  digits = 6
)
```

| Premium_Basis      |  Premium | Expected_Future_Loss | Variance |       SD |
|:-------------------|---------:|---------------------:|---------:|---------:|
| Net Premium        | 0.008013 |             0.085695 | 0.034483 | 0.185696 |
| 10% Loaded Premium | 0.008815 |             0.074357 | 0.035344 | 0.187999 |

As at policy issue, increasing the premium reduces expected future loss
but may increase the variance of future loss.

### Comparing Premium Loading Across Policy Durations

We consider premiums with loadings of -10%, 0%, 10%, and 25%.

``` r

loading_levels <- c(
  -0.10, 0, 0.10, 0.25
)

future_loading <- do.call(
  rbind,

  lapply(
    loading_levels,

    function(theta) {

      premium <- (1 + theta) *
        P_whole

      data.frame(
        t = durations,

        Loading = paste0(
          100 * theta, "%"
        ),

        Expected_Future_Loss = Ax(
          x = x + durations,
          i = i,
          tbl = lt
        ) -
          premium * adotx(
            x = x + durations,
            i = i,
            tbl = lt
          ),

        Variance =
          (1 + premium / d)^2 *
          var_Ax(
            x = x + durations,
            i = i,
            tbl = lt
          )
      )
    }
  )
)

future_loading$Loading <- factor(
  future_loading$Loading,
  levels = paste0(
    100 * loading_levels, "%"
  )
)
```

``` r

ggplot(
  future_loading,
  aes(
    x = t,
    y = Expected_Future_Loss,
    color = Loading
  )
) +
  geom_line(linewidth = 1) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  labs(
    title = "Expected Future Loss Under Alternative Premiums",
    subtitle = "Whole life insurance issued at age 40",
    x = "Policy Duration (Years)",
    y = "Expected Future Loss",
    color = "Premium Loading"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](reserves_files/figure-html/unnamed-chunk-80-1.png)

``` r

ggplot(
  future_loading,
  aes(
    x = t,
    y = Variance,
    color = Loading
  )
) +
  geom_line(linewidth = 1) +
  labs(
    title = "Future Loss Variance Under Alternative Premiums",
    subtitle = "Whole life insurance issued at age 40",
    x = "Policy Duration (Years)",
    y = "Variance of Future Loss",
    color = "Premium Loading"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](reserves_files/figure-html/unnamed-chunk-81-1.png)

These comparisons illustrate how the contractual premium influences both
the expected remaining obligation and its variability.

The difference between expected future losses under alternative premiums
depends on the expected present value of the remaining premium payments.

## Conditional Distribution of Future Loss

The reserve and variance summarize the distribution of future loss but
do not describe its complete shape.

Using the life table, we can construct the conditional distribution of
future loss at any valid policy duration.

### Conditional Future Lifetime

Given survival to duration $`t`$, the insured has attained age $`x+t`$.

The probability distribution of the remaining curtate future lifetime is

``` math
\Pr(K_{x+t}=k)
=
\frac{
d_{x+t+k}
}{
\ell_{x+t}
}.
```

``` r

attained_age <- x + t

k_future <- 0:(
  omega - attained_age - 1
)

prob_future <- dx(
  lt,
  x = attained_age + k_future
) /
  lx(
    lt,
    x = attained_age
  )

sum(prob_future)
#> [1] 1
```

### Future Benefit and Premium Present Values

For whole life insurance,

``` math
Z_t=v^{K_{x+t}+1},
```

and

``` math
Y_t=
\frac{
1-v^{K_{x+t}+1}
}{d}.
```

``` r

Z_future <- v^(k_future + 1)

Y_future <- (
  1 - v^(k_future + 1)
) / d
```

The future loss random variable is calculated using the original
premium.

``` r

loss_future <- Z_future -
  P_whole * Y_future

future_loss_distribution <- data.frame(
  k = k_future,

  Probability = prob_future,

  Benefit_PV = Z_future,

  Premium_Annuity = Y_future,

  Future_Loss = loss_future
)

head(future_loss_distribution)
#>   k Probability Benefit_PV Premium_Annuity Future_Loss
#> 1 0 0.003560443  0.9433962        1.000000   0.9353830
#> 2 1 0.003918594  0.8899964        1.943396   0.8744237
#> 3 2 0.004308347  0.8396193        2.833393   0.8169148
#> 4 3 0.004698100  0.7920937        3.673012   0.7626612
#> 5 4 0.005119454  0.7472582        4.465106   0.7114785
#> 6 5 0.005540808  0.7049605        5.212364   0.6631929
```

### Verifying the Reserve and Variance

The expected future loss can be calculated directly from its conditional
distribution.

``` r

mean_future_direct <- sum(
  loss_future * prob_future
)

var_future_direct <- sum(
  (loss_future - mean_future_direct)^2 *
    prob_future
)
```

``` r

all.equal(
  mean_future_direct,
  reserve_whole
)
#> [1] TRUE

all.equal(
  var_future_direct,
  var_future_loss
)
#> [1] TRUE
```

This provides an independent verification of the prospective reserve and
future loss variance.

### Visualizing the Future Loss Distribution

``` r

ggplot(
  future_loss_distribution,
  aes(
    x = Future_Loss,
    y = Probability
  )
) +
  geom_segment(
    aes(
      xend = Future_Loss,
      y = 0,
      yend = Probability
    ),
    linewidth = 0.5,
    color = "#2166AC"
  ) +
  geom_point(
    size = 1,
    color = "#2166AC"
  ) +
  geom_vline(
    xintercept = reserve_whole,
    linetype = "dashed",
    color = "#B2182B"
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Conditional Distribution of Future Loss",
    subtitle = "Duration 10; dashed line indicates the reserve",
    x = "Present Value of Future Loss",
    y = "Probability"
  )
```

![](reserves_files/figure-html/unnamed-chunk-87-1.png)

The reserve represents the mean of this distribution.

Individual financial outcomes may be greater or smaller than the
reserve.

## Probability That Future Loss Exceeds the Reserve

A positive future loss does not necessarily indicate that an insurance
contract has insufficient reserves.

The insurer already holds a reserve to support the remaining financial
obligation.

A relevant question is whether the actual discounted future loss exceeds
the amount currently held.

We therefore consider

``` math
\Pr(L_t>{}_tV_x).
```

``` r

prob_exceed_reserve <- sum(
  prob_future[
    loss_future > reserve_whole
  ]
)

prob_exceed_reserve
#> [1] 0.3177854
```

The reserve is the expected future loss, not a guarantee that every
possible future financial obligation will be covered.

### Expected Shortfall Above the Reserve

The expected positive difference between future loss and the reserve is

``` math
\operatorname{E}
\left[
(L_t-{}_tV_x)^+
\right].
```

``` r

expected_excess_loss <- sum(
  pmax(
    loss_future - reserve_whole,
    0
  ) * prob_future
)

expected_excess_loss
#> [1] 0.06609111
```

This quantity measures the unconditional expected amount by which the
discounted future loss exceeds the reserve.

It is a lifetime present value risk measure rather than a regulatory
capital requirement.

### Quantiles of Future Loss

We can also determine quantiles of the conditional future loss
distribution.

For a discrete random variable, the quantile at probability level
$`\alpha`$ is defined by

``` math
Q_\alpha(L_t)
=
\inf
\left\{
z:\Pr(L_t\leq z)\geq\alpha
\right\}.
```

We define a function for computing discrete quantiles.

``` r

discrete_quantile <- function(
    values,
    prob,
    alpha
) {

  ord <- order(values)

  sorted_values <- values[ord]

  sorted_prob <- prob[ord]

  sorted_prob <- sorted_prob /
    sum(sorted_prob)

  cumulative_prob <- cumsum(
    sorted_prob
  )

  cumulative_prob[
    length(cumulative_prob)
  ] <- 1

  vapply(
    alpha,
    function(a) {

      sorted_values[
        which(cumulative_prob >= a)[1]
      ]
    },
    numeric(1)
  )
}
```

We calculate the 90%, 95%, 99%, and 99.5% quantiles.

``` r

confidence_levels <- c(
  0.90, 0.95, 0.99, 0.995
)

loss_quantiles <- discrete_quantile(
  values = loss_future,
  prob = prob_future,
  alpha = confidence_levels
)

quantile_comparison <- data.frame(
  Probability_Level = confidence_levels,

  Loss_Quantile = loss_quantiles,

  Excess_Above_Reserve =
    pmax(
      loss_quantiles - reserve_whole,
      0
    )
)

knitr::kable(
  quantile_comparison,
  digits = 6
)
```

| Probability_Level | Loss_Quantile | Excess_Above_Reserve |
|------------------:|--------------:|---------------------:|
|             0.900 |      0.334769 |             0.249074 |
|             0.950 |      0.495878 |             0.410183 |
|             0.990 |      0.816915 |             0.731219 |
|             0.995 |      0.874424 |             0.788728 |

The difference between a selected loss quantile and the reserve provides
an illustrative measure of additional funds that could be held against
uncertainty in the lifetime present value of future loss.

## Limited-Payment Whole Life Insurance

Consider a whole life insurance for which annual premiums are payable in
advance for at most $`h`$ years while the insured is alive.

The annual net premium is

``` math
{}_hP_x=
\frac{A_x}
{\ddot{a}_{x:\overline{h}|}}.
```

Suppose the premium payment period is 20 years.

``` r

h <- 20

P_limited <- Ax(
  x = x,
  i = i,
  tbl = lt
) /
  adotxn(
    x = x,
    n = h,
    i = i,
    tbl = lt
  )

P_limited
#> [1] 0.010395
```

### Reserve During the Premium Payment Period

For $`0\leq t<h`$,

``` math
{}_tV_x^{(h)}
=
A_{x+t}
-
{}_hP_x
\ddot{a}_{x+t:\overline{h-t}|}.
```

``` r

reserve_limited <- Ax(
  x = x + t,
  i = i,
  tbl = lt
) -
  P_limited * adotxn(
    x = x + t,
    n = h - t,
    i = i,
    tbl = lt
  )

reserve_limited
#> [1] 0.1194663
```

### Reserve After Premium Payments Cease

For $`t\geq h`$, no further premiums remain payable.

The prospective reserve is therefore equal to the actuarial present
value of the remaining benefit.

``` math
{}_tV_x^{(h)}
=
A_{x+t}.
```

``` r

reserve_limited_after <- Ax(
  x = x + h,
  i = i,
  tbl = lt
)

reserve_limited_after
#> [1] 0.3039767
```

### Reserve Development

``` r

limited_reserve <- function(tt) {

  benefit_APV <- Ax(
    x = x + tt,
    i = i,
    tbl = lt
  )

  if (tt >= h) {
    return(benefit_APV)
  }

  benefit_APV -
    P_limited * adotxn(
      x = x + tt,
      n = h - tt,
      i = i,
      tbl = lt
    )
}

limited_development <- data.frame(
  t = durations,

  Reserve = vapply(
    durations,
    limited_reserve,
    numeric(1)
  )
)
```

We compare the limited-payment reserve with the reserve for premiums
payable throughout life.

``` r

limited_comparison <- rbind(

  data.frame(
    t = durations,
    Contract = "Lifetime Premiums",
    Reserve = reserve_development$Reserve
  ),

  data.frame(
    t = durations,
    Contract = "20-Year Premiums",
    Reserve = limited_development$Reserve
  )
)

ggplot(
  limited_comparison,
  aes(
    x = t,
    y = Reserve,
    color = Contract
  )
) +
  geom_line(linewidth = 1) +
  geom_vline(
    xintercept = h,
    linetype = "dashed",
    color = "gray50"
  ) +
  labs(
    title = "Effect of the Premium Payment Period on Reserves",
    subtitle = "Whole life insurance issued at age 40",
    x = "Policy Duration (Years)",
    y = "Prospective Net Premium Reserve",
    color = "Premium Arrangement"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](reserves_files/figure-html/unnamed-chunk-96-1.png)

The dashed vertical line indicates the end of the limited premium
payment period.

After this point, the limited-payment reserve contains no deduction for
future premiums.

### Future Loss Variability

The future loss distribution can also be calculated for limited-payment
insurance.

Before the premium payment period ends, the remaining premium annuity is

``` math
Y_t=
\frac{
1-v^{\min(K_{x+t}+1,h-t)}
}{d}.
```

``` r

Y_limited_future <- (
  1 - v^pmin(
    k_future + 1,
    h - t
  )
) / d

loss_limited_future <-
  Z_future -
  P_limited * Y_limited_future

mean_limited_future <- sum(
  loss_limited_future * prob_future
)

var_limited_future <- sum(
  (
    loss_limited_future -
      mean_limited_future
  )^2 * prob_future
)
```

``` r

all.equal(
  mean_limited_future,
  reserve_limited
)
#> [1] TRUE
```

``` r

c(
  Reserve = reserve_limited,
  Expected_Future_Loss = mean_limited_future,
  Variance = var_limited_future,
  SD = sqrt(max(0, var_limited_future))
)
#>              Reserve Expected_Future_Loss             Variance 
#>           0.11946626           0.11946626           0.02831458 
#>                   SD 
#>           0.16826936
```

After premium payments cease, the future loss random variable is simply
the present value of the remaining insurance benefit.

Its variance is therefore the insurance present value variance at the
attained age.

``` r

var_Ax(
  x = x + h,
  i = i,
  tbl = lt
)
#> [1] 0.03666878
```

The package also provides dedicated limited-payment reserve functions,
including
[`htVx()`](https://aokine.github.io/mqriskR/reference/htVx.md).

## Interest Rate Sensitivity of Policy Reserves

Changes in valuation interest rates affect the expected present values
of both remaining benefits and remaining premiums.

When evaluating the sensitivity of an existing insurance contract, the
original contractual premium should remain fixed.

Suppose the policy was originally priced using an interest rate of 6%.

We now evaluate the remaining financial obligation using alternative
valuation interest rates.

### Fixed Contractual Premium

``` r

valuation_rates <- seq(
  0.01, 0.10, by = 0.005
)

reserve_interest <- data.frame(
  i = valuation_rates,

  Reserve = vapply(
    valuation_rates,

    function(rate) {

      Ax(
        x = x + t,
        i = rate,
        tbl = lt
      ) -
        P_whole * adotx(
          x = x + t,
          i = rate,
          tbl = lt
        )
    },

    numeric(1)
  )
)
```

``` r

ggplot(
  reserve_interest,
  aes(x = i, y = Reserve)
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  geom_vline(
    xintercept = i,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Interest Rate Sensitivity of the Prospective Reserve",
    subtitle = "Original contractual premium held fixed",
    x = "Valuation Interest Rate",
    y = "Prospective Reserve"
  )
```

![](reserves_files/figure-html/unnamed-chunk-102-1.png)

At the original interest rate of 6%, the result equals the original net
premium reserve.

At other interest rates, the calculation represents a prospective
valuation of the existing contract using alternative interest
assumptions.

### Fixed Premium versus Recalculated Premium

An alternative calculation recomputes the original net premium at each
interest rate.

``` r

reserve_interest$Recalculated_Premium <-
  vapply(
    valuation_rates,

    function(rate) {

      tVx(
        x = x,
        t = t,
        i = rate,
        tbl = lt
      )
    },

    numeric(1)
  )
```

The two approaches can be compared graphically.

``` r

interest_comparison <- rbind(

  data.frame(
    i = valuation_rates,
    Basis = "Fixed Original Premium",
    Reserve = reserve_interest$Reserve
  ),

  data.frame(
    i = valuation_rates,
    Basis = "Recalculated Net Premium",
    Reserve =
      reserve_interest$Recalculated_Premium
  )
)

ggplot(
  interest_comparison,
  aes(
    x = i,
    y = Reserve,
    color = Basis
  )
) +
  geom_line(linewidth = 1) +
  geom_vline(
    xintercept = i,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Alternative Reserve Sensitivity Calculations",
    subtitle = "Comparison of premium assumptions",
    x = "Valuation Interest Rate",
    y = "Prospective Reserve",
    color = "Premium Basis"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](reserves_files/figure-html/unnamed-chunk-104-1.png)

These calculations answer different questions.

Holding the premium fixed evaluates the sensitivity of an existing
contractual obligation.

Recalculating the premium evaluates reserves for contracts originally
priced under different interest assumptions.

The distinction is important when conducting actuarial sensitivity
analyses.

## Practical Application: Individual Policy Obligations

The preceding calculations use a unit insurance benefit.

For a benefit amount $`B`$,

``` math
{}_tV_{x,B}
=
B{}_tV_x.
```

The future loss variance is

``` math
\operatorname{Var}(L_{t,B})
=
B^2\operatorname{Var}(L_t).
```

The standard deviation scales linearly with the benefit amount.

Consider a whole life insurance with a death benefit of 100,000.

``` r

benefit <- 100000

individual_policy <- c(
  Annual_Premium =
    benefit * P_whole,

  Reserve =
    benefit * reserve_whole,

  Expected_Future_Loss =
    benefit * mean_future_loss,

  Variance =
    benefit^2 * var_future_loss,

  SD =
    benefit * sd_future_loss
)

individual_policy
#>       Annual_Premium              Reserve Expected_Future_Loss 
#>         8.013182e+02         8.569546e+03         8.569546e+03 
#>             Variance                   SD 
#>         3.448302e+08         1.856961e+04
```

The reserve measures the expected discounted value of the remaining
financial obligation.

The standard deviation measures the variability of that obligation under
the assumed mortality and interest model.

## Practical Application: Portfolio of Insurance Policies

Consider a portfolio of $`N`$ identical whole life insurance policies,
all currently in force at duration $`t`$.

Let $`L_{t,j}`$ denote the future loss associated with policy $`j`$.

The aggregate future loss is

``` math
S_t=
\sum_{j=1}^{N}L_{t,j}.
```

Assuming independent future lifetimes,

``` math
\operatorname{E}[S_t]
=
N\operatorname{E}[L_t],
```

and

``` math
\operatorname{Var}(S_t)
=
N\operatorname{Var}(L_t).
```

The aggregate standard deviation is

``` math
\operatorname{SD}(S_t)
=
\sqrt{N}\operatorname{SD}(L_t).
```

### Aggregate Reserve and Future Loss Variability

Suppose the portfolio contains 1,000 surviving policies, each with a
death benefit of 100,000.

``` r

N <- 1000

benefit <- 100000

aggregate_reserve <-
  N * benefit * reserve_whole

aggregate_variance <-
  N * benefit^2 * var_future_loss

aggregate_SD <- sqrt(
  aggregate_variance
)

c(
  Number_of_Policies = N,
  Aggregate_Reserve = aggregate_reserve,
  Aggregate_Variance = aggregate_variance,
  Aggregate_SD = aggregate_SD
)
#> Number_of_Policies  Aggregate_Reserve Aggregate_Variance       Aggregate_SD 
#>       1.000000e+03       8.569546e+06       3.448302e+11       5.872225e+05
```

### Illustrative Risk Margin

For a sufficiently large portfolio of independent policies, a normal
approximation may be used to approximate the aggregate future loss
distribution.

Under this approximation,

``` math
S_t
\approx
N\left(
\operatorname{E}[S_t],
\operatorname{Var}(S_t)
\right).
```

An approximate quantile at probability level $`\alpha`$ is

``` math
Q_\alpha(S_t)
\approx
\operatorname{E}[S_t]
+
z_\alpha
\operatorname{SD}(S_t),
```

where $`z_\alpha`$ is the corresponding standard normal quantile.

The additional amount above the aggregate reserve is

``` math
M_\alpha
=
z_\alpha
\operatorname{SD}(S_t).
```

For example, using a probability level of 99.5%,

``` r

confidence <- 0.995

risk_margin <- qnorm(
  confidence
) * aggregate_SD

illustrative_funds <-
  aggregate_reserve +
  risk_margin

c(
  Aggregate_Reserve = aggregate_reserve,
  Illustrative_Risk_Margin = risk_margin,
  Total_Illustrative_Funds = illustrative_funds
)
#>        Aggregate_Reserve Illustrative_Risk_Margin Total_Illustrative_Funds 
#>                  8569546                  1512585                 10082131
```

This calculation illustrates how the variance of future loss can
supplement the expected value when evaluating insurance obligations.

The additional amount is an illustrative lifetime present value risk
margin.

It should not be interpreted as a prescribed regulatory risk margin, a
one-year solvency capital requirement, or a guarantee of reserve
adequacy.

The accuracy of the normal approximation, particularly in the tail of
the distribution, depends on the portfolio characteristics.

### Effect of Portfolio Size

We investigate how portfolio size influences the aggregate reserve and
illustrative risk margin.

``` r

portfolio_sizes <- c(
  10, 25, 50, 100,
  250, 500, 1000,
  2500, 5000, 10000
)

portfolio_results <- data.frame(
  N = portfolio_sizes,

  Aggregate_Reserve =
    portfolio_sizes *
    benefit *
    reserve_whole,

  Aggregate_SD =
    sqrt(portfolio_sizes) *
    benefit *
    sd_future_loss
)

portfolio_results$Risk_Margin <-
  qnorm(confidence) *
  portfolio_results$Aggregate_SD

portfolio_results$Margin_Per_Policy <-
  portfolio_results$Risk_Margin /
  portfolio_results$N

portfolio_results$Margin_Ratio <-
  portfolio_results$Risk_Margin /
  portfolio_results$Aggregate_Reserve

knitr::kable(
  portfolio_results,
  digits = 2
)
```

| N | Aggregate_Reserve | Aggregate_SD | Risk_Margin | Margin_Per_Policy | Margin_Ratio |
|---:|---:|---:|---:|---:|---:|
| 10 | 85695.46 | 58722.25 | 151258.5 | 15125.85 | 1.77 |
| 25 | 214238.65 | 92848.03 | 239160.7 | 9566.43 | 1.12 |
| 50 | 428477.29 | 131306.94 | 338224.3 | 6764.49 | 0.79 |
| 100 | 856954.58 | 185696.06 | 478321.3 | 4783.21 | 0.56 |
| 250 | 2142386.46 | 293611.24 | 756292.4 | 3025.17 | 0.35 |
| 500 | 4284772.91 | 415229.00 | 1069559.0 | 2139.12 | 0.25 |
| 1000 | 8569545.83 | 587222.49 | 1512584.9 | 1512.58 | 0.18 |
| 2500 | 21423864.57 | 928480.28 | 2391606.7 | 956.64 | 0.11 |
| 5000 | 42847729.14 | 1313069.40 | 3382242.6 | 676.45 | 0.08 |
| 10000 | 85695458.29 | 1856960.55 | 4783213.4 | 478.32 | 0.06 |

### Risk Margin Per Policy

``` r

ggplot(
  portfolio_results,
  aes(
    x = N,
    y = Margin_Per_Policy
  )
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  geom_point(
    size = 2,
    color = "#2166AC"
  ) +
  scale_x_log10(
    labels = scales::label_comma()
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Illustrative Risk Margin Per Policy",
    subtitle = "Normal approximation; independent future lifetimes",
    x = "Number of Policies (Log Scale)",
    y = "Risk Margin Per Policy"
  )
```

![](reserves_files/figure-html/unnamed-chunk-109-1.png)

Under the independence assumption, the illustrative risk margin per
policy decreases at the rate

``` math
\frac{1}{\sqrt{N}}.
```

This demonstrates the effect of diversification on insurance risk.

### Risk Margin Relative to the Reserve

``` r

ggplot(
  portfolio_results,
  aes(
    x = N,
    y = Margin_Ratio
  )
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  geom_point(
    size = 2,
    color = "#2166AC"
  ) +
  scale_x_log10(
    labels = scales::label_comma()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Illustrative Risk Margin Relative to the Reserve",
    subtitle = "Normal approximation at the 99.5% probability level",
    x = "Number of Policies (Log Scale)",
    y = "Risk Margin as a Percentage of Reserve"
  )
```

![](reserves_files/figure-html/unnamed-chunk-110-1.png)

Although the aggregate reserve increases linearly with portfolio size,
the aggregate standard deviation increases proportionally to the square
root of portfolio size under independence.

Consequently, the relative amount of additional funds associated with
individual mortality uncertainty decreases as the portfolio grows.

Common mortality shocks, systematic mortality changes, and other sources
of dependence can limit these diversification benefits.

More comprehensive portfolio risk and sensitivity analyses are
considered in the accompanying article on Actuarial Risk and Sensitivity
Analysis.

## Summary

This article demonstrates how `mqriskR` can be used to evaluate
prospective reserves and future loss random variables.

The examples illustrate:

- Prospective net premium reserve calculations.
- The relationship between reserves and expected future loss.
- Variance and standard deviation of future loss.
- Reserve development over policy duration.
- Comparisons across issue ages and insurance contracts.
- Reserve recursion and retrospective valuation.
- The effects of premium loading.
- Conditional future loss distributions and quantiles.
- Limited-payment insurance reserve calculations.
- Interest rate sensitivity with fixed contractual premiums.
- Aggregate insurance obligations and illustrative portfolio risk
  margins.

An important conclusion is that the prospective reserve and the variance
of future loss measure different characteristics of an insurance
obligation.

The reserve measures the expected discounted value of the remaining
financial obligation, while the variance measures the uncertainty
associated with that obligation.

Together, these quantities provide a foundation for more comprehensive
actuarial risk analysis.

The next article on Gross Premiums and Expense Reserves extends these
concepts by incorporating expenses into premium and reserve
calculations.

Additional tutorials and function documentation are available on the
[package website](https://aokine.github.io/mqriskR/).

## Related Functions

### Prospective Reserve Functions

| Contract | Function |
|:---|:---|
| Whole Life Insurance | [`tVx()`](https://aokine.github.io/mqriskR/reference/tVx.md) |
| Term Insurance | [`tVxn1()`](https://aokine.github.io/mqriskR/reference/tVxn1.md) |
| Pure Endowment | [`tVnEx()`](https://aokine.github.io/mqriskR/reference/tVnEx.md) |
| Endowment Insurance | [`tVxn()`](https://aokine.github.io/mqriskR/reference/tVxn.md) |
| Deferred Whole Life Insurance | [`tVnAx()`](https://aokine.github.io/mqriskR/reference/deferred_insurance_reserves.md) |
| Limited-Payment Whole Life Insurance | [`htVx()`](https://aokine.github.io/mqriskR/reference/htVx.md) |
| Limited-Payment Deferred Insurance | [`htVnAx()`](https://aokine.github.io/mqriskR/reference/deferred_insurance_reserves.md) |

### Future Loss Functions

| Quantity | Function |
|:---|:---|
| Expected Future Loss | [`ELtx()`](https://aokine.github.io/mqriskR/reference/ELtx.md) |
| Variance of Future Loss | [`varLtx()`](https://aokine.github.io/mqriskR/reference/varLtx.md) |
| Expected Loss at Issue | [`EL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |
| Variance of Loss at Issue | [`varL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |
| Term Insurance Expected Loss | [`EL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |
| Term Insurance Loss Variance | [`varL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |
| Endowment Insurance Expected Loss | [`EL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |
| Endowment Insurance Loss Variance | [`varL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) |

### Retrospective Reserve Functions

| Contract | Function |
|:---|:---|
| Whole Life Insurance | [`tVx_ret()`](https://aokine.github.io/mqriskR/reference/tVx_ret.md) |
| Term Insurance | [`tVxn1_ret()`](https://aokine.github.io/mqriskR/reference/tVxn1_ret.md) |
| Endowment Insurance | [`tVxn_ret()`](https://aokine.github.io/mqriskR/reference/tVxn_ret.md) |

### Additional Reserve Functions

| Function | Description |
|:---|:---|
| [`tVx_m()`](https://aokine.github.io/mqriskR/reference/tVx_m.md) | Fractional whole life reserve |
| [`tVbarAbarx()`](https://aokine.github.io/mqriskR/reference/tVbarAbarx.md) | Continuous whole life reserve |
| [`tVGx()`](https://aokine.github.io/mqriskR/reference/gross_premium_expense_reserves.md) | Gross premium reserve |
| [`tVEx()`](https://aokine.github.io/mqriskR/reference/gross_premium_expense_reserves.md) | Expense reserve |

For detailed information about valuation conventions, function
arguments, and additional reserve methods, consult the [function
reference](https://aokine.github.io/mqriskR/reference/index.html).
