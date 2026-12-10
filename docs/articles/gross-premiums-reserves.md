# Gross Premiums and Expense Reserves

## Introduction

The net premiums and net premium reserves considered in the previous
articles account for insurance benefits and premium payments but exclude
the expenses associated with issuing and administering insurance
contracts.

In practice, insurers incur expenses when acquiring new business,
collecting premiums, administering policies, and settling claims.

These expenses must be considered when determining appropriate premiums
and evaluating the remaining financial obligations associated with
insurance contracts.

Gross premiums incorporate allowances for both insurance benefits and
expenses.

Similarly, gross premium reserves account for the expected present value
of future benefits and expenses, less the expected present value of
future gross premiums.

The `mqriskR` package provides functions for calculating gross premiums,
gross premium reserves, and expense reserves.

This article demonstrates how to:

- Incorporate different types of insurance expenses.
- Calculate gross premiums using the equivalence principle.
- Decompose gross premiums into benefit and expense components.
- Compare net and gross premiums across issue ages.
- Investigate the sensitivity of premiums to expense assumptions.
- Calculate gross premium reserves.
- Examine the relationship between gross and net premium reserves.
- Investigate reserve development over policy duration.
- Construct gross future loss random variables.
- Evaluate the effects of additional profit loading.
- Extend the calculations to individual policies and portfolios.

The examples build on the concepts introduced in [Premiums and Loss
Random
Variables](https://aokine.github.io/mqriskR/articles/premiums-loss.md)
and [Policy Reserves and Future
Loss](https://aokine.github.io/mqriskR/articles/reserves.md).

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
6%, an issue age of 40, and a policy duration of 10 years.

``` r

i <- 0.06

v <- 1 / (1 + i)

d <- i / (1 + i)

x <- 40

t <- 10

n <- 20

benefit <- 1

omega <- max(lt_data_closed$x)

x_vals <- lt_data$x[lt_data$lx > 0]
```

The initial examples consider a whole life insurance with a unit death
benefit payable at the end of the year of death.

Annual premiums are payable in advance throughout the lifetime of the
insured.

Expenses associated with premium collection and policy administration
are assumed to be payable at the beginning of the corresponding policy
year.

Settlement expenses are payable at the same time as the death benefit.

## Insurance Expenses

Insurance expenses can be classified according to their timing and the
basis on which they are determined.

### Initial Expenses

Initial expenses are incurred when a new insurance contract is issued.

Examples include:

- Agent commissions.
- Underwriting expenses.
- Medical examination expenses.
- Policy issuance expenses.
- Other acquisition expenses.

Initial expenses may be expressed as a percentage of the first premium,
a fixed amount per policy, or a combination of both.

### Renewal Expenses

Renewal expenses are incurred during subsequent policy years while the
insurance contract remains in force.

Examples include:

- Renewal commissions.
- Premium collection expenses.
- Policy administration expenses.
- Customer service expenses.

These expenses may also be expressed as a percentage of renewal premiums
or a fixed amount per policy.

### Settlement Expenses

Settlement expenses are incurred when an insurance benefit is paid.

Examples include claim investigation, claim processing, and other
expenses associated with settling insurance obligations.

### Expense Assumptions

We use the following illustrative expense assumptions.

``` r

alpha_0 <- 0.75

alpha_r <- 0.10

e_0 <- 0.01

e_r <- 0.002

c <- 0.02
```

The assumptions are summarized below.

``` r

expense_assumptions <- data.frame(
  Expense = c(
    "Initial premium-related expense",
    "Renewal premium-related expense",
    "Initial fixed policy expense",
    "Renewal fixed policy expense",
    "Settlement expense"
  ),

  Value = c(
    alpha_0,
    alpha_r,
    e_0,
    e_r,
    c
  ),

  Basis = c(
    "Proportion of first premium",
    "Proportion of renewal premium",
    "Amount at issue",
    "Amount per renewal year",
    "Amount at death"
  )
)

knitr::kable(expense_assumptions)
```

| Expense                         | Value | Basis                         |
|:--------------------------------|------:|:------------------------------|
| Initial premium-related expense | 0.750 | Proportion of first premium   |
| Renewal premium-related expense | 0.100 | Proportion of renewal premium |
| Initial fixed policy expense    | 0.010 | Amount at issue               |
| Renewal fixed policy expense    | 0.002 | Amount per renewal year       |
| Settlement expense              | 0.020 | Amount at death               |

These assumptions are illustrative and are not intended to represent the
expense experience of a particular insurance company.

Because the initial examples use a unit insurance benefit, the fixed
expense amounts are expressed in corresponding monetary units.

## Gross Premiums

Let $`G_x`$ denote the annual gross premium for a whole life insurance
issued at age $`x`$.

Let:

- $`B`$ denote the insurance benefit.
- $`\alpha_0`$ denote the initial premium-related expense rate.
- $`\alpha_r`$ denote the renewal premium-related expense rate.
- $`e_0`$ denote the initial fixed policy expense.
- $`e_r`$ denote the renewal fixed policy expense.
- $`c`$ denote the settlement expense.

The expected present value of gross premiums is

``` math
G_x\ddot{a}_x.
```

The expected present value of insurance benefits is

``` math
BA_x.
```

The expected present value of initial expenses is

``` math
\alpha_0G_x+e_0.
```

The expected present value of renewal expenses is

``` math
(\alpha_rG_x+e_r)
(\ddot{a}_x-1).
```

The expected present value of settlement expenses is

``` math
cA_x.
```

### Gross Premium Equivalence Principle

Under the equivalence principle, the expected present value of gross
premiums equals the expected present value of benefits and expenses.

Therefore,

``` math
\begin{aligned}
G_x\ddot{a}_x
={}&
(B+c)A_x
+\alpha_0G_x+e_0\\
&+
(\alpha_rG_x+e_r)
(\ddot{a}_x-1).
\end{aligned}
```

Collecting the terms involving the gross premium gives

``` math
G_x=
\frac{
(B+c)A_x
+e_0
+e_r(\ddot{a}_x-1)
}{
\ddot{a}_x
-\alpha_0
-\alpha_r(\ddot{a}_x-1)
}.
```

The denominator represents the expected present value of unit gross
premium payments remaining after premium-related expenses.

A positive denominator is necessary for a positive finite equivalence
premium when the numerator is positive.

### Direct Calculation

We first calculate the relevant insurance and annuity values.

``` r

A <- Ax(
  x = x,
  i = i,
  tbl = lt
)

adot <- adotx(
  x = x,
  i = i,
  tbl = lt
)
```

The gross premium can then be calculated directly.

``` r

G_manual <- (
  (benefit + c) * A +
    e_0 +
    e_r * (adot - 1)
) / (
  adot -
    alpha_0 -
    alpha_r * (adot - 1)
)

G_manual
#> [1] 0.01245967
```

### Calculating Gross Premiums Using mqriskR

The
[`Gx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
function calculates the annual gross premium for whole life insurance.

``` r

G <- Gx(
  x = x,
  i = i,
  benefit = benefit,
  first_premium_pct = alpha_0,
  renewal_premium_pct = alpha_r,
  first_policy_exp = e_0,
  renewal_policy_exp = e_r,
  settlement_exp = c,
  tbl = lt
)

G
#> [1] 0.01245967
```

We can verify the result against the direct calculation.

``` r

all.equal(
  G,
  G_manual
)
#> [1] TRUE
```

### Comparison with the Net Premium

The corresponding net premium is

``` math
P_x=
\frac{BA_x}{\ddot{a}_x}.
```

``` r

P <- benefit * Px(
  x = x,
  i = i,
  tbl = lt
)

P
#> [1] 0.008013182
```

The difference between the gross and net premiums is the annual expense
loading under the assumed expense structure.

``` r

expense_loading <- G - P

premium_increase <- (G - P) / P

c(
  Net_Premium = P,
  Gross_Premium = G,
  Expense_Loading = expense_loading,
  Relative_Increase = premium_increase
)
#>       Net_Premium     Gross_Premium   Expense_Loading Relative_Increase 
#>       0.008013182       0.012459666       0.004446485       0.554896260
```

The expense loading should not automatically be interpreted as profit.

Under the gross premium equivalence principle, the additional premium is
intended to cover the expected present value of expenses.

An additional profit allowance would require a premium above the gross
equivalence premium, or a different pricing objective.

## Decomposing the Gross Premium

The gross premium can be decomposed into components associated with
insurance benefits and different types of expenses.

The expected present value of gross premiums is

``` r

PV_premiums <- G * adot

PV_premiums
#> [1] 0.1928235
```

The expected present values of benefits and expenses are

``` r

PV_benefits <- benefit * A

PV_initial_commission <- alpha_0 * G

PV_initial_fixed <- e_0

PV_renewal_commission <-
  alpha_r * G * (adot - 1)

PV_renewal_fixed <-
  e_r * (adot - 1)

PV_settlement <- c * A
```

We summarize the components.

``` r

premium_components <- data.frame(
  Component = c(
    "Insurance Benefits",
    "Initial Premium Expenses",
    "Initial Fixed Expenses",
    "Renewal Premium Expenses",
    "Renewal Fixed Expenses",
    "Settlement Expenses"
  ),

  Present_Value = c(
    PV_benefits,
    PV_initial_commission,
    PV_initial_fixed,
    PV_renewal_commission,
    PV_renewal_fixed,
    PV_settlement
  )
)

premium_components$Proportion <-
  premium_components$Present_Value /
  PV_premiums

premium_components$Annual_Equivalent <-
  premium_components$Present_Value /
  adot

knitr::kable(
  premium_components,
  digits = 6
)
```

| Component                | Present_Value | Proportion | Annual_Equivalent |
|:-------------------------|--------------:|-----------:|------------------:|
| Insurance Benefits       |      0.124011 |   0.643130 |          0.008013 |
| Initial Premium Expenses |      0.009345 |   0.048463 |          0.000604 |
| Initial Fixed Expenses   |      0.010000 |   0.051861 |          0.000646 |
| Renewal Premium Expenses |      0.018036 |   0.093538 |          0.001165 |
| Renewal Fixed Expenses   |      0.028952 |   0.150146 |          0.001871 |
| Settlement Expenses      |      0.002480 |   0.012863 |          0.000160 |

The sum of the benefit and expense components equals the expected
present value of gross premiums.

``` r

all.equal(
  sum(premium_components$Present_Value),
  PV_premiums
)
#> [1] TRUE
```

Similarly, the annual equivalent components sum to the gross premium.

``` r

all.equal(
  sum(premium_components$Annual_Equivalent),
  G
)
#> [1] TRUE
```

### Visualizing the Gross Premium Components

``` r

ggplot(
  premium_components,
  aes(
    x = reorder(Component, Annual_Equivalent),
    y = Annual_Equivalent,
    fill = Component
  )
) +
  geom_col(
    width = 0.7,
    show.legend = FALSE
  ) +
  coord_flip() +
  labs(
    title = "Components of the Annual Gross Premium",
    subtitle = "Whole life insurance issued at age 40",
    x = NULL,
    y = "Annual Equivalent Amount"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-16-1.png)

This decomposition provides insight into how the gross premium is
allocated among insurance benefits and expenses.

It also illustrates that expenses incurred at different times can be
expressed as equivalent annual premium amounts.

### Benefit and Expense Proportions

We can also group the gross premium into two broad components: insurance
benefits and expenses.

``` r

premium_allocation <- data.frame(
  Component = c(
    "Insurance Benefits",
    "Expenses"
  ),

  Amount = c(
    P,
    G - P
  )
)

premium_allocation$Proportion <-
  premium_allocation$Amount / G

knitr::kable(
  premium_allocation,
  digits = 6
)
```

| Component          |   Amount | Proportion |
|:-------------------|---------:|-----------:|
| Insurance Benefits | 0.008013 |    0.64313 |
| Expenses           | 0.004446 |    0.35687 |

``` r

ggplot(
  premium_allocation,
  aes(
    x = "Gross Premium",
    y = Amount,
    fill = Component
  )
) +
  geom_col(width = 0.5) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "Insurance Benefits" = "#2166AC",
      "Expenses" = "#D97706"
    )
  ) +
  labs(
    title = "Allocation of the Gross Premium",
    x = NULL,
    y = "Annual Premium",
    fill = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-18-1.png)

## Comparing Gross Premiums Across Issue Ages

We now investigate how issue age affects the net premium, gross premium,
and expense loading.

To avoid expense assumptions that may be inappropriate at extreme ages,
we restrict this comparison to issue ages 20 through 90.

``` r

ages <- 20:90
```

The net premiums are calculated using vectorized inputs.

``` r

net_premiums <- benefit * Px(
  x = ages,
  i = i,
  tbl = lt
)
```

The corresponding gross premiums are

``` r

gross_premiums <- Gx(
  x = ages,
  i = i,
  benefit = benefit,
  first_premium_pct = alpha_0,
  renewal_premium_pct = alpha_r,
  first_policy_exp = e_0,
  renewal_policy_exp = e_r,
  settlement_exp = c,
  tbl = lt
)
```

We summarize the results.

``` r

premium_age <- data.frame(
  x = ages,

  Net_Premium = net_premiums,

  Gross_Premium = gross_premiums
)

premium_age$Expense_Loading <-
  premium_age$Gross_Premium -
  premium_age$Net_Premium

premium_age$Relative_Loading <-
  premium_age$Expense_Loading /
  premium_age$Net_Premium

premium_age$Expense_Share <-
  premium_age$Expense_Loading /
  premium_age$Gross_Premium

head(premium_age)
#>    x Net_Premium Gross_Premium Expense_Loading Relative_Loading Expense_Share
#> 1 20 0.002749308   0.006128387     0.003379080        1.2290657     0.5513815
#> 2 21 0.002891993   0.006299343     0.003407350        1.1782012     0.5409056
#> 3 22 0.003042237   0.006479395     0.003437158        1.1298126     0.5304751
#> 4 23 0.003202396   0.006671374     0.003468978        1.0832443     0.5199795
#> 5 24 0.003371964   0.006874681     0.003502717        1.0387768     0.5095098
#> 6 25 0.003552230   0.007090873     0.003538643        0.9961752     0.4990420
```

### Net and Gross Premiums by Issue Age

``` r

premium_age_long <- rbind(

  data.frame(
    x = ages,
    Premium_Type = "Net Premium",
    Premium = net_premiums
  ),

  data.frame(
    x = ages,
    Premium_Type = "Gross Premium",
    Premium = gross_premiums
  )
)

ggplot(
  premium_age_long,
  aes(
    x = x,
    y = Premium,
    color = Premium_Type
  )
) +
  geom_line(linewidth = 1) +
  scale_color_manual(
    values = c(
      "Net Premium" = "#2166AC",
      "Gross Premium" = "#B2182B"
    )
  ) +
  labs(
    title = "Net and Gross Premiums by Issue Age",
    subtitle = "Whole life insurance; interest rate = 6%",
    x = "Issue Age",
    y = "Annual Premium per Unit Benefit",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-23-1.png)

Both net and gross premiums depend on the expected timing of insurance
benefits and premium payments.

Gross premiums additionally reflect the timing and amount of expected
expenses.

### Absolute Expense Loading

``` r

ggplot(
  premium_age,
  aes(
    x = x,
    y = Expense_Loading
  )
) +
  geom_line(
    linewidth = 1,
    color = "#D97706"
  ) +
  labs(
    title = "Annual Expense Loading by Issue Age",
    x = "Issue Age",
    y = "Gross Premium Less Net Premium"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-24-1.png)

### Relative Expense Loading

``` r

ggplot(
  premium_age,
  aes(
    x = x,
    y = Relative_Loading
  )
) +
  geom_line(
    linewidth = 1,
    color = "#D97706"
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Relative Expense Loading by Issue Age",
    x = "Issue Age",
    y = "Expense Loading Relative to Net Premium"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-25-1.png)

The absolute expense loading and relative expense loading provide
different perspectives.

A policy may have a relatively small expense loading in monetary terms
but a substantial expense loading relative to its net premium.

Fixed expenses are particularly important when the underlying net
premium is small.

### Comparing Selected Issue Ages

``` r

knitr::kable(
  premium_age[
    premium_age$x %in% c(
      20, 40, 60, 80
    ),
  ],
  digits = 6
)
```

|  | x | Net_Premium | Gross_Premium | Expense_Loading | Relative_Loading | Expense_Share |
|:---|---:|---:|---:|---:|---:|---:|
| 1 | 20 | 0.002749 | 0.006128 | 0.003379 | 1.229066 | 0.551382 |
| 21 | 40 | 0.008013 | 0.012460 | 0.004446 | 0.554896 | 0.356870 |
| 41 | 60 | 0.024721 | 0.032894 | 0.008173 | 0.330622 | 0.248471 |
| 61 | 80 | 0.085267 | 0.111548 | 0.026282 | 0.308229 | 0.235608 |

## Sensitivity of Gross Premiums to Expenses

The gross premium formula provides a framework for examining the effect
of alternative expense assumptions.

In the following examples, we vary one expense assumption at a time
while holding all other assumptions fixed.

### Initial Premium-Related Expenses

We consider initial premium-related expense rates ranging from 0% to
100% of the first premium.

``` r

initial_rates <- seq(
  0, 1, by = 0.05
)

initial_sensitivity <- data.frame(
  Expense_Rate = initial_rates,

  Gross_Premium = vapply(
    initial_rates,

    function(rate) {

      Gx(
        x = x,
        i = i,
        benefit = benefit,
        first_premium_pct = rate,
        renewal_premium_pct = alpha_r,
        first_policy_exp = e_0,
        renewal_policy_exp = e_r,
        settlement_exp = c,
        tbl = lt
      )
    },

    numeric(1)
  )
)
```

``` r

ggplot(
  initial_sensitivity,
  aes(
    x = Expense_Rate,
    y = Gross_Premium
  )
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  geom_vline(
    xintercept = alpha_0,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Gross Premium Sensitivity to Initial Commissions",
    x = "Initial Premium-Related Expense Rate",
    y = "Annual Gross Premium"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-28-1.png)

An increase in initial premium-related expenses reduces the portion of
the first premium available to finance benefits and other expenses.

Consequently, the gross equivalence premium increases.

### Renewal Premium-Related Expenses

We next vary the renewal premium-related expense rate.

``` r

renewal_rates <- seq(
  0, 0.30, by = 0.01
)

renewal_sensitivity <- data.frame(
  Expense_Rate = renewal_rates,

  Gross_Premium = vapply(
    renewal_rates,

    function(rate) {

      Gx(
        x = x,
        i = i,
        benefit = benefit,
        first_premium_pct = alpha_0,
        renewal_premium_pct = rate,
        first_policy_exp = e_0,
        renewal_policy_exp = e_r,
        settlement_exp = c,
        tbl = lt
      )
    },

    numeric(1)
  )
)
```

``` r

ggplot(
  renewal_sensitivity,
  aes(
    x = Expense_Rate,
    y = Gross_Premium
  )
) +
  geom_line(
    linewidth = 1,
    color = "#B2182B"
  ) +
  geom_vline(
    xintercept = alpha_r,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Gross Premium Sensitivity to Renewal Expenses",
    x = "Renewal Premium-Related Expense Rate",
    y = "Annual Gross Premium"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-30-1.png)

Unlike initial expenses, renewal expenses may be incurred repeatedly
throughout the lifetime of the contract.

Their impact therefore depends on the expected duration of future
premium payments.

### Fixed Policy Expenses

Fixed policy expenses enter the numerator of the gross premium formula.

Holding premium-related expense rates constant, the gross premium is a
linear function of the initial fixed expense, renewal fixed expense, and
settlement expense.

We illustrate this relationship by varying the renewal fixed expense.

``` r

fixed_expenses <- seq(
  0, 0.01, by = 0.0005
)

fixed_sensitivity <- data.frame(
  Renewal_Expense = fixed_expenses,

  Gross_Premium = vapply(
    fixed_expenses,

    function(expense) {

      Gx(
        x = x,
        i = i,
        benefit = benefit,
        first_premium_pct = alpha_0,
        renewal_premium_pct = alpha_r,
        first_policy_exp = e_0,
        renewal_policy_exp = expense,
        settlement_exp = c,
        tbl = lt
      )
    },

    numeric(1)
  )
)
```

``` r

ggplot(
  fixed_sensitivity,
  aes(
    x = Renewal_Expense,
    y = Gross_Premium
  )
) +
  geom_line(
    linewidth = 1,
    color = "#0D9488"
  ) +
  geom_vline(
    xintercept = e_r,
    linetype = "dashed",
    color = "gray50"
  ) +
  labs(
    title = "Gross Premium Sensitivity to Fixed Renewal Expenses",
    x = "Annual Fixed Renewal Expense",
    y = "Annual Gross Premium"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-32-1.png)

### Joint Sensitivity to Initial and Renewal Expenses

Expense assumptions may also change simultaneously.

We consider combinations of initial and renewal premium-related expense
rates.

``` r

expense_grid <- expand.grid(
  Initial_Rate = seq(
    0, 1, by = 0.05
  ),

  Renewal_Rate = seq(
    0, 0.30, by = 0.01
  )
)

expense_grid$Gross_Premium <- mapply(

  function(initial, renewal) {

    Gx(
      x = x,
      i = i,
      benefit = benefit,
      first_premium_pct = initial,
      renewal_premium_pct = renewal,
      first_policy_exp = e_0,
      renewal_policy_exp = e_r,
      settlement_exp = c,
      tbl = lt
    )
  },

  expense_grid$Initial_Rate,

  expense_grid$Renewal_Rate
)
```

``` r

ggplot(
  expense_grid,
  aes(
    x = Initial_Rate,
    y = Renewal_Rate,
    fill = Gross_Premium
  )
) +
  geom_tile() +
  geom_point(
    data = data.frame(
      Initial_Rate = alpha_0,
      Renewal_Rate = alpha_r
    ),
    aes(
      x = Initial_Rate,
      y = Renewal_Rate
    ),
    inherit.aes = FALSE,
    shape = 21,
    size = 3,
    fill = "white",
    color = "black"
  ) +
  scale_fill_viridis_c() +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Joint Expense Sensitivity of Gross Premiums",
    subtitle = "White point indicates the original expense assumptions",
    x = "Initial Premium-Related Expense Rate",
    y = "Renewal Premium-Related Expense Rate",
    fill = "Gross Premium"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-34-1.png)

The heatmap illustrates how combinations of expense assumptions
influence the gross premium.

It provides a useful framework for comparing alternative commission
structures and expense scenarios.

### Analytical Expense Sensitivities

Let

``` math
D=
\ddot{a}_x-\alpha_0
-\alpha_r(\ddot{a}_x-1).
```

The partial derivatives of the gross premium with respect to the fixed
expense assumptions are

``` math
\frac{\partial G_x}{\partial e_0}
=
\frac{1}{D},
```

``` math
\frac{\partial G_x}{\partial e_r}
=
\frac{\ddot{a}_x-1}{D},
```

and

``` math
\frac{\partial G_x}{\partial c}
=
\frac{A_x}{D}.
```

The corresponding derivatives with respect to premium-related expense
rates are

``` math
\frac{\partial G_x}{\partial\alpha_0}
=
\frac{G_x}{D},
```

and

``` math
\frac{\partial G_x}{\partial\alpha_r}
=
\frac{G_x(\ddot{a}_x-1)}{D}.
```

These quantities measure the local sensitivity of the gross premium to
changes in the expense assumptions.

``` r

D <- adot -
  alpha_0 -
  alpha_r * (adot - 1)

expense_derivatives <- data.frame(
  Assumption = c(
    "Initial Fixed Expense",
    "Renewal Fixed Expense",
    "Settlement Expense",
    "Initial Premium Expense Rate",
    "Renewal Premium Expense Rate"
  ),

  Derivative = c(
    1 / D,
    (adot - 1) / D,
    A / D,
    G / D,
    G * (adot - 1) / D
  )
)

knitr::kable(
  expense_derivatives,
  digits = 6
)
```

| Assumption                   | Derivative |
|:-----------------------------|-----------:|
| Initial Fixed Expense        |   0.075311 |
| Renewal Fixed Expense        |   1.090191 |
| Settlement Expense           |   0.009339 |
| Initial Premium Expense Rate |   0.000938 |
| Renewal Premium Expense Rate |   0.013583 |

For premium-related expense rates, multiplying the derivative by 0.01
gives the approximate change in gross premium associated with a
one-percentage-point increase in the expense rate.

The derivatives for fixed expenses are measured with respect to a unit
increase in the corresponding monetary expense.

## Gross Premium Reserves

A prospective gross premium reserve is the expected present value of
future benefits and expenses less the expected present value of future
gross premiums.

Let $`{}_tV_x^G`$ denote the gross premium reserve at policy duration
$`t`$.

For $`t\geq 1`$, initial expenses have already been incurred and are
therefore excluded from the prospective valuation.

Under the expense assumptions considered in this article,

``` math
\begin{aligned}
{}_tV_x^G
={}&
(B+c)A_{x+t}\\
&+
(\alpha_rG_x+e_r)
\ddot{a}_{x+t}\\
&-
G_x\ddot{a}_{x+t}.
\end{aligned}
```

Equivalently,

``` math
{}_tV_x^G
=
(B+c)A_{x+t}
-
\left[
(1-\alpha_r)G_x-e_r
\right]
\ddot{a}_{x+t}.
```

The original gross premium is retained throughout the reserve
calculation.

### Direct Calculation

We calculate the gross premium reserve at duration 10.

``` r

A_future <- Ax(
  x = x + t,
  i = i,
  tbl = lt
)

adot_future <- adotx(
  x = x + t,
  i = i,
  tbl = lt
)
```

The expected present value of future benefits and settlement expenses is

``` r

PV_future_benefits <-
  benefit * A_future

PV_future_settlement <-
  c * A_future
```

The expected present value of future renewal expenses is

``` r

PV_future_renewal <-
  (alpha_r * G + e_r) *
  adot_future
```

The expected present value of future gross premiums is

``` r

PV_future_premiums <-
  G * adot_future
```

The gross premium reserve is

``` r

gross_reserve_manual <-
  PV_future_benefits +
  PV_future_settlement +
  PV_future_renewal -
  PV_future_premiums

gross_reserve_manual
#> [1] 0.07269018
```

### Calculating Gross Premium Reserves Using mqriskR

The
[`tVGx()`](https://aokine.github.io/mqriskR/reference/gross_premium_expense_reserves.md)
function calculates the prospective gross premium reserve for whole life
insurance.

``` r

gross_reserve <- tVGx(
  x = x,
  t = t,
  i = i,
  G = G,
  benefit = benefit,
  renewal_premium_pct = alpha_r,
  renewal_policy_exp = e_r,
  settlement_exp = c,
  tbl = lt
)

gross_reserve
#> [1] 0.07269018
```

We can verify the result against the direct calculation.

``` r

all.equal(
  gross_reserve,
  gross_reserve_manual
)
#> [1] TRUE
```

### Comparison with the Net Premium Reserve

The corresponding net premium reserve is

``` math
{}_tV_x^N
=
BA_{x+t}
-
P_x\ddot{a}_{x+t}.
```

``` r

net_reserve <- benefit * tVx(
  x = x,
  t = t,
  i = i,
  tbl = lt
)

c(
  Net_Premium_Reserve = net_reserve,
  Gross_Premium_Reserve = gross_reserve
)
#>   Net_Premium_Reserve Gross_Premium_Reserve 
#>            0.08569546            0.07269018
```

The gross premium reserve incorporates future expenses and gross
premiums, whereas the net premium reserve incorporates insurance
benefits and net premiums.

A gross premium reserve is not necessarily greater than the
corresponding net premium reserve.

The difference depends on the relationship between future expenses and
the additional premium income available to cover those expenses.

## Expense Reserves

An expense reserve can be expressed as the difference between the gross
premium reserve and the net premium reserve when both reserves are
calculated using consistent valuation assumptions.

Under this convention,

``` math
{}_tV_x^E
=
{}_tV_x^G
-
{}_tV_x^N.
```

Substituting the corresponding reserve formulas gives

``` math
\begin{aligned}
{}_tV_x^E
={}&
cA_{x+t}\\
&+
(\alpha_rG_x+e_r)
\ddot{a}_{x+t}\\
&-
(G_x-P_x)
\ddot{a}_{x+t}.
\end{aligned}
```

The expense reserve therefore represents the expected present value of
future expenses less the expected present value of future expense
loadings.

### Direct Calculation

``` r

expense_reserve <-
  gross_reserve - net_reserve

expense_reserve
#> [1] -0.01300528
```

Alternatively,

``` r

PV_future_expenses <-
  PV_future_settlement +
  PV_future_renewal

PV_future_expense_loading <-
  (G - P) * adot_future

expense_reserve_manual <-
  PV_future_expenses -
  PV_future_expense_loading

all.equal(
  expense_reserve,
  expense_reserve_manual
)
#> [1] TRUE
```

### Expense Reserve Function

The package provides the
[`tVEx()`](https://aokine.github.io/mqriskR/reference/gross_premium_expense_reserves.md)
function for expense reserve calculations.

``` r

expense_reserve_package <- tVEx(
  x = x,
  t = t,
  i = i,
  G = G,
  benefit = benefit,
  renewal_premium_pct = alpha_r,
  renewal_policy_exp = e_r,
  settlement_exp = c,
  tbl = lt
)

expense_reserve_package
#> [1] -0.01300528
```

The following comparison examines the relationship between the package
result and the expense reserve calculated above.

``` r

all.equal(
  expense_reserve_package,
  expense_reserve
)
#> [1] TRUE
```

For the remaining examples, we calculate the expense reserve directly as
the difference between the gross and net premium reserves.

### Interpreting the Expense Reserve

A positive expense reserve indicates that the expected present value of
future expenses exceeds the expected present value of future expense
loadings.

A negative expense reserve indicates that the expected present value of
future expense loadings exceeds the expected present value of future
expenses.

Negative expense reserves can arise when initial acquisition expenses
are substantial and are recovered through expense loadings collected
over subsequent policy years.

Because initial expenses have already been incurred, the remaining
expense loadings may exceed the remaining expenses.

This interpretation is based on the prospective mathematical valuation
and does not imply that negative reserves are permitted under every
applicable accounting or regulatory framework.

## Valuation Timing at Policy Issue

Initial expenses require special consideration when calculating reserves
at policy issue.

Immediately before the first premium and initial expenses, the gross
premium reserve under the equivalence principle is zero.

``` r

gross_reserve_issue <-
  (benefit + c) * A +
  alpha_0 * G +
  e_0 +
  (alpha_r * G + e_r) *
    (adot - 1) -
  G * adot

gross_reserve_issue
#> [1] 0
```

``` r

all.equal(
  gross_reserve_issue,
  0
)
#> [1] TRUE
```

Immediately after receiving the first premium, but before paying initial
expenses, the reserve is

``` math
{}_0V_x^{G,+}=G_x.
```

Immediately after receiving the first premium and paying initial
expenses, the remaining prospective reserve is

``` math
{}_0V_x^{G,++}
=
G_x-\alpha_0G_x-e_0.
```

``` r

issue_timing <- data.frame(
  Valuation_Time = c(
    "Before Initial Transactions",
    "After Receiving First Premium",
    "After Paying Initial Expenses"
  ),

  Reserve = c(
    gross_reserve_issue,
    G,
    G - alpha_0 * G - e_0
  )
)

knitr::kable(
  issue_timing,
  digits = 6
)
```

| Valuation_Time                |   Reserve |
|:------------------------------|----------:|
| Before Initial Transactions   |  0.000000 |
| After Receiving First Premium |  0.012460 |
| After Paying Initial Expenses | -0.006885 |

The three values correspond to different valuation times.

Consequently, a reserve formula that includes only renewal expenses
should not be applied at policy issue without adjusting for the initial
expense structure.

## Gross Premium Reserve Development

We now investigate how the gross premium reserve, net premium reserve,
and expense reserve develop over the lifetime of a whole life insurance
contract.

The issue age and original premiums remain fixed.

``` r

durations <- 0:(omega - x - 1)

renewal_durations <- durations[
  durations >= 1
]
```

### Net Premium Reserve Development

``` r

net_reserve_development <-
  benefit * Ax(
    x = x + durations,
    i = i,
    tbl = lt
  ) -
  P * adotx(
    x = x + durations,
    i = i,
    tbl = lt
  )
```

### Gross Premium Reserve Development

For durations greater than or equal to one, the gross premium reserve
includes future renewal and settlement expenses.

``` r

gross_reserve_development <- c(

  gross_reserve_issue,

  vapply(
    renewal_durations,

    function(tt) {

      tVGx(
        x = x,
        t = tt,
        i = i,
        G = G,
        benefit = benefit,
        renewal_premium_pct = alpha_r,
        renewal_policy_exp = e_r,
        settlement_exp = c,
        tbl = lt
      )
    },

    numeric(1)
  )
)
```

The expense reserves are

``` r

expense_reserve_development <-
  gross_reserve_development -
  net_reserve_development
```

We summarize the three reserve measures.

``` r

reserve_development <- data.frame(
  t = durations,

  Attained_Age = x + durations,

  Net_Reserve =
    net_reserve_development,

  Gross_Reserve =
    gross_reserve_development,

  Expense_Reserve =
    expense_reserve_development
)

head(reserve_development)
#>   t Attained_Age  Net_Reserve Gross_Reserve Expense_Reserve
#> 1 0           40 1.387779e-17   0.000000000   -1.387779e-17
#> 2 1           41 7.081848e-03  -0.008761289   -1.584314e-02
#> 3 2           42 1.449545e-02  -0.001080070   -1.557552e-02
#> 4 3           43 2.223201e-02   0.006935773   -1.529623e-02
#> 5 4           44 3.031301e-02   0.015308486   -1.500452e-02
#> 6 5           45 3.873138e-02   0.024030752   -1.470063e-02
```

### Comparing Net and Gross Reserve Development

``` r

reserve_long <- rbind(

  data.frame(
    t = durations,
    Reserve_Type = "Net Premium Reserve",
    Reserve = net_reserve_development
  ),

  data.frame(
    t = durations,
    Reserve_Type = "Gross Premium Reserve",
    Reserve = gross_reserve_development
  )
)

ggplot(
  reserve_long,
  aes(
    x = t,
    y = Reserve,
    color = Reserve_Type
  )
) +
  geom_line(linewidth = 1) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_color_manual(
    values = c(
      "Net Premium Reserve" = "#2166AC",
      "Gross Premium Reserve" = "#B2182B"
    )
  ) +
  labs(
    title = "Net and Gross Premium Reserve Development",
    subtitle = "Whole life insurance issued at age 40",
    x = "Policy Duration (Years)",
    y = "Prospective Reserve",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-56-1.png)

### Expense Reserve Development

``` r

ggplot(
  reserve_development,
  aes(
    x = t,
    y = Expense_Reserve
  )
) +
  geom_line(
    linewidth = 1,
    color = "#D97706"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  labs(
    title = "Expense Reserve Development",
    subtitle = "Gross premium reserve less net premium reserve",
    x = "Policy Duration (Years)",
    y = "Expense Reserve"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-57-1.png)

The expense reserve reflects the changing relationship between future
expenses and future expense loadings.

Its development depends on the timing of expenses, premium payments,
mortality, and interest.

### Identifying the Minimum Expense Reserve

``` r

minimum_expense_row <- which.min(
  reserve_development$Expense_Reserve
)

reserve_development[
  minimum_expense_row,
]
#>   t Attained_Age Net_Reserve Gross_Reserve Expense_Reserve
#> 2 1           41 0.007081848  -0.008761289     -0.01584314
```

The minimum expense reserve identifies the duration at which the
expected present value of future expense loadings exceeds future
expenses by the greatest amount, if the minimum is negative.

## Comparing Gross Premium Reserves Across Issue Ages

The previous analysis holds the issue age fixed and varies the policy
duration.

We now hold the policy duration fixed at 10 years and compare policies
issued at different ages.

``` r

x_res <- ages[
  ages + t < omega
]
```

The original net and gross premiums are calculated separately for each
issue age.

``` r

P_age <- benefit * Px(
  x = x_res,
  i = i,
  tbl = lt
)

G_age <- Gx(
  x = x_res,
  i = i,
  benefit = benefit,
  first_premium_pct = alpha_0,
  renewal_premium_pct = alpha_r,
  first_policy_exp = e_0,
  renewal_policy_exp = e_r,
  settlement_exp = c,
  tbl = lt
)
```

The net and gross premium reserves are

``` r

net_reserve_age <- benefit * tVx(
  x = x_res,
  t = t,
  i = i,
  tbl = lt
)

gross_reserve_age <- tVGx(
  x = x_res,
  t = t,
  i = i,
  G = G_age,
  benefit = benefit,
  renewal_premium_pct = alpha_r,
  renewal_policy_exp = e_r,
  settlement_exp = c,
  tbl = lt
)
```

The expense reserves are calculated from their difference.

``` r

expense_reserve_age <-
  gross_reserve_age -
  net_reserve_age

reserve_age <- data.frame(
  x = x_res,

  Attained_Age = x_res + t,

  Net_Premium = P_age,

  Gross_Premium = G_age,

  Net_Reserve = net_reserve_age,

  Gross_Reserve = gross_reserve_age,

  Expense_Reserve = expense_reserve_age
)

head(reserve_age)
#>    x Attained_Age Net_Premium Gross_Premium Net_Reserve Gross_Reserve
#> 1 20           30 0.002749308   0.006128387  0.03080981    0.01981176
#> 2 21           31 0.002891993   0.006299343  0.03252372    0.02147298
#> 3 22           32 0.003042237   0.006479395  0.03433124    0.02322549
#> 4 23           33 0.003202396   0.006671374  0.03621966    0.02505449
#> 5 24           34 0.003371964   0.006874681  0.03820496    0.02697688
#> 6 25           35 0.003552230   0.007090873  0.04028471    0.02898929
#>   Expense_Reserve
#> 1     -0.01099805
#> 2     -0.01105074
#> 3     -0.01110574
#> 4     -0.01116518
#> 5     -0.01122808
#> 6     -0.01129542
```

### Net and Gross Reserves by Issue Age

``` r

reserve_age_long <- rbind(

  data.frame(
    x = x_res,
    Reserve_Type = "Net Premium Reserve",
    Reserve = net_reserve_age
  ),

  data.frame(
    x = x_res,
    Reserve_Type = "Gross Premium Reserve",
    Reserve = gross_reserve_age
  )
)

ggplot(
  reserve_age_long,
  aes(
    x = x,
    y = Reserve,
    color = Reserve_Type
  )
) +
  geom_line(linewidth = 1) +
  scale_color_manual(
    values = c(
      "Net Premium Reserve" = "#2166AC",
      "Gross Premium Reserve" = "#B2182B"
    )
  ) +
  labs(
    title = "Net and Gross Premium Reserves by Issue Age",
    subtitle = "Policy duration = 10 years",
    x = "Issue Age",
    y = "Prospective Reserve",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-63-1.png)

### Expense Reserves by Issue Age

``` r

ggplot(
  reserve_age,
  aes(
    x = x,
    y = Expense_Reserve
  )
) +
  geom_line(
    linewidth = 1,
    color = "#D97706"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  labs(
    title = "Expense Reserves by Issue Age",
    subtitle = "Policy duration = 10 years",
    x = "Issue Age",
    y = "Expense Reserve"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-64-1.png)

Unlike reserve development over policy duration, this comparison
considers different insurance contracts with different original
premiums.

## Gross Premium Reserve Recursion

Gross premium reserves satisfy a recursion relationship similar to the
net premium reserve recursion.

For policy durations $`t\geq 1`$,

``` math
\begin{aligned}
&\left[
{}_tV_x^G+
G_x-
\alpha_rG_x-
e_r
\right](1+i)\\
&\qquad =
(B+c)q_{x+t}
+
p_{x+t}{}_{t+1}V_x^G.
\end{aligned}
```

The left-hand side represents the gross reserve plus the gross premium,
less renewal expenses, accumulated with interest.

The right-hand side represents the expected death benefit and settlement
expense, together with the expected reserve required for surviving
policyholders.

### Verifying the Recursion

``` r

gross_reserve_next <- tVGx(
  x = x,
  t = t + 1,
  i = i,
  G = G,
  benefit = benefit,
  renewal_premium_pct = alpha_r,
  renewal_policy_exp = e_r,
  settlement_exp = c,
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

The two sides of the recursion are

``` r

lhs <- (
  gross_reserve +
    G -
    alpha_r * G -
    e_r
) * (1 + i)

rhs <-
  (benefit + c) * q_attained +
  p_attained * gross_reserve_next

c(
  Left_Hand_Side = lhs,
  Right_Hand_Side = rhs
)
#>  Left_Hand_Side Right_Hand_Side 
#>      0.08681811      0.08681811
```

``` r

all.equal(
  lhs,
  rhs
)
#> [1] TRUE
```

### First-Year Reserve Recursion

During the first policy year, initial expenses replace renewal expenses.

The recursion becomes

``` math
\begin{aligned}
&\left[
{}_0V_x^G+
G_x-
\alpha_0G_x-
e_0
\right](1+i)\\
&\qquad =
(B+c)q_x+
p_x{}_1V_x^G.
\end{aligned}
```

Under the equivalence principle,

``` math
{}_0V_x^G=0.
```

The first-year reserve can therefore be calculated as

``` r

q_issue <- qx_tab(
  lt,
  x = x
)

p_issue <- npx(
  lt,
  x = x,
  n = 1
)

gross_reserve_year1 <- (
  (G - alpha_0 * G - e_0) *
    (1 + i) -
    (benefit + c) * q_issue
) / p_issue

gross_reserve_year1
#> [1] -0.008761289
```

We compare this result with the prospective reserve.

``` r

all.equal(
  gross_reserve_year1,

  tVGx(
    x = x,
    t = 1,
    i = i,
    G = G,
    benefit = benefit,
    renewal_premium_pct = alpha_r,
    renewal_policy_exp = e_r,
    settlement_exp = c,
    tbl = lt
  )
)
#> [1] TRUE
```

### Computing Gross Reserves Recursively

We can calculate successive gross premium reserves using the appropriate
expense assumptions for each policy year.

``` r

max_duration <- 30

gross_recursive <- numeric(
  max_duration + 1
)

gross_recursive[1] <- 0

for (tt in 0:(max_duration - 1)) {

  expense <- if (tt == 0) {

    alpha_0 * G + e_0

  } else {

    alpha_r * G + e_r
  }

  q <- qx_tab(
    lt,
    x = x + tt
  )

  p <- npx(
    lt,
    x = x + tt,
    n = 1
  )

  gross_recursive[tt + 2] <- (
    (
      gross_recursive[tt + 1] +
        G -
        expense
    ) * (1 + i) -
      (benefit + c) * q
  ) / p
}
```

We verify the recursively calculated reserves against the prospective
reserves.

``` r

all.equal(
  gross_recursive,

  reserve_development$Gross_Reserve[
    reserve_development$t <= max_duration
  ]
)
#> [1] TRUE
```

This recursion illustrates the relationship between premium income,
expenses, benefit payments, and reserve accumulation.

## Gross Loss Random Variables

The previous articles considered loss random variables incorporating
insurance benefits and net premiums.

We now extend the loss random variable to include expenses and gross
premiums.

Let $`Z_x`$ denote the present value of a unit whole life insurance
benefit and let $`Y_x`$ denote the present value of a unit whole life
annuity-due.

The gross loss random variable at policy issue is

``` math
\begin{aligned}
L_0^G
={}&
(B+c)Z_x+
\alpha_0G_x+e_0\\
&+
(\alpha_rG_x+e_r)(Y_x-1)
-
G_xY_x.
\end{aligned}
```

Define

``` math
H=(1-\alpha_r)G_x-e_r
```

and

``` math
C=(\alpha_0-\alpha_r)G_x
+e_0-e_r.
```

The gross loss random variable can then be written as

``` math
L_0^G=(B+c)Z_x-HY_x+C.
```

The quantity $`H`$ represents the renewal premium remaining after
renewal expenses.

The quantity $`C`$ adjusts for the difference between initial and
renewal expenses.

### Expected Gross Loss at Issue

The expected gross loss is

``` math
\operatorname{E}[L_0^G]
=
(B+c)A_x-H\ddot{a}_x+C.
```

``` r

H <- (1 - alpha_r) * G - e_r

C <- (alpha_0 - alpha_r) * G +
  e_0 - e_r

mean_gross_loss_issue <-
  (benefit + c) * A -
  H * adot +
  C

mean_gross_loss_issue
#> [1] -1.387779e-17
```

Under the gross premium equivalence principle, the expected gross loss
at issue is zero.

``` r

all.equal(
  mean_gross_loss_issue,
  0
)
#> [1] TRUE
```

### Variance of Gross Loss at Issue

The whole life insurance and annuity-due random variables satisfy

``` math
Y_x=\frac{1-Z_x}{d}.
```

Consequently,

``` math
L_0^G
=
\left(B+c+\frac{H}{d}\right)Z_x
-\frac{H}{d}+C.
```

The variance is therefore

``` math
\operatorname{Var}(L_0^G)
=
\left(B+c+\frac{H}{d}\right)^2
\operatorname{Var}(Z_x).
```

``` r

var_gross_loss_issue <-
  (benefit + c + H / d)^2 *
  var_Ax(
    x = x,
    i = i,
    tbl = lt
  )

var_gross_loss_issue
#> [1] 0.02215043
```

The initial expense adjustment $`C`$ is deterministic under the assumed
expense model.

It affects the expected gross loss but does not directly contribute to
its variance.

However, initial expenses also influence the gross premium and therefore
may indirectly affect the variance.

### Comparing Net and Gross Loss at Issue

The corresponding net loss random variable is

``` math
L_0^N=BZ_x-P_xY_x.
```

Its variance is

``` math
\operatorname{Var}(L_0^N)
=
\left(B+\frac{P_x}{d}\right)^2
\operatorname{Var}(Z_x).
```

``` r

var_net_loss_issue <-
  (benefit + P / d)^2 *
  var_Ax(
    x = x,
    i = i,
    tbl = lt
  )

loss_issue_comparison <- data.frame(
  Loss_Type = c(
    "Net Loss",
    "Gross Loss"
  ),

  Expected_Loss = c(
    benefit * A - P * adot,
    mean_gross_loss_issue
  ),

  Variance = c(
    var_net_loss_issue,
    var_gross_loss_issue
  )
)

loss_issue_comparison$SD <- sqrt(
  pmax(
    0,
    loss_issue_comparison$Variance
  )
)

knitr::kable(
  loss_issue_comparison,
  digits = 6
)
```

| Loss_Type  | Expected_Loss | Variance |       SD |
|:-----------|--------------:|---------:|---------:|
| Net Loss   |             0 | 0.020634 | 0.143645 |
| Gross Loss |             0 | 0.022150 | 0.148830 |

Both loss random variables have an expected value of zero under their
respective equivalence premiums.

However, their variances need not be equal.

## Gross Future Loss Random Variables

At policy duration $`t\geq 1`$, initial expenses have already been
incurred.

The gross future loss random variable is

``` math
\begin{aligned}
L_t^G
={}&
(B+c)Z_{x+t}\\
&+
(\alpha_rG_x+e_r)Y_{x+t}
-
G_xY_{x+t}.
\end{aligned}
```

Using the quantity $`H`$ defined previously,

``` math
L_t^G
=
(B+c)Z_{x+t}
-
HY_{x+t}.
```

### Expected Gross Future Loss

The expected gross future loss is

``` math
\operatorname{E}[L_t^G]
=
(B+c)A_{x+t}
-
H\ddot{a}_{x+t}.
```

``` r

mean_gross_future_loss <-
  (benefit + c) * A_future -
  H * adot_future

mean_gross_future_loss
#> [1] 0.07269018
```

The expected gross future loss equals the prospective gross premium
reserve.

``` r

all.equal(
  mean_gross_future_loss,
  gross_reserve
)
#> [1] TRUE
```

### Variance of Gross Future Loss

Using the whole life insurance-annuity relationship,

``` math
L_t^G
=
\left(B+c+\frac{H}{d}\right)
Z_{x+t}
-
\frac{H}{d}.
```

Therefore,

``` math
\operatorname{Var}(L_t^G)
=
\left(B+c+\frac{H}{d}\right)^2
\operatorname{Var}(Z_{x+t}).
```

``` r

var_gross_future_loss <-
  (benefit + c + H / d)^2 *
  var_Ax(
    x = x + t,
    i = i,
    tbl = lt
  )

sd_gross_future_loss <- sqrt(
  max(0, var_gross_future_loss)
)

c(
  Gross_Premium_Reserve = gross_reserve,
  Expected_Gross_Future_Loss = mean_gross_future_loss,
  Variance = var_gross_future_loss,
  SD = sd_gross_future_loss
)
#>      Gross_Premium_Reserve Expected_Gross_Future_Loss 
#>                 0.07269018                 0.07269018 
#>                   Variance                         SD 
#>                 0.03701755                 0.19239946
```

The gross premium reserve measures the expected remaining obligation.

The variance measures the uncertainty associated with that obligation
under the assumed mortality, interest, and deterministic expense
structure.

### Comparing Net and Gross Future Loss

The variance of net future loss is

``` r

var_net_future_loss <-
  (benefit + P / d)^2 *
  var_Ax(
    x = x + t,
    i = i,
    tbl = lt
  )
```

We summarize the net and gross future loss moments.

``` r

future_loss_comparison <- data.frame(
  Loss_Type = c(
    "Net Future Loss",
    "Gross Future Loss"
  ),

  Expected_Loss = c(
    net_reserve,
    gross_reserve
  ),

  Variance = c(
    var_net_future_loss,
    var_gross_future_loss
  )
)

future_loss_comparison$SD <- sqrt(
  pmax(
    0,
    future_loss_comparison$Variance
  )
)

knitr::kable(
  future_loss_comparison,
  digits = 6
)
```

| Loss_Type         | Expected_Loss | Variance |       SD |
|:------------------|--------------:|---------:|---------:|
| Net Future Loss   |      0.085695 | 0.034483 | 0.185696 |
| Gross Future Loss |      0.072690 | 0.037018 | 0.192399 |

### Future Loss Variance by Policy Duration

We can calculate the gross and net future loss variances over the
lifetime of the insurance contract.

``` r

insurance_variance <- var_Ax(
  x = x + durations,
  i = i,
  tbl = lt
)

net_variance_development <-
  (benefit + P / d)^2 *
  insurance_variance

gross_variance_development <-
  (benefit + c + H / d)^2 *
  insurance_variance
```

Under the assumed deterministic initial expenses, the same variance
expression applies at issue and subsequent policy durations.

``` r

variance_long <- rbind(

  data.frame(
    t = durations,
    Loss_Type = "Net Loss",
    Variance = net_variance_development
  ),

  data.frame(
    t = durations,
    Loss_Type = "Gross Loss",
    Variance = gross_variance_development
  )
)

ggplot(
  variance_long,
  aes(
    x = t,
    y = Variance,
    color = Loss_Type
  )
) +
  geom_line(linewidth = 1) +
  scale_color_manual(
    values = c(
      "Net Loss" = "#2166AC",
      "Gross Loss" = "#B2182B"
    )
  ) +
  labs(
    title = "Net and Gross Future Loss Variances",
    subtitle = "Whole life insurance issued at age 40",
    x = "Policy Duration (Years)",
    y = "Variance of Future Loss",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-82-1.png)

These variances reflect uncertainty in future lifetime.

Additional uncertainty arising from stochastic expenses, interest rates,
policy lapses, or other risk factors is not included in this model.

## Distribution of Gross Future Loss

Using the life table, we can construct the complete conditional
distribution of gross future loss.

Given survival to duration $`t`$, the probability of death during the
$`(k+1)`$th subsequent year is

``` math
\Pr(K_{x+t}=k)
=
\frac{d_{x+t+k}}{\ell_{x+t}}.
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

The insurance and annuity present value random variables are

``` r

Z_future <- v^(k_future + 1)

Y_future <- (
  1 - v^(k_future + 1)
) / d
```

The net and gross future losses are

``` r

net_loss_future <-
  benefit * Z_future -
  P * Y_future

gross_loss_future <-
  (benefit + c) * Z_future -
  H * Y_future
```

We construct the corresponding conditional distribution.

``` r

future_loss_distribution <- data.frame(
  k = k_future,

  Probability = prob_future,

  Net_Loss = net_loss_future,

  Gross_Loss = gross_loss_future
)

head(future_loss_distribution)
#>   k Probability  Net_Loss Gross_Loss
#> 1 0 0.003560443 0.9353830  0.9530505
#> 2 1 0.003918594 0.8744237  0.8898905
#> 3 2 0.004308347 0.8169148  0.8303056
#> 4 3 0.004698100 0.7626612  0.7740935
#> 5 4 0.005119454 0.7114785  0.7210632
#> 6 5 0.005540808 0.6631929  0.6710346
```

### Verifying Gross Future Loss Moments

``` r

mean_gross_direct <- sum(
  gross_loss_future * prob_future
)

var_gross_direct <- sum(
  (
    gross_loss_future -
      mean_gross_direct
  )^2 * prob_future
)

all.equal(
  mean_gross_direct,
  gross_reserve
)
#> [1] TRUE

all.equal(
  var_gross_direct,
  var_gross_future_loss
)
#> [1] TRUE
```

### Visualizing the Gross Future Loss Distribution

``` r

ggplot(
  future_loss_distribution,
  aes(
    x = Gross_Loss,
    y = Probability
  )
) +
  geom_segment(
    aes(
      xend = Gross_Loss,
      y = 0,
      yend = Probability
    ),
    linewidth = 0.5,
    color = "#B2182B"
  ) +
  geom_point(
    size = 1,
    color = "#B2182B"
  ) +
  geom_vline(
    xintercept = gross_reserve,
    linetype = "dashed",
    color = "gray40"
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Conditional Distribution of Gross Future Loss",
    subtitle = "Dashed line indicates the gross premium reserve",
    x = "Present Value of Gross Future Loss",
    y = "Probability"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-88-1.png)

### Comparing Net and Gross Loss Distributions

``` r

loss_distribution_long <- rbind(

  data.frame(
    Loss_Type = "Net Future Loss",
    Loss = net_loss_future,
    Probability = prob_future
  ),

  data.frame(
    Loss_Type = "Gross Future Loss",
    Loss = gross_loss_future,
    Probability = prob_future
  )
)

ggplot(
  loss_distribution_long,
  aes(
    x = Loss,
    y = Probability,
    color = Loss_Type
  )
) +
  geom_segment(
    aes(
      xend = Loss,
      y = 0,
      yend = Probability
    ),
    linewidth = 0.5
  ) +
  facet_wrap(
    ~ Loss_Type,
    ncol = 1
  ) +
  scale_color_manual(
    values = c(
      "Net Future Loss" = "#2166AC",
      "Gross Future Loss" = "#B2182B"
    )
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Net and Gross Future Loss Distributions",
    x = "Present Value of Future Loss",
    y = "Probability"
  ) +
  theme(
    legend.position = "none"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-89-1.png)

### Probability of Exceeding the Gross Premium Reserve

We calculate the probability that the realized discounted gross future
loss exceeds the gross premium reserve.

``` r

prob_exceed_gross_reserve <- sum(
  prob_future[
    gross_loss_future > gross_reserve
  ]
)

prob_exceed_gross_reserve
#> [1] 0.3177854
```

The expected positive excess above the reserve is

``` r

expected_excess_gross <- sum(
  pmax(
    gross_loss_future -
      gross_reserve,
    0
  ) * prob_future
)

expected_excess_gross
#> [1] 0.06847692
```

These quantities provide additional information about the uncertainty
associated with the remaining financial obligation.

They are based on the lifetime present value of future loss and should
not be interpreted directly as regulatory solvency requirements.

## Gross Premiums with Profit Loading

The gross equivalence premium covers the expected present value of
benefits and expenses.

Under the assumed model, the expected gross loss at issue is zero.

An insurer may require an additional premium allowance to achieve a
positive expected present value of profit.

Suppose the charged premium is

``` math
G_\theta=(1+\theta)G_x,
```

where $`\theta`$ denotes an additional proportional premium loading.

Because some expenses are proportional to premiums, increasing the gross
premium also increases the expected present value of those expenses.

### Expected Profit at Issue

The expected gross loss under an arbitrary charged premium $`G_\theta`$
is

``` math
\begin{aligned}
\operatorname{E}[L_0^G(G_\theta)]
={}&
(B+c)A_x+e_0\\
&+
e_r(\ddot{a}_x-1)\\
&-
G_\theta D,
\end{aligned}
```

where

``` math
D=
\ddot{a}_x-\alpha_0
-\alpha_r(\ddot{a}_x-1).
```

Since $`G_x`$ satisfies the equivalence principle,

``` math
\operatorname{E}[L_0^G(G_\theta)]
=
-\theta G_xD.
```

The expected present value of profit is therefore

``` math
\operatorname{E}[\Pi_0]
=
\theta G_xD.
```

### Example: Additional 10% Premium Loading

``` r

theta <- 0.10

G_loaded <- (1 + theta) * G

H_loaded <-
  (1 - alpha_r) * G_loaded - e_r

C_loaded <-
  (alpha_0 - alpha_r) * G_loaded +
  e_0 - e_r

mean_loaded_loss <-
  (benefit + c) * A -
  H_loaded * adot +
  C_loaded

expected_profit <- -mean_loaded_loss

c(
  Gross_Equivalence_Premium = G,
  Charged_Premium = G_loaded,
  Expected_Loss = mean_loaded_loss,
  Expected_Profit = expected_profit
)
#> Gross_Equivalence_Premium           Charged_Premium             Expected_Loss 
#>                0.01245967                0.01370563               -0.01654424 
#>           Expected_Profit 
#>                0.01654424
```

We verify the expected profit formula.

``` r

all.equal(
  expected_profit,
  theta * G * D
)
#> [1] TRUE
```

A 10% increase in the gross premium does not imply a 10% profit margin.

Some of the additional premium is allocated to premium-related expenses.

### Expected Profit and Loss Variance

We consider additional premium loadings ranging from 0% to 30%.

``` r

loading_levels <- seq(
  0, 0.30, by = 0.01
)

profit_sensitivity <- data.frame(
  Loading = loading_levels,

  Charged_Premium =
    (1 + loading_levels) * G,

  Expected_Profit =
    loading_levels * G * D
)

profit_sensitivity$H <-
  (1 - alpha_r) *
  profit_sensitivity$Charged_Premium -
  e_r

profit_sensitivity$Variance <-
  (
    benefit + c +
      profit_sensitivity$H / d
  )^2 *
  var_Ax(
    x = x,
    i = i,
    tbl = lt
  )

profit_sensitivity$SD <- sqrt(
  pmax(
    0,
    profit_sensitivity$Variance
  )
)
```

``` r

ggplot(
  profit_sensitivity,
  aes(
    x = Loading,
    y = Expected_Profit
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
    title = "Expected Profit Under Alternative Premium Loadings",
    x = "Additional Gross Premium Loading",
    y = "Expected Present Value of Profit"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-95-1.png)

``` r

ggplot(
  profit_sensitivity,
  aes(
    x = Loading,
    y = Variance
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
    title = "Gross Loss Variance Under Alternative Premium Loadings",
    x = "Additional Gross Premium Loading",
    y = "Variance of Gross Loss"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-96-1.png)

Increasing the premium can increase expected profit while also
increasing the variance of the loss random variable.

The increase in variance does not necessarily indicate an increase in
adverse financial outcomes.

When premium-related expense rates are less than one, and all other
assumptions remain unchanged, a higher premium improves the loss outcome
for each possible future lifetime.

### Probability of a Positive Gross Loss

We can examine how additional premium loading affects the probability of
a positive gross loss at policy issue.

``` r

k_issue <- 0:(omega - x - 1)

prob_issue <- dx(
  lt,
  x = x + k_issue
) /
  lx(
    lt,
    x = x
  )

Z_issue <- v^(k_issue + 1)

Y_issue <- (
  1 - v^(k_issue + 1)
) / d
```

For each charged premium, we calculate the corresponding gross loss
distribution.

``` r

profit_sensitivity$Probability_Loss <-
  vapply(

    profit_sensitivity$Charged_Premium,

    function(premium) {

      H_premium <-
        (1 - alpha_r) * premium -
        e_r

      C_premium <-
        (alpha_0 - alpha_r) *
        premium +
        e_0 - e_r

      loss <-
        (benefit + c) * Z_issue -
        H_premium * Y_issue +
        C_premium

      sum(
        prob_issue[loss > 0]
      )
    },

    numeric(1)
  )
```

``` r

ggplot(
  profit_sensitivity,
  aes(
    x = Loading,
    y = Probability_Loss
  )
) +
  geom_step(
    linewidth = 1,
    color = "#0D9488"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Probability of Loss Under Alternative Premium Loadings",
    x = "Additional Gross Premium Loading",
    y = "Probability of Positive Gross Loss"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-99-1.png)

The probability of a positive gross loss is a complementary risk measure
to the variance.

Although the variance may increase as the charged premium increases, the
probability of a positive loss cannot increase under the assumed expense
structure.

### Expected Positive Gross Loss

Another useful risk measure is the expected positive part of the gross
loss random variable.

``` math
\operatorname{E}[(L_0^G)^+].
```

``` r

profit_sensitivity$Expected_Positive_Loss <-
  vapply(

    profit_sensitivity$Charged_Premium,

    function(premium) {

      H_premium <-
        (1 - alpha_r) * premium -
        e_r

      C_premium <-
        (alpha_0 - alpha_r) *
        premium +
        e_0 - e_r

      loss <-
        (benefit + c) * Z_issue -
        H_premium * Y_issue +
        C_premium

      sum(
        pmax(loss, 0) *
          prob_issue
      )
    },

    numeric(1)
  )
```

``` r

ggplot(
  profit_sensitivity,
  aes(
    x = Loading,
    y = Expected_Positive_Loss
  )
) +
  geom_line(
    linewidth = 1,
    color = "#D97706"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Expected Positive Gross Loss",
    x = "Additional Gross Premium Loading",
    y = "Expected Positive Loss"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-101-1.png)

Expected positive loss accounts for both the probability and magnitude
of adverse loss outcomes.

Together, expected profit, loss variance, probability of loss, and
expected positive loss provide complementary perspectives on insurance
pricing risk.

## Expense Sensitivity of Gross Premium Reserves

Expense assumptions used at policy issue may differ from the expense
assumptions used in subsequent reserve valuations.

For an existing insurance contract, the contractual gross premium
remains fixed.

Changes in expected future expenses therefore affect the gross premium
reserve without changing the premium charged to the policyholder.

### Alternative Renewal Expense Rates

Suppose the original gross premium was calculated using a renewal
premium-related expense rate of 10%.

We investigate gross premium reserves under alternative renewal expense
assumptions.

``` r

valuation_expense_rates <- seq(
  0, 0.30, by = 0.01
)

reserve_expense_sensitivity <- data.frame(
  Renewal_Expense_Rate =
    valuation_expense_rates,

  Gross_Reserve = vapply(

    valuation_expense_rates,

    function(rate) {

      tVGx(
        x = x,
        t = t,
        i = i,
        G = G,
        benefit = benefit,
        renewal_premium_pct = rate,
        renewal_policy_exp = e_r,
        settlement_exp = c,
        tbl = lt
      )
    },

    numeric(1)
  )
)
```

``` r

ggplot(
  reserve_expense_sensitivity,
  aes(
    x = Renewal_Expense_Rate,
    y = Gross_Reserve
  )
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  geom_vline(
    xintercept = alpha_r,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Gross Reserve Sensitivity to Renewal Expenses",
    subtitle = "Original contractual gross premium held fixed",
    x = "Valuation Renewal Expense Rate",
    y = "Gross Premium Reserve"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-103-1.png)

Holding the gross premium fixed, the sensitivity of the reserve to the
renewal premium-related expense rate is

``` math
\frac{\partial {}_tV_x^G}
{\partial\alpha_r}
=
G_x\ddot{a}_{x+t}.
```

Similarly,

``` math
\frac{\partial {}_tV_x^G}
{\partial e_r}
=
\ddot{a}_{x+t},
```

and

``` math
\frac{\partial {}_tV_x^G}
{\partial c}
=
A_{x+t}.
```

``` r

c(
  Renewal_Premium_Expense_Sensitivity =
    G * adot_future,

  Renewal_Fixed_Expense_Sensitivity =
    adot_future,

  Settlement_Expense_Sensitivity =
    A_future
)
#> Renewal_Premium_Expense_Sensitivity   Renewal_Fixed_Expense_Sensitivity 
#>                           0.1762994                          14.1496073 
#>      Settlement_Expense_Sensitivity 
#>                           0.1990788
```

These relationships quantify the impact of changes in future expense
assumptions on the remaining insurance obligation.

## Interest Rate Sensitivity of Gross Premium Reserves

We now consider alternative valuation interest rates while holding the
original gross premium and expense assumptions fixed.

``` r

valuation_rates <- seq(
  0.01, 0.10, by = 0.005
)

gross_interest_sensitivity <- data.frame(
  i = valuation_rates,

  Gross_Reserve = vapply(

    valuation_rates,

    function(rate) {

      tVGx(
        x = x,
        t = t,
        i = rate,
        G = G,
        benefit = benefit,
        renewal_premium_pct = alpha_r,
        renewal_policy_exp = e_r,
        settlement_exp = c,
        tbl = lt
      )
    },

    numeric(1)
  )
)
```

The corresponding net premium reserves are calculated while holding the
original net premium fixed.

``` r

gross_interest_sensitivity$Net_Reserve <-
  vapply(

    valuation_rates,

    function(rate) {

      benefit * Ax(
        x = x + t,
        i = rate,
        tbl = lt
      ) -
        P * adotx(
          x = x + t,
          i = rate,
          tbl = lt
        )
    },

    numeric(1)
  )

gross_interest_sensitivity$Expense_Reserve <-
  gross_interest_sensitivity$Gross_Reserve -
  gross_interest_sensitivity$Net_Reserve
```

``` r

interest_long <- rbind(

  data.frame(
    i = valuation_rates,
    Reserve_Type = "Gross Premium Reserve",
    Reserve =
      gross_interest_sensitivity$Gross_Reserve
  ),

  data.frame(
    i = valuation_rates,
    Reserve_Type = "Net Premium Reserve",
    Reserve =
      gross_interest_sensitivity$Net_Reserve
  )
)

ggplot(
  interest_long,
  aes(
    x = i,
    y = Reserve,
    color = Reserve_Type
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
  scale_color_manual(
    values = c(
      "Net Premium Reserve" = "#2166AC",
      "Gross Premium Reserve" = "#B2182B"
    )
  ) +
  labs(
    title = "Interest Rate Sensitivity of Insurance Reserves",
    subtitle = "Original premiums held fixed",
    x = "Valuation Interest Rate",
    y = "Prospective Reserve",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-107-1.png)

Changes in valuation interest rates affect the expected present values
of benefits, expenses, and premiums.

The resulting reserve sensitivity depends on the relative timing of
these cash flows.

## Practical Application: Dollar-Denominated Insurance

The previous examples use a unit insurance benefit.

We now consider a whole life insurance with a death benefit of 100,000.

Rather than scaling all expenses proportionally with the benefit amount,
we specify fixed expenses directly in monetary units.

``` r

B_dollar <- 100000

initial_fixed_dollar <- 150

renewal_fixed_dollar <- 40

settlement_dollar <- 250
```

The premium-related expense rates remain unchanged.

### Gross Premium Calculation

``` r

G_dollar <- Gx(
  x = x,
  i = i,
  benefit = B_dollar,
  first_premium_pct = alpha_0,
  renewal_premium_pct = alpha_r,
  first_policy_exp = initial_fixed_dollar,
  renewal_policy_exp = renewal_fixed_dollar,
  settlement_exp = settlement_dollar,
  tbl = lt
)

P_dollar <- B_dollar * Px(
  x = x,
  i = i,
  tbl = lt
)

c(
  Death_Benefit = B_dollar,
  Annual_Net_Premium = P_dollar,
  Annual_Gross_Premium = G_dollar,
  Annual_Expense_Loading =
    G_dollar - P_dollar
)
#>          Death_Benefit     Annual_Net_Premium   Annual_Gross_Premium 
#>            100000.0000               801.3182               991.1776 
#> Annual_Expense_Loading 
#>               189.8594
```

### Gross and Net Premium Reserves

``` r

gross_reserve_dollar <- tVGx(
  x = x,
  t = t,
  i = i,
  G = G_dollar,
  benefit = B_dollar,
  renewal_premium_pct = alpha_r,
  renewal_policy_exp = renewal_fixed_dollar,
  settlement_exp = settlement_dollar,
  tbl = lt
)

net_reserve_dollar <-
  B_dollar * tVx(
    x = x,
    t = t,
    i = i,
    tbl = lt
  )

expense_reserve_dollar <-
  gross_reserve_dollar -
  net_reserve_dollar

c(
  Net_Premium_Reserve =
    net_reserve_dollar,

  Gross_Premium_Reserve =
    gross_reserve_dollar,

  Expense_Reserve =
    expense_reserve_dollar
)
#>   Net_Premium_Reserve Gross_Premium_Reserve       Expense_Reserve 
#>             8569.5458             7901.3414             -668.2044
```

### Gross Future Loss Variance

``` r

H_dollar <-
  (1 - alpha_r) * G_dollar -
  renewal_fixed_dollar

var_gross_dollar <-
  (
    B_dollar +
      settlement_dollar +
      H_dollar / d
  )^2 *
  var_Ax(
    x = x + t,
    i = i,
    tbl = lt
  )

sd_gross_dollar <- sqrt(
  max(0, var_gross_dollar)
)

c(
  Expected_Gross_Future_Loss =
    gross_reserve_dollar,

  Variance = var_gross_dollar,

  SD = sd_gross_dollar
)
#> Expected_Gross_Future_Loss                   Variance 
#>               7.901341e+03               3.517910e+08 
#>                         SD 
#>               1.875609e+04
```

These quantities are expressed in monetary units, with the variance
expressed in squared monetary units.

## Effect of Insurance Benefit Amount on Gross Premiums

Fixed policy expenses may not increase proportionally with the insurance
benefit.

Consequently, doubling the death benefit does not necessarily double the
gross premium.

We consider insurance benefits ranging from 25,000 to 1,000,000, while
holding the fixed expense amounts unchanged.

``` r

benefit_amounts <- seq(
  25000,
  1000000,
  by = 25000
)

benefit_sensitivity <- data.frame(
  Benefit = benefit_amounts,

  Net_Premium =
    benefit_amounts *
    Px(
      x = x,
      i = i,
      tbl = lt
    ),

  Gross_Premium = vapply(

    benefit_amounts,

    function(B) {

      Gx(
        x = x,
        i = i,
        benefit = B,
        first_premium_pct = alpha_0,
        renewal_premium_pct = alpha_r,
        first_policy_exp = initial_fixed_dollar,
        renewal_policy_exp = renewal_fixed_dollar,
        settlement_exp = settlement_dollar,
        tbl = lt
      )
    },

    numeric(1)
  )
)

benefit_sensitivity$Premium_Per_1000 <-
  1000 *
  benefit_sensitivity$Gross_Premium /
  benefit_sensitivity$Benefit

benefit_sensitivity$Expense_Loading <-
  benefit_sensitivity$Gross_Premium -
  benefit_sensitivity$Net_Premium

benefit_sensitivity$Relative_Loading <-
  benefit_sensitivity$Expense_Loading /
  benefit_sensitivity$Net_Premium
```

### Gross Premium by Benefit Amount

``` r

ggplot(
  benefit_sensitivity,
  aes(
    x = Benefit,
    y = Gross_Premium
  )
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  scale_x_continuous(
    labels = scales::label_dollar()
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Gross Premium by Insurance Benefit",
    x = "Death Benefit",
    y = "Annual Gross Premium"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-113-1.png)

### Gross Premium per 1,000 of Insurance

``` r

ggplot(
  benefit_sensitivity,
  aes(
    x = Benefit,
    y = Premium_Per_1000
  )
) +
  geom_line(
    linewidth = 1,
    color = "#B2182B"
  ) +
  scale_x_continuous(
    labels = scales::label_dollar()
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Gross Premium per 1,000 of Insurance",
    subtitle = "Fixed policy expenses held constant",
    x = "Death Benefit",
    y = "Annual Premium per 1,000 of Benefit"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-114-1.png)

As the insurance benefit increases, fixed policy expenses are spread
over a larger amount of coverage.

This can result in a lower gross premium per unit of insurance benefit.

### Analytical Interpretation

The gross premium formula can be expressed as

``` math
G_x(B)=aB+b,
```

where

``` math
a=\frac{A_x}{D}
```

and

``` math
b=
\frac{
cA_x+e_0+
e_r(\ddot{a}_x-1)
}{D}.
```

Therefore,

``` math
\frac{G_x(B)}{B}
=
a+\frac{b}{B}.
```

When fixed expenses are positive, the gross premium per unit of
insurance decreases as the benefit amount increases.

``` r

a <- A / D

b <- (
  settlement_dollar * A +
    initial_fixed_dollar +
    renewal_fixed_dollar *
      (adot - 1)
) / D

all.equal(
  benefit_sensitivity$Gross_Premium,

  a * benefit_amounts + b
)
#> [1] TRUE
```

The limiting premium per 1,000 of insurance as the benefit amount
increases is

``` r

1000 * a
#> [1] 9.339384
```

Premium-related expenses remain relevant even when fixed expenses become
small relative to the insurance benefit.

## Practical Application: Portfolio of Insurance Policies

Consider a portfolio of 1,000 identical surviving whole life insurance
policies, each with a death benefit of 100,000.

Assuming independent future lifetimes, deterministic expense
assumptions, and a common valuation basis, the aggregate expected gross
future loss is

``` math
\operatorname{E}[S_t^G]
=
N\operatorname{E}[L_t^G].
```

The aggregate variance is

``` math
\operatorname{Var}(S_t^G)
=
N\operatorname{Var}(L_t^G).
```

``` r

N <- 1000

aggregate_gross_reserve <-
  N * gross_reserve_dollar

aggregate_net_reserve <-
  N * net_reserve_dollar

aggregate_expense_reserve <-
  N * expense_reserve_dollar

aggregate_gross_variance <-
  N * var_gross_dollar

aggregate_gross_SD <- sqrt(
  aggregate_gross_variance
)
```

``` r

portfolio_results <- data.frame(
  Measure = c(
    "Number of Policies",
    "Aggregate Net Premium Reserve",
    "Aggregate Gross Premium Reserve",
    "Aggregate Expense Reserve",
    "Aggregate Gross Future Loss SD"
  ),

  Value = c(
    N,
    aggregate_net_reserve,
    aggregate_gross_reserve,
    aggregate_expense_reserve,
    aggregate_gross_SD
  )
)

knitr::kable(
  portfolio_results,
  digits = 2
)
```

| Measure                         |     Value |
|:--------------------------------|----------:|
| Number of Policies              |    1000.0 |
| Aggregate Net Premium Reserve   | 8569545.8 |
| Aggregate Gross Premium Reserve | 7901341.4 |
| Aggregate Expense Reserve       | -668204.4 |
| Aggregate Gross Future Loss SD  |  593119.8 |

### Illustrative Portfolio Risk Margin

Using a normal approximation, an illustrative additional amount above
the aggregate gross premium reserve is

``` math
M_\alpha
=
z_\alpha
\sqrt{
N\operatorname{Var}(L_t^G)
}.
```

``` r

confidence <- 0.995

gross_risk_margin <-
  qnorm(confidence) *
  aggregate_gross_SD

illustrative_funds <-
  aggregate_gross_reserve +
  gross_risk_margin

c(
  Aggregate_Gross_Reserve =
    aggregate_gross_reserve,

  Illustrative_Risk_Margin =
    gross_risk_margin,

  Total_Illustrative_Funds =
    illustrative_funds
)
#>  Aggregate_Gross_Reserve Illustrative_Risk_Margin Total_Illustrative_Funds 
#>                  7901341                  1527775                  9429117
```

This calculation illustrates how gross future loss moments can be used
in portfolio-level risk analysis.

The result is not a prescribed regulatory risk margin or one-year
solvency capital requirement.

Furthermore, actual insurance expenses may contain systematic or
stochastic components that are not diversified through increasing
portfolio size.

These additional sources of uncertainty require more comprehensive risk
models.

## Extending Gross Premium Calculations to Other Contracts

The gross premium equivalence principle is not restricted to whole life
insurance.

It can be applied to term insurance, pure endowments, endowment
insurance, and deferred insurance.

The required adjustments depend on the timing and contingency of
benefits, premiums, and expenses.

The following examples illustrate how existing insurance and annuity
functions in `mqriskR` can be combined to perform these calculations.

### A General Gross Premium Formula

Let $`A_B`$ denote the actuarial present value of a unit insurance
benefit.

Let $`A_C`$ denote the actuarial present value of a unit settlement
expense.

Let $`\ddot{a}_P`$ denote the actuarial present value of the premium
annuity.

Suppose premiums begin at policy issue and fixed renewal expenses are
incurred at the same times as renewal premium payments.

Then

``` math
G=
\frac{
BA_B+cA_C+
e_0+
e_r(\ddot{a}_P-1)
}{
\ddot{a}_P-\alpha_0
-\alpha_r(\ddot{a}_P-1)
}.
```

We define a reusable computational function.

``` r

gross_premium_general <- function(
    A_B,
    A_C,
    adot_P,
    benefit = 1,
    alpha_0 = 0,
    alpha_r = 0,
    e_0 = 0,
    e_r = 0,
    c = 0
) {

  numerator <-
    benefit * A_B +
    c * A_C +
    e_0 +
    e_r * (adot_P - 1)

  denominator <-
    adot_P -
    alpha_0 -
    alpha_r * (adot_P - 1)

  if (any(denominator <= 0)) {

    stop(
      "The gross premium denominator must be positive."
    )
  }

  numerator / denominator
}
```

We first verify that this function reproduces the whole life gross
premium.

``` r

all.equal(

  gross_premium_general(
    A_B = A,
    A_C = A,
    adot_P = adot,
    benefit = benefit,
    alpha_0 = alpha_0,
    alpha_r = alpha_r,
    e_0 = e_0,
    e_r = e_r,
    c = c
  ),

  G
)
#> [1] TRUE
```

### Term Insurance

Consider a 20-year term insurance with annual premiums payable in
advance while the insured is alive, for at most 20 years.

Settlement expenses are incurred only when a death benefit is paid.

``` r

A_term <- Axn1(
  x = x,
  n = n,
  i = i,
  tbl = lt
)

adot_term <- adotxn(
  x = x,
  n = n,
  i = i,
  tbl = lt
)

G_term <- gross_premium_general(
  A_B = A_term,
  A_C = A_term,
  adot_P = adot_term,
  benefit = benefit,
  alpha_0 = alpha_0,
  alpha_r = alpha_r,
  e_0 = e_0,
  e_r = e_r,
  c = c
)

G_term
#> [1] 0.00683441
```

### Pure Endowment

Consider a 20-year pure endowment with settlement expenses incurred only
when the maturity benefit is paid.

``` r

A_pure <- nEx(
  x = x,
  n = n,
  i = i,
  tbl = lt
)

G_pure <- gross_premium_general(
  A_B = A_pure,
  A_C = A_pure,
  adot_P = adot_term,
  benefit = benefit,
  alpha_0 = alpha_0,
  alpha_r = alpha_r,
  e_0 = e_0,
  e_r = e_r,
  c = c
)

G_pure
#> [1] 0.03231963
```

### Endowment Insurance

Consider a 20-year endowment insurance with the same settlement expense
payable upon death or maturity.

``` r

A_endowment <- Axn(
  x = x,
  n = n,
  i = i,
  tbl = lt
)

G_endowment <- gross_premium_general(
  A_B = A_endowment,
  A_C = A_endowment,
  adot_P = adot_term,
  benefit = benefit,
  alpha_0 = alpha_0,
  alpha_r = alpha_r,
  e_0 = e_0,
  e_r = e_r,
  c = c
)

G_endowment
#> [1] 0.03599551
```

If settlement expenses differ between death and maturity, their expected
present values should be calculated separately.

### Deferred Whole Life Insurance

Consider a 20-year deferred whole life insurance with annual premiums
payable throughout life, including during the deferral period.

Settlement expenses are incurred only when the deferred death benefit is
paid.

``` r

A_deferred <- nAx(
  x = x,
  n = n,
  i = i,
  tbl = lt
)

G_deferred <- gross_premium_general(
  A_B = A_deferred,
  A_C = A_deferred,
  adot_P = adot,
  benefit = benefit,
  alpha_0 = alpha_0,
  alpha_r = alpha_r,
  e_0 = e_0,
  e_r = e_r,
  c = c
)

G_deferred
#> [1] 0.009667279
```

### Comparing Net and Gross Premiums Across Contracts

``` r

contract_comparison <- data.frame(
  Contract = c(
    "Whole Life",
    "Term",
    "Pure Endowment",
    "Endowment",
    "Deferred Whole Life"
  ),

  Net_Premium = c(
    benefit * A / adot,
    benefit * A_term / adot_term,
    benefit * A_pure / adot_term,
    benefit * A_endowment / adot_term,
    benefit * A_deferred / adot
  ),

  Gross_Premium = c(
    G,
    G_term,
    G_pure,
    G_endowment,
    G_deferred
  )
)

contract_comparison$Expense_Loading <-
  contract_comparison$Gross_Premium -
  contract_comparison$Net_Premium

contract_comparison$Relative_Loading <-
  contract_comparison$Expense_Loading /
  contract_comparison$Net_Premium

knitr::kable(
  contract_comparison,
  digits = 6
)
```

| Contract | Net_Premium | Gross_Premium | Expense_Loading | Relative_Loading |
|:---|---:|---:|---:|---:|
| Whole Life | 0.008013 | 0.012460 | 0.004446 | 0.554896 |
| Term | 0.003047 | 0.006834 | 0.003787 | 1.242949 |
| Pure Endowment | 0.024173 | 0.032320 | 0.008147 | 0.337031 |
| Endowment | 0.027220 | 0.035996 | 0.008776 | 0.322404 |
| Deferred Whole Life | 0.005664 | 0.009667 | 0.004003 | 0.706705 |

``` r

contract_long <- rbind(

  data.frame(
    Contract = contract_comparison$Contract,
    Premium_Type = "Net Premium",
    Premium = contract_comparison$Net_Premium
  ),

  data.frame(
    Contract = contract_comparison$Contract,
    Premium_Type = "Gross Premium",
    Premium = contract_comparison$Gross_Premium
  )
)

ggplot(
  contract_long,
  aes(
    x = Contract,
    y = Premium,
    fill = Premium_Type
  )
) +
  geom_col(
    position = "dodge"
  ) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "Net Premium" = "#2166AC",
      "Gross Premium" = "#B2182B"
    )
  ) +
  labs(
    title = "Net and Gross Premiums Across Insurance Contracts",
    x = NULL,
    y = "Annual Premium",
    fill = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-127-1.png)

Different insurance contracts have different benefit and premium payment
arrangements.

Even when identical expense assumptions are used, the resulting expense
loadings may differ substantially.

## Gross Premium Reserves for Other Insurance Contracts

For policy durations greater than or equal to one, a general gross
premium reserve can be expressed as

``` math
{}_tV^G
=
BA_{B,t}
+
cA_{C,t}
-
\left[
(1-\alpha_r)G-e_r
\right]
\ddot{a}_{P,t},
```

provided fixed renewal expenses are incurred at the same times as future
premium payments.

We define a reusable function for this calculation.

``` r

gross_reserve_general <- function(
    A_B,
    A_C,
    adot_P,
    G,
    benefit = 1,
    alpha_r = 0,
    e_r = 0,
    c = 0
) {

  benefit * A_B +
    c * A_C -
    (
      (1 - alpha_r) * G -
        e_r
    ) * adot_P
}
```

For the whole life contract,

``` r

all.equal(

  gross_reserve_general(
    A_B = A_future,
    A_C = A_future,
    adot_P = adot_future,
    G = G,
    benefit = benefit,
    alpha_r = alpha_r,
    e_r = e_r,
    c = c
  ),

  gross_reserve
)
#> [1] TRUE
```

### Remaining Benefit and Premium Values

At duration 10, the remaining term or deferral period is 10 years.

``` r

A_term_future <- Axn1(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
)

A_pure_future <- nEx(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
)

A_endowment_future <- Axn(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
)

A_deferred_future <- nAx(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
)

adot_term_future <- adotxn(
  x = x + t,
  n = n - t,
  i = i,
  tbl = lt
)
```

### Comparing Gross and Net Reserves

``` r

A_remaining <- c(
  A_future,
  A_term_future,
  A_pure_future,
  A_endowment_future,
  A_deferred_future
)

adot_remaining <- c(
  adot_future,
  adot_term_future,
  adot_term_future,
  adot_term_future,
  adot_future
)

contract_comparison$Net_Reserve <-
  benefit * A_remaining -
  contract_comparison$Net_Premium *
  adot_remaining

contract_comparison$Gross_Reserve <-
  gross_reserve_general(
    A_B = A_remaining,
    A_C = A_remaining,
    adot_P = adot_remaining,
    G = contract_comparison$Gross_Premium,
    benefit = benefit,
    alpha_r = alpha_r,
    e_r = e_r,
    c = c
  )

contract_comparison$Expense_Reserve <-
  contract_comparison$Gross_Reserve -
  contract_comparison$Net_Reserve

knitr::kable(
  contract_comparison[
    ,
    c(
      "Contract",
      "Net_Reserve",
      "Gross_Reserve",
      "Expense_Reserve"
    )
  ],
  digits = 6
)
```

| Contract            | Net_Reserve | Gross_Reserve | Expense_Reserve |
|:--------------------|------------:|--------------:|----------------:|
| Whole Life          |    0.085695 |      0.072690 |       -0.013005 |
| Term                |    0.015283 |      0.007601 |       -0.007682 |
| Pure Endowment      |    0.342735 |      0.330967 |       -0.011768 |
| Endowment           |    0.358018 |      0.345022 |       -0.012996 |
| Deferred Whole Life |    0.080312 |      0.068858 |       -0.011453 |

``` r

contract_reserve_long <- rbind(

  data.frame(
    Contract = contract_comparison$Contract,
    Reserve_Type = "Net Premium Reserve",
    Reserve = contract_comparison$Net_Reserve
  ),

  data.frame(
    Contract = contract_comparison$Contract,
    Reserve_Type = "Gross Premium Reserve",
    Reserve = contract_comparison$Gross_Reserve
  )
)

ggplot(
  contract_reserve_long,
  aes(
    x = Contract,
    y = Reserve,
    fill = Reserve_Type
  )
) +
  geom_col(
    position = "dodge"
  ) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "Net Premium Reserve" = "#2166AC",
      "Gross Premium Reserve" = "#B2182B"
    )
  ) +
  labs(
    title = "Net and Gross Reserves Across Insurance Contracts",
    subtitle = "Policy duration = 10 years",
    x = NULL,
    y = "Prospective Reserve",
    fill = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](gross-premiums-reserves_files/figure-html/unnamed-chunk-132-1.png)

These calculations illustrate how the existing insurance and annuity
valuation functions can be combined to evaluate gross premiums and gross
premium reserves for a variety of insurance contracts.

More general expense models may require separate actuarial present
values for premium collection expenses, policy maintenance expenses, and
different types of settlement expenses.

For example, maintenance expenses may continue after premium payments
cease under a limited-payment contract.

In such cases, the maintenance expense annuity should be distinguished
from the premium annuity.

## Summary

This article demonstrates how `mqriskR` can be used to incorporate
expenses into insurance pricing, reserving, and risk analysis.

The examples illustrate:

- Initial, renewal, and settlement expenses.
- Gross premium calculations.
- Gross premium decomposition.
- Expense sensitivity analysis.
- Gross premium reserves.
- Expense reserve calculations.
- Gross premium reserve recursion.
- Reserve development across policy durations and issue ages.
- Gross loss random variables at issue.
- Gross future loss moments and distributions.
- Additional premium loading and expected profit.
- Reserve sensitivity to expenses and interest rates.
- The effect of benefit amounts on unit insurance costs.
- Portfolio-level gross future loss analysis.
- Extensions to other insurance contracts.

An important conclusion is that gross premiums and gross premium
reserves provide a framework for evaluating insurance obligations that
includes both benefits and expenses.

The gross premium reserve measures the expected remaining financial
obligation, while the gross future loss variance provides information
about the uncertainty associated with that obligation.

These quantities provide a foundation for more comprehensive insurance
pricing, profitability, and risk management applications.

The accompanying article on Actuarial Risk and Sensitivity Analysis
extends these concepts to broader risk analysis applications.

## Related Functions

### Gross Premiums and Reserves

| Function | Description |
|:---|:---|
| [`Gx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Whole life gross premium |
| [`tVGx()`](https://aokine.github.io/mqriskR/reference/gross_premium_expense_reserves.md) | Whole life gross premium reserve |
| [`tVEx()`](https://aokine.github.io/mqriskR/reference/gross_premium_expense_reserves.md) | Whole life expense reserve |

### Net Premiums and Reserves

| Function | Description |
|:---|:---|
| [`Px()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Whole life net premium |
| [`Pxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Term insurance net premium |
| [`PnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Pure endowment net premium |
| [`Pxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Endowment insurance net premium |
| [`PnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Deferred insurance net premium |
| [`tVx()`](https://aokine.github.io/mqriskR/reference/tVx.md) | Whole life net premium reserve |
| [`tVxn1()`](https://aokine.github.io/mqriskR/reference/tVxn1.md) | Term insurance net premium reserve |
| [`tVnEx()`](https://aokine.github.io/mqriskR/reference/tVnEx.md) | Pure endowment net premium reserve |
| [`tVxn()`](https://aokine.github.io/mqriskR/reference/tVxn.md) | Endowment insurance net premium reserve |
| [`tVnAx()`](https://aokine.github.io/mqriskR/reference/deferred_insurance_reserves.md) | Deferred insurance net premium reserve |

### Supporting Insurance and Annuity Functions

| Function | Description |
|:---|:---|
| [`Ax()`](https://aokine.github.io/mqriskR/reference/Ax.md) | Whole life insurance APV |
| [`Axn1()`](https://aokine.github.io/mqriskR/reference/Axn1.md) | Term insurance APV |
| [`nEx()`](https://aokine.github.io/mqriskR/reference/nEx.md) | Pure endowment APV |
| [`Axn()`](https://aokine.github.io/mqriskR/reference/Axn.md) | Endowment insurance APV |
| [`nAx()`](https://aokine.github.io/mqriskR/reference/nAx.md) | Deferred insurance APV |
| [`adotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md) | Whole life annuity-due |
| [`adotxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md) | Temporary life annuity-due |
| [`A2x()`](https://aokine.github.io/mqriskR/reference/A2x.md) | Whole life insurance second moment |
| [`var_Ax()`](https://aokine.github.io/mqriskR/reference/var_Ax.md) | Whole life insurance variance |

For detailed information about function arguments, expense assumptions,
and valuation conventions, consult the [function
reference](https://aokine.github.io/mqriskR/reference/index.html).
