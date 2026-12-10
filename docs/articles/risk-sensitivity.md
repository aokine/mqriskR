# Actuarial Risk and Sensitivity Analysis

## Introduction

Actuarial valuation involves more than calculating expected present
values, premiums, and policy reserves.

Insurance contracts expose insurers to uncertainty arising from
mortality, longevity, interest rates, expenses, policyholder behavior,
and other risk factors.

Although expected present values provide a foundation for insurance
pricing and valuation, they do not fully describe the uncertainty
associated with future financial obligations.

Risk analysis complements actuarial valuation by examining the
distribution of possible financial outcomes and the sensitivity of these
outcomes to changes in underlying assumptions.

The `mqriskR` package provides actuarial valuation functions that can be
combined with statistical methods, simulation, and visualization tools
in R to perform a wide range of actuarial risk analyses.

This article demonstrates how to:

- Measure uncertainty in insurance losses.
- Construct exact loss distributions.
- Calculate actuarial risk measures.
- Simulate insurance losses.
- Analyze aggregate portfolio risk.
- Investigate the effects of diversification.
- Evaluate mortality and longevity risk.
- Examine interest rate and expense sensitivity.
- Perform scenario analysis and stress testing.
- Investigate systematic mortality risk.
- Explore alternative risk-based pricing approaches.

The examples build on the preceding articles:

- [Working with Life
  Tables](https://aokine.github.io/mqriskR/articles/life-tables.md)
- [Life Insurance and Annuity
  Valuation](https://aokine.github.io/mqriskR/articles/insurance-annuities.md)
- [Premiums and Loss Random
  Variables](https://aokine.github.io/mqriskR/articles/premiums-loss.md)
- [Policy Reserves and Future
  Loss](https://aokine.github.io/mqriskR/articles/reserves.md)
- [Gross Premiums and Expense
  Reserves](https://aokine.github.io/mqriskR/articles/gross-premiums-reserves.md)

The models considered in this article are illustrative and are intended
to demonstrate actuarial and statistical principles rather than
prescribe regulatory capital requirements or commercial insurance
pricing practices.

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

We initially consider a whole life insurance issued at age 40, with a
death benefit payable at the end of the year of death.

Annual premiums are payable in advance throughout the lifetime of the
insured.

``` r

x <- 40

i <- 0.06

v <- 1 / (1 + i)

d <- i / (1 + i)

B <- 100000

t <- 10

n <- 20

omega <- max(lt_data_closed$x)

x_vals <- lt_data$x[lt_data$lx > 0]
```

The annual net premium is

``` r

P <- B * Px(
  x = x,
  i = i,
  tbl = lt
)

P
#> [1] 801.3182
```

The net premium reserve at duration 10 is

``` r

V <- B * tVx(
  x = x,
  t = t,
  i = i,
  tbl = lt
)

V
#> [1] 8569.546
```

The premium and reserve provide baseline actuarial quantities for the
risk analyses that follow.

## Measuring Insurance Risk

Let $`L_0`$ denote the present value of the insurer’s future loss at
policy issue.

For a whole life insurance,

``` math
L_0=BZ_x-PY_x,
```

where $`Z_x`$ denotes the present value of a unit death benefit and
$`Y_x`$ denotes the present value of a unit whole life annuity-due.

The expected loss is

``` math
\operatorname{E}[L_0]
=
BA_x-P\ddot{a}_x.
```

Under the net premium equivalence principle,

``` math
\operatorname{E}[L_0]=0.
```

However, a zero expected loss does not imply that the insurer faces no
financial risk.

### Expected Loss and Variance

Using the functions provided by `mqriskR`, we calculate the expected
loss and variance for a unit benefit and scale the results to the
insurance benefit amount.

``` r

mean_loss_issue <- B * EL0x(
  x = x,
  i = i,
  P = P / B,
  tbl = lt
)

var_loss_issue <- B^2 * varL0x(
  x = x,
  i = i,
  P = P / B,
  tbl = lt
)

sd_loss_issue <- sqrt(
  max(0, var_loss_issue)
)

c(
  Expected_Loss = mean_loss_issue,
  Variance = var_loss_issue,
  Standard_Deviation = sd_loss_issue
)
#>      Expected_Loss           Variance Standard_Deviation 
#>       1.387779e-12       2.063383e+08       1.436448e+04
```

The expected loss measures the average financial outcome under the
assumed actuarial model.

The variance and standard deviation measure the dispersion of possible
loss outcomes around that average.

### Future Loss at a Subsequent Policy Duration

At policy duration $`t`$, conditional on survival to that duration,

``` math
L_t=BZ_{x+t}-PY_{x+t}.
```

The original contractual premium is retained in the calculation.

``` r

mean_future_loss <- B * ELtx(
  x = x,
  t = t,
  i = i,
  P = P / B,
  tbl = lt
)

var_future_loss <- B^2 * varLtx(
  x = x,
  t = t,
  i = i,
  P = P / B,
  tbl = lt
)

sd_future_loss <- sqrt(
  max(0, var_future_loss)
)

c(
  Net_Premium_Reserve = V,
  Expected_Future_Loss = mean_future_loss,
  Variance = var_future_loss,
  Standard_Deviation = sd_future_loss
)
#>  Net_Premium_Reserve Expected_Future_Loss             Variance 
#>         8.569546e+03         8.569546e+03         3.448302e+08 
#>   Standard_Deviation 
#>         1.856961e+04
```

The expected future loss equals the prospective net premium reserve when
the original premium and reserve are calculated using consistent
assumptions.

``` r

all.equal(
  mean_future_loss,
  V
)
#> [1] TRUE
```

The reserve measures the expected remaining financial obligation,
whereas the variance measures uncertainty around that obligation.

## Constructing Exact Insurance Loss Distributions

The life table provides the probabilities associated with each possible
future lifetime.

For an individual aged $`y`$,

``` math
\Pr(K_y=k)
=
\frac{d_{y+k}}{\ell_y}.
```

Consequently, the complete distribution of a whole life insurance loss
can be constructed directly from the life table.

### A Reusable Loss Distribution Function

We define a function that calculates the possible future loss outcomes
and their associated probabilities.

The function is defined for a positive effective annual interest rate
and a finite life table.

``` r

whole_life_loss_distribution <- function(
    age,
    i,
    benefit,
    premium,
    tbl,
    omega
) {

  if (i <= 0) {
    stop("The interest rate must be positive.")
  }

  if (age >= omega) {
    stop("The attained age must be below omega.")
  }

  v <- 1 / (1 + i)

  d <- i / (1 + i)

  k <- 0:(omega - age - 1)

  probability <- dx(
    tbl,
    x = age + k
  ) / lx(
    tbl,
    x = age
  )

  Z <- v^(k + 1)

  Y <- (1 - Z) / d

  loss <- benefit * Z -
    premium * Y

  result <- data.frame(
    k = k,
    Age_at_Death_Year = age + k,
    Probability = probability,
    Insurance_PV = benefit * Z,
    Premium_PV = premium * Y,
    Loss = loss
  )

  result[
    result$Probability > 0,
  ]
}
```

We first construct the loss distribution at policy issue.

``` r

loss_issue <- whole_life_loss_distribution(
  age = x,
  i = i,
  benefit = B,
  premium = P,
  tbl = lt,
  omega = omega
)

head(loss_issue)
#>   k Age_at_Death_Year Probability Insurance_PV Premium_PV     Loss
#> 1 0                40 0.001422197     94339.62   801.3182 93538.30
#> 2 1                41 0.001525254     88999.64  1557.2787 87442.37
#> 3 2                42 0.001659229     83961.93  2270.4491 81691.48
#> 4 3                43 0.001793204     79209.37  2943.2513 76266.12
#> 5 4                44 0.001958097     74725.82  3577.9703 71147.85
#> 6 5                45 0.002164212     70496.05  4176.7619 66319.29
```

The probabilities should sum to one.

``` r

sum(loss_issue$Probability)
#> [1] 1
```

### Verifying the Loss Moments

The expected loss can be calculated directly from the discrete
distribution.

``` r

mean_loss_direct <- sum(
  loss_issue$Loss *
    loss_issue$Probability
)

var_loss_direct <- sum(
  (
    loss_issue$Loss -
      mean_loss_direct
  )^2 *
    loss_issue$Probability
)

all.equal(
  mean_loss_direct,
  mean_loss_issue
)
#> [1] TRUE

all.equal(
  var_loss_direct,
  var_loss_issue
)
#> [1] TRUE
```

These calculations illustrate the relationship between actuarial loss
moment functions and the underlying probability distribution.

### Visualizing the Loss Distribution

``` r

ggplot(
  loss_issue,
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
    color = "gray40"
  ) +
  scale_x_continuous(
    labels = scales::label_dollar()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Distribution of Insurance Loss at Issue",
    subtitle = "Whole life insurance issued at age 40",
    x = "Present Value of Loss",
    y = "Probability"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-12-1.png)

Positive values represent financial losses to the insurer, whereas
negative values represent financial gains under the simplified net
premium model.

Early deaths generally produce larger losses because fewer premiums are
collected and the insurance benefit is paid sooner.

### Loss Distribution at Duration 10

``` r

loss_future <- whole_life_loss_distribution(
  age = x + t,
  i = i,
  benefit = B,
  premium = P,
  tbl = lt,
  omega = omega
)
```

We compare the distribution at policy issue with the conditional future
loss distribution at duration 10.

``` r

loss_comparison <- rbind(

  data.frame(
    Valuation = "At Issue",
    Loss = loss_issue$Loss,
    Probability = loss_issue$Probability
  ),

  data.frame(
    Valuation = "At Duration 10",
    Loss = loss_future$Loss,
    Probability = loss_future$Probability
  )
)

ggplot(
  loss_comparison,
  aes(
    x = Loss,
    y = Probability,
    color = Valuation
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
    ~ Valuation,
    ncol = 1
  ) +
  scale_x_continuous(
    labels = scales::label_dollar()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  scale_color_manual(
    values = c(
      "At Issue" = "#2166AC",
      "At Duration 10" = "#B2182B"
    )
  ) +
  labs(
    title = "Insurance Loss Distributions",
    x = "Present Value of Loss",
    y = "Probability"
  ) +
  theme(
    legend.position = "none"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-14-1.png)

The two distributions correspond to different valuation times.

The future loss distribution at duration 10 is conditional on the
insured surviving to that duration.

## Actuarial Risk Measures

Expected values and variances provide important information about
insurance risk.

However, additional risk measures may be required when particular
attention is given to adverse financial outcomes.

### Probability of a Positive Loss

The probability of a positive loss is

``` math
\Pr(L>0).
```

``` r

prob_positive_loss <- sum(
  loss_issue$Probability[
    loss_issue$Loss > 0
  ]
)

prob_positive_loss
#> [1] 0.285944
```

This measure indicates the probability of an adverse financial outcome
but does not describe the magnitude of the loss.

### Expected Positive Loss

The expected positive loss is

``` math
\operatorname{E}[L^+]
=
\operatorname{E}[\max(L,0)].
```

``` r

expected_positive_loss <- sum(
  pmax(loss_issue$Loss, 0) *
    loss_issue$Probability
)

expected_positive_loss
#> [1] 4615.059
```

This measure incorporates both the probability and magnitude of positive
losses.

### Conditional Expected Positive Loss

Provided that the probability of a positive loss is greater than zero,

``` math
\operatorname{E}[L\mid L>0]
=
\frac{
\operatorname{E}[L^+]
}{
\Pr(L>0)
}.
```

``` r

conditional_positive_loss <- if (
  prob_positive_loss > 0
) {

  expected_positive_loss /
    prob_positive_loss

} else {

  NA_real_
}

conditional_positive_loss
#> [1] 16139.73
```

This quantity measures the average loss conditional on a positive loss
occurring.

### Value at Risk

The Value at Risk at confidence level $`\alpha`$ is defined as

``` math
\operatorname{VaR}_{\alpha}(L)
=
\inf\{l:F_L(l)\geq\alpha\}.
```

For a discrete loss distribution, we calculate VaR by ordering the loss
outcomes and identifying the first outcome for which the cumulative
probability reaches the specified confidence level.

``` r

weighted_var <- function(
    loss,
    probability,
    alpha = 0.95
) {

  if (alpha <= 0 || alpha >= 1) {
    stop("alpha must be between zero and one.")
  }

  if (
    length(loss) != length(probability) ||
    any(!is.finite(loss)) ||
    any(!is.finite(probability)) ||
    any(probability < 0) ||
    sum(probability) <= 0
  ) {
    stop("Invalid loss distribution.")
  }

  probability <- probability /
    sum(probability)

  ord <- order(loss)

  loss <- loss[ord]

  probability <- probability[ord]

  cumulative_probability <- cumsum(
    probability
  )

  cumulative_probability[
    length(cumulative_probability)
  ] <- 1

  loss[
    which(
      cumulative_probability >= alpha
    )[1]
  ]
}
```

``` r

VaR_95 <- weighted_var(
  loss = loss_issue$Loss,
  probability = loss_issue$Probability,
  alpha = 0.95
)

VaR_99 <- weighted_var(
  loss = loss_issue$Loss,
  probability = loss_issue$Probability,
  alpha = 0.99
)

c(
  VaR_95 = VaR_95,
  VaR_99 = VaR_99
)
#>   VaR_95   VaR_99 
#> 28237.09 66319.29
```

### Tail Value at Risk

Tail Value at Risk measures the average loss in the upper tail of the
loss distribution.

A definition that applies to both continuous and discrete distributions
is

``` math
\operatorname{TVaR}_{\alpha}(L)
=
\frac{1}{1-\alpha}
\int_{\alpha}^{1}
\operatorname{VaR}_u(L)\,du.
```

Equivalently,

``` math
\operatorname{TVaR}_{\alpha}(L)
=
q_{\alpha}
+
\frac{
\operatorname{E}[(L-q_{\alpha})^+]
}{
1-\alpha
},
```

where

``` math
q_{\alpha}
=
\operatorname{VaR}_{\alpha}(L).
```

This formulation appropriately accounts for probability mass at the VaR
threshold in a discrete distribution.

``` r

weighted_tvar <- function(
    loss,
    probability,
    alpha = 0.95
) {

  q <- weighted_var(
    loss,
    probability,
    alpha
  )

  probability <- probability /
    sum(probability)

  q + sum(
    pmax(loss - q, 0) *
      probability
  ) / (1 - alpha)
}
```

``` r

TVaR_95 <- weighted_tvar(
  loss_issue$Loss,
  loss_issue$Probability,
  alpha = 0.95
)

TVaR_99 <- weighted_tvar(
  loss_issue$Loss,
  loss_issue$Probability,
  alpha = 0.99
)

c(
  TVaR_95 = TVaR_95,
  TVaR_99 = TVaR_99
)
#>  TVaR_95  TVaR_99 
#> 49521.59 78691.92
```

Unlike VaR, TVaR incorporates the severity of outcomes beyond the
selected quantile.

### Comparing Risk Measures

We define a reusable function to summarize the risk measures associated
with a discrete loss distribution.

``` r

risk_summary <- function(
    loss,
    probability,
    alpha = 0.95
) {

  probability <- probability /
    sum(probability)

  mean_loss <- sum(
    loss * probability
  )

  variance <- sum(
    (loss - mean_loss)^2 *
      probability
  )

  c(
    Mean = mean_loss,

    Variance = variance,

    SD = sqrt(variance),

    Probability_of_Loss = sum(
      probability[loss > 0]
    ),

    Expected_Positive_Loss = sum(
      pmax(loss, 0) * probability
    ),

    VaR = weighted_var(
      loss,
      probability,
      alpha
    ),

    TVaR = weighted_tvar(
      loss,
      probability,
      alpha
    )
  )
}
```

``` r

risk_issue <- risk_summary(
  loss_issue$Loss,
  loss_issue$Probability,
  alpha = 0.95
)

risk_future <- risk_summary(
  loss_future$Loss,
  loss_future$Probability,
  alpha = 0.95
)

risk_comparison <- data.frame(
  Measure = names(risk_issue),
  At_Issue = unname(risk_issue),
  At_Duration_10 = unname(risk_future)
)

knitr::kable(
  risk_comparison,
  digits = 4
)
```

| Measure                |     At_Issue | At_Duration_10 |
|:-----------------------|-------------:|---------------:|
| Mean                   | 0.000000e+00 |   8.569546e+03 |
| Variance               | 2.063383e+08 |   3.448302e+08 |
| SD                     | 1.436448e+04 |   1.856961e+04 |
| Probability_of_Loss    | 2.859000e-01 |   5.669000e-01 |
| Expected_Positive_Loss | 4.615059e+03 |   1.031682e+04 |
| VaR                    | 2.823709e+04 |   4.958784e+04 |
| TVaR                   | 4.952159e+04 |   6.806234e+04 |

No single risk measure provides a complete description of insurance
risk.

Different measures emphasize different characteristics of the loss
distribution.

### VaR and TVaR Across Confidence Levels

``` r

confidence_levels <- seq(
  0.80,
  0.995,
  by = 0.005
)

tail_risk <- data.frame(
  Confidence = confidence_levels,

  VaR = vapply(
    confidence_levels,
    function(alpha) {

      weighted_var(
        loss_future$Loss,
        loss_future$Probability,
        alpha
      )
    },
    numeric(1)
  ),

  TVaR = vapply(
    confidence_levels,
    function(alpha) {

      weighted_tvar(
        loss_future$Loss,
        loss_future$Probability,
        alpha
      )
    },
    numeric(1)
  )
)
```

``` r

tail_risk_long <- rbind(

  data.frame(
    Confidence = confidence_levels,
    Measure = "VaR",
    Value = tail_risk$VaR
  ),

  data.frame(
    Confidence = confidence_levels,
    Measure = "TVaR",
    Value = tail_risk$TVaR
  )
)

ggplot(
  tail_risk_long,
  aes(
    x = Confidence,
    y = Value,
    color = Measure
  )
) +
  geom_line(linewidth = 1) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  scale_color_manual(
    values = c(
      "VaR" = "#2166AC",
      "TVaR" = "#B2182B"
    )
  ) +
  labs(
    title = "Tail Risk Across Confidence Levels",
    subtitle = "Conditional future loss at duration 10",
    x = "Confidence Level",
    y = "Risk Measure",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-25-1.png)

For a discrete distribution, VaR may exhibit discontinuities as the
confidence level changes.

TVaR provides an average of the corresponding upper-tail quantiles.

## Reserve Adequacy and Expected Excess Loss

The prospective reserve equals the expected future loss under the
assumed valuation basis.

It does not necessarily cover every possible future loss outcome.

The probability that future loss exceeds the reserve is

``` math
\Pr(L_t>{}_tV_x).
```

``` r

prob_exceed_reserve <- sum(
  loss_future$Probability[
    loss_future$Loss > V
  ]
)

prob_exceed_reserve
#> [1] 0.3177854
```

The expected excess above the reserve is

``` math
\operatorname{E}
\left[
(L_t-{}_tV_x)^+
\right].
```

``` r

expected_excess_reserve <- sum(
  pmax(
    loss_future$Loss - V,
    0
  ) *
    loss_future$Probability
)

expected_excess_reserve
#> [1] 6609.111
```

### Alternative Funding Levels

Suppose an additional amount $`M`$ is held above the prospective
reserve.

The total amount available at the valuation date is

``` math
C={}_tV_x+M.
```

We investigate how alternative funding levels affect the probability and
expected amount of a discounted future loss shortfall.

``` r

additional_funds <- seq(
  0,
  max(0, max(loss_future$Loss) - V),
  length.out = 100
)

funding_analysis <- data.frame(
  Additional_Funds = additional_funds,

  Total_Funds = V + additional_funds
)

funding_analysis$Probability_Shortfall <-
  vapply(

    funding_analysis$Total_Funds,

    function(funds) {

      sum(
        loss_future$Probability[
          loss_future$Loss > funds
        ]
      )
    },

    numeric(1)
  )

funding_analysis$Expected_Shortfall <-
  vapply(

    funding_analysis$Total_Funds,

    function(funds) {

      sum(
        pmax(
          loss_future$Loss - funds,
          0
        ) *
          loss_future$Probability
      )
    },

    numeric(1)
  )
```

### Probability of a Funding Shortfall

``` r

ggplot(
  funding_analysis,
  aes(
    x = Additional_Funds,
    y = Probability_Shortfall
  )
) +
  geom_step(
    color = "#2166AC",
    linewidth = 1
  ) +
  scale_x_continuous(
    labels = scales::label_dollar()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Probability of a Future Loss Shortfall",
    x = "Additional Funds Above the Reserve",
    y = "Probability of Shortfall"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-29-1.png)

### Expected Amount of a Funding Shortfall

``` r

ggplot(
  funding_analysis,
  aes(
    x = Additional_Funds,
    y = Expected_Shortfall
  )
) +
  geom_line(
    color = "#D97706",
    linewidth = 1
  ) +
  scale_x_continuous(
    labels = scales::label_dollar()
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Expected Future Loss Shortfall",
    x = "Additional Funds Above the Reserve",
    y = "Expected Positive Excess Loss"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-30-1.png)

The probability of a shortfall and its expected amount provide
complementary measures of financial risk.

These calculations concern discounted lifetime losses. They do not
account for intermediate liquidity requirements or constitute a complete
solvency analysis.

## Monte Carlo Simulation

Exact loss distributions can be constructed for many individual
insurance contracts.

However, simulation becomes particularly useful when analyzing
portfolios, complex cash flows, or multiple sources of uncertainty.

### Simulating Future Lifetimes

We simulate future lifetimes using the probabilities derived from the
life table.

``` r

set.seed(123)

n_sim <- 10000

simulated_k <- sample(
  x = loss_future$k,
  size = n_sim,
  replace = TRUE,
  prob = loss_future$Probability
)

head(simulated_k)
#> [1] 40 47 42 13 50 36
```

Each simulated value represents a possible curtate future lifetime
conditional on survival to the valuation age.

### Simulating Future Losses

``` r

Z_sim <- v^(simulated_k + 1)

Y_sim <- (1 - Z_sim) / d

simulated_loss <- B * Z_sim -
  P * Y_sim
```

The simulated loss moments are

``` r

simulation_results <- data.frame(
  Measure = c(
    "Mean",
    "Variance",
    "Standard Deviation"
  ),

  Exact = c(
    mean_future_loss,
    var_future_loss,
    sd_future_loss
  ),

  Simulated = c(
    mean(simulated_loss),
    var(simulated_loss),
    sd(simulated_loss)
  )
)

knitr::kable(
  simulation_results,
  digits = 2
)
```

| Measure            |         Exact |     Simulated |
|:-------------------|--------------:|--------------:|
| Mean               |       8569.55 |       8303.15 |
| Variance           | 344830249\.73 | 337195093\.71 |
| Standard Deviation |      18569.61 |      18362.87 |

The simulated results should be reasonably close to the exact actuarial
quantities.

Differences arise from Monte Carlo sampling variability.

### Simulated Loss Distribution

``` r

simulation_data <- data.frame(
  Loss = simulated_loss
)

ggplot(
  simulation_data,
  aes(x = Loss)
) +
  geom_histogram(
    bins = 50,
    fill = "#2166AC",
    color = "white"
  ) +
  geom_vline(
    xintercept = V,
    linetype = "dashed",
    color = "#B2182B",
    linewidth = 1
  ) +
  scale_x_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Simulated Future Insurance Losses",
    subtitle = "Dashed line indicates the exact reserve",
    x = "Present Value of Future Loss",
    y = "Frequency"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-34-1.png)

### Monte Carlo Convergence

As the number of independent simulations increases, the simulated mean
converges to the theoretical expected loss.

``` r

running_mean <- cumsum(
  simulated_loss
) / seq_along(
  simulated_loss
)

convergence_data <- data.frame(
  Simulations = seq_along(
    simulated_loss
  ),

  Estimated_Mean = running_mean
)

ggplot(
  convergence_data,
  aes(
    x = Simulations,
    y = Estimated_Mean
  )
) +
  geom_line(
    color = "#2166AC",
    linewidth = 0.5
  ) +
  geom_hline(
    yintercept = V,
    color = "#B2182B",
    linetype = "dashed",
    linewidth = 1
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Monte Carlo Convergence",
    subtitle = "Dashed line indicates the theoretical mean",
    x = "Number of Simulations",
    y = "Estimated Expected Future Loss"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-35-1.png)

### Monte Carlo Standard Error

The Monte Carlo standard error of the simulated mean is approximately

``` math
\operatorname{MCSE}
=
\frac{s_L}{\sqrt{M}},
```

where $`M`$ is the number of independent simulations and $`s_L`$ is the
sample standard deviation.

``` r

mcse <- sd(
  simulated_loss
) / sqrt(n_sim)

c(
  Simulated_Mean = mean(simulated_loss),

  Monte_Carlo_SE = mcse,

  Lower_95 = mean(simulated_loss) -
    qnorm(0.975) * mcse,

  Upper_95 = mean(simulated_loss) +
    qnorm(0.975) * mcse
)
#> Simulated_Mean Monte_Carlo_SE       Lower_95       Upper_95 
#>      8303.1456       183.6287      7943.2399      8663.0513
```

The interval describes Monte Carlo uncertainty in estimating the
expected loss.

It is not a prediction interval for an individual insurance loss.

## Aggregate Portfolio Risk

Consider a portfolio of $`N`$ identical insurance contracts.

Let

``` math
S_N=\sum_{j=1}^{N}L_j
```

denote the aggregate present value of future losses.

If the individual future losses are independent and identically
distributed,

``` math
\operatorname{E}[S_N]
=
N\mu_L
```

and

``` math
\operatorname{Var}(S_N)
=
N\sigma_L^2.
```

The aggregate standard deviation is therefore

``` math
\operatorname{SD}(S_N)
=
\sqrt{N}\sigma_L.
```

### Portfolio of 1,000 Policies

``` r

N <- 1000

aggregate_mean <- N *
  mean_future_loss

aggregate_variance <- N *
  var_future_loss

aggregate_sd <- sqrt(
  aggregate_variance
)

c(
  Policies = N,
  Aggregate_Reserve = aggregate_mean,
  Aggregate_Variance = aggregate_variance,
  Aggregate_SD = aggregate_sd
)
#>           Policies  Aggregate_Reserve Aggregate_Variance       Aggregate_SD 
#>       1.000000e+03       8.569546e+06       3.448302e+11       5.872225e+05
```

### Normal Approximation

For a sufficiently large portfolio of independent policies, the Central
Limit Theorem provides the approximation

``` math
S_N
\approx
\mathcal{N}
\left(
N\mu_L,
N\sigma_L^2
\right).
```

The approximate aggregate VaR is

``` math
\operatorname{VaR}_{\alpha}(S_N)
\approx
N\mu_L+
z_{\alpha}\sqrt{N}\sigma_L.
```

For a normal distribution, the corresponding TVaR is

``` math
\operatorname{TVaR}_{\alpha}(S_N)
\approx
N\mu_L+
\sqrt{N}\sigma_L
\frac{\phi(z_{\alpha})}{1-\alpha}.
```

``` r

alpha <- 0.995

z_alpha <- qnorm(alpha)

portfolio_var_normal <-
  aggregate_mean +
  z_alpha * aggregate_sd

portfolio_tvar_normal <-
  aggregate_mean +
  aggregate_sd *
    dnorm(z_alpha) / (1 - alpha)

c(
  Aggregate_Reserve = aggregate_mean,

  VaR_995 = portfolio_var_normal,

  TVaR_995 = portfolio_tvar_normal,

  VaR_Margin =
    portfolio_var_normal - aggregate_mean,

  TVaR_Margin =
    portfolio_tvar_normal - aggregate_mean
)
#> Aggregate_Reserve           VaR_995          TVaR_995        VaR_Margin 
#>           8569546          10082131          10267763           1512585 
#>       TVaR_Margin 
#>           1698217
```

The differences between these risk measures and the aggregate reserve
provide illustrative lifetime risk margins.

They are not prescribed regulatory capital requirements.

### Simulating Aggregate Portfolio Losses

Instead of simulating each policy separately, we can simulate the number
of policies associated with each possible future lifetime.

For independent policies, these counts follow a multinomial
distribution.

This provides an efficient method for simulating aggregate losses in a
homogeneous portfolio.

``` r

simulate_portfolio_loss <- function(
    N,
    n_sim,
    loss,
    probability
) {

  counts <- rmultinom(
    n = n_sim,
    size = N,
    prob = probability
  )

  as.numeric(
    crossprod(loss, counts)
  )
}
```

``` r

set.seed(456)

portfolio_sim <- simulate_portfolio_loss(
  N = N,
  n_sim = 20000,
  loss = loss_future$Loss,
  probability = loss_future$Probability
)
```

We compare the simulated aggregate moments with their theoretical
values.

``` r

portfolio_moments <- data.frame(
  Measure = c(
    "Mean",
    "Standard Deviation"
  ),

  Theoretical = c(
    aggregate_mean,
    aggregate_sd
  ),

  Simulated = c(
    mean(portfolio_sim),
    sd(portfolio_sim)
  )
)

knitr::kable(
  portfolio_moments,
  digits = 2
)
```

| Measure            | Theoretical | Simulated |
|:-------------------|------------:|----------:|
| Mean               |   8569545.8 | 8568502.9 |
| Standard Deviation |    587222.5 |  587386.8 |

### Comparing Simulated and Normal Distributions

``` r

portfolio_data <- data.frame(
  Loss = portfolio_sim
)

ggplot(
  portfolio_data,
  aes(x = Loss)
) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 60,
    fill = "#93C5FD",
    color = "white"
  ) +
  stat_function(
    fun = dnorm,
    args = list(
      mean = aggregate_mean,
      sd = aggregate_sd
    ),
    color = "#2166AC",
    linewidth = 1
  ) +
  geom_vline(
    xintercept = portfolio_var_normal,
    color = "#B2182B",
    linetype = "dashed",
    linewidth = 1
  ) +
  scale_x_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Aggregate Portfolio Loss Distribution",
    subtitle = "Normal approximation and illustrative 99.5% VaR",
    x = "Aggregate Present Value of Future Loss",
    y = "Density"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-42-1.png)

### Comparing Portfolio Tail Risk Measures

``` r

simulation_probability <- rep(
  1 / length(portfolio_sim),
  length(portfolio_sim)
)

portfolio_var_sim <- weighted_var(
  portfolio_sim,
  simulation_probability,
  alpha
)

portfolio_tvar_sim <- weighted_tvar(
  portfolio_sim,
  simulation_probability,
  alpha
)

portfolio_tail_comparison <- data.frame(
  Measure = c(
    "VaR",
    "TVaR"
  ),

  Normal_Approximation = c(
    portfolio_var_normal,
    portfolio_tvar_normal
  ),

  Simulation = c(
    portfolio_var_sim,
    portfolio_tvar_sim
  )
)

knitr::kable(
  portfolio_tail_comparison,
  digits = 2
)
```

| Measure | Normal_Approximation | Simulation |
|:--------|---------------------:|-----------:|
| VaR     |             10082131 |   10110940 |
| TVaR    |             10267763 |   10260735 |

The accuracy of the normal approximation depends on portfolio size and
the shape of the underlying loss distribution.

Simulation-based estimates of extreme tail measures may also exhibit
substantial sampling variability.

## Diversification and Portfolio Size

Although aggregate loss variance increases with portfolio size,
uncertainty per policy decreases under independence.

The average loss per policy is

``` math
\overline{L}_N
=
\frac{S_N}{N}.
```

Its expected value is

``` math
\operatorname{E}[\overline{L}_N]
=
\mu_L,
```

and its variance is

``` math
\operatorname{Var}(\overline{L}_N)
=
\frac{\sigma_L^2}{N}.
```

Consequently,

``` math
\operatorname{SD}(\overline{L}_N)
=
\frac{\sigma_L}{\sqrt{N}}.
```

### Comparing Portfolio Sizes

``` r

portfolio_sizes <- c(
  1, 5, 10, 25, 50,
  100, 250, 500,
  1000, 2500, 5000, 10000
)

diversification <- data.frame(
  Policies = portfolio_sizes,

  Aggregate_Mean =
    portfolio_sizes *
    mean_future_loss,

  Aggregate_SD =
    sqrt(portfolio_sizes) *
    sd_future_loss,

  Mean_Per_Policy =
    mean_future_loss,

  SD_Per_Policy =
    sd_future_loss /
    sqrt(portfolio_sizes)
)

diversification$Margin_Per_Policy <-
  qnorm(0.995) *
  diversification$SD_Per_Policy

knitr::kable(
  diversification,
  digits = 2
)
```

| Policies | Aggregate_Mean | Aggregate_SD | Mean_Per_Policy | SD_Per_Policy | Margin_Per_Policy |
|---:|---:|---:|---:|---:|---:|
| 1 | 8569.55 | 18569.61 | 8569.55 | 18569.61 | 47832.13 |
| 5 | 42847.73 | 41522.90 | 8569.55 | 8304.58 | 21391.18 |
| 10 | 85695.46 | 58722.25 | 8569.55 | 5872.22 | 15125.85 |
| 25 | 214238.65 | 92848.03 | 8569.55 | 3713.92 | 9566.43 |
| 50 | 428477.29 | 131306.94 | 8569.55 | 2626.14 | 6764.49 |
| 100 | 856954.58 | 185696.06 | 8569.55 | 1856.96 | 4783.21 |
| 250 | 2142386.46 | 293611.24 | 8569.55 | 1174.44 | 3025.17 |
| 500 | 4284772.91 | 415229.00 | 8569.55 | 830.46 | 2139.12 |
| 1000 | 8569545.83 | 587222.49 | 8569.55 | 587.22 | 1512.58 |
| 2500 | 21423864.57 | 928480.28 | 8569.55 | 371.39 | 956.64 |
| 5000 | 42847729.14 | 1313069.40 | 8569.55 | 262.61 | 676.45 |
| 10000 | 85695458.29 | 1856960.55 | 8569.55 | 185.70 | 478.32 |

### Standard Deviation per Policy

``` r

ggplot(
  diversification,
  aes(
    x = Policies,
    y = SD_Per_Policy
  )
) +
  geom_line(
    color = "#2166AC",
    linewidth = 1
  ) +
  geom_point(
    color = "#2166AC"
  ) +
  scale_x_log10() +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Diversification of Insurance Risk",
    subtitle = "Independent future lifetimes",
    x = "Number of Policies (Log Scale)",
    y = "Standard Deviation per Policy"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-45-1.png)

### Illustrative Risk Margin per Policy

``` r

ggplot(
  diversification,
  aes(
    x = Policies,
    y = Margin_Per_Policy
  )
) +
  geom_line(
    color = "#B2182B",
    linewidth = 1
  ) +
  geom_point(
    color = "#B2182B"
  ) +
  scale_x_log10() +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Illustrative Risk Margin per Policy",
    subtitle = "Normal approximation at the 99.5% confidence level",
    x = "Number of Policies (Log Scale)",
    y = "Additional Funds per Policy"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-46-1.png)

The normal approximation is included here to illustrate the scaling
relationship.

For small portfolios, exact or simulated aggregate loss distributions
may provide more appropriate tail risk estimates.

### Simulating Diversification

We simulate the average loss per policy for several portfolio sizes.

``` r

set.seed(789)

sizes_sim <- c(
  10, 100, 1000
)

diversification_sim <- do.call(

  rbind,

  lapply(
    sizes_sim,

    function(size) {

      data.frame(
        Policies = factor(
          size,
          levels = sizes_sim
        ),

        Average_Loss =
          simulate_portfolio_loss(
            N = size,
            n_sim = 5000,
            loss = loss_future$Loss,
            probability =
              loss_future$Probability
          ) / size
      )
    }
  )
)
```

``` r

ggplot(
  diversification_sim,
  aes(
    x = Policies,
    y = Average_Loss,
    fill = Policies
  )
) +
  geom_violin(
    trim = FALSE,
    scale = "width",
    show.legend = FALSE
  ) +
  geom_boxplot(
    width = 0.12,
    outlier.shape = NA,
    fill = "white"
  ) +
  geom_hline(
    yintercept = V,
    linetype = "dashed",
    color = "gray40"
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Distribution of Average Portfolio Loss",
    subtitle = "Dashed line indicates the expected loss per policy",
    x = "Number of Policies",
    y = "Average Present Value of Loss"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-48-1.png)

The distributions become more concentrated around the expected loss as
portfolio size increases.

This illustrates the statistical foundation of insurance risk pooling.

## Mortality Sensitivity Analysis

Insurance premiums and reserves depend on the mortality assumptions used
in actuarial valuation.

Changes in mortality can affect the expected timing of insurance
benefits, premium payments, and annuity payments.

We investigate the effect of alternative mortality assumptions by
modifying the annual probabilities of death in the original life table.

### Constructing Alternative Mortality Tables

We consider a proportional adjustment to annual mortality probabilities,

``` math
q_x^{*}
=
\min(1,mq_x),
```

where $`m`$ denotes a mortality multiplier.

A multiplier greater than one represents mortality deterioration,
whereas a multiplier less than one represents mortality improvement.

The final mortality probability is retained at one to preserve the
finite limiting age.

``` r

base_qx <- qx_tab(
  lt,
  x = x_vals
)
```

We define a function that constructs an alternative life table from a
specified mortality multiplier.

``` r

mortality_scenario_table <- function(
    multiplier,
    ages = x_vals,
    qx_base = base_qx,
    radix = 100000
) {

  if (
    length(multiplier) != 1 ||
    !is.finite(multiplier) ||
    multiplier <= 0
  ) {
    stop("The mortality multiplier must be positive.")
  }

  qx_new <- pmin(
    1,
    multiplier * qx_base
  )

  qx_new[length(qx_new)] <- 1

  lx_new <- radix * c(
    1,
    cumprod(1 - qx_new)
  )

  life_table(
    x = c(
      ages,
      max(ages) + 1
    ),
    lx = lx_new
  )
}
```

For example, a mortality multiplier of 1.20 increases the original
annual mortality probabilities by 20%, subject to the probability cap
and terminal-age convention.

``` r

lt_high_mortality <-
  mortality_scenario_table(
    multiplier = 1.20
  )

lt_low_mortality <-
  mortality_scenario_table(
    multiplier = 0.80
  )
```

These scenarios represent illustrative changes in mortality assumptions.

They are not calibrated mortality forecasts.

### Comparing Mortality Curves

``` r

mortality_ages <- 40:100

mortality_comparison <- rbind(

  data.frame(
    x = mortality_ages,
    Scenario = "20% Lower Mortality",
    qx = qx_tab(
      lt_low_mortality,
      x = mortality_ages
    )
  ),

  data.frame(
    x = mortality_ages,
    Scenario = "Baseline Mortality",
    qx = qx_tab(
      lt,
      x = mortality_ages
    )
  ),

  data.frame(
    x = mortality_ages,
    Scenario = "20% Higher Mortality",
    qx = qx_tab(
      lt_high_mortality,
      x = mortality_ages
    )
  )
)

ggplot(
  mortality_comparison,
  aes(
    x = x,
    y = qx,
    color = Scenario
  )
) +
  geom_line(linewidth = 1) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Alternative Mortality Assumptions",
    x = "Age",
    y = "Annual Probability of Death",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-52-1.png)

### Effect of Mortality on Insurance Premiums

We calculate whole life net premiums under alternative mortality
multipliers.

``` r

mortality_multipliers <- seq(
  0.70,
  1.30,
  by = 0.05
)

mortality_premium <- data.frame(
  Multiplier = mortality_multipliers,

  Net_Premium = vapply(

    mortality_multipliers,

    function(multiplier) {

      tbl_new <-
        mortality_scenario_table(
          multiplier
        )

      B * Px(
        x = x,
        i = i,
        tbl = tbl_new
      )
    },

    numeric(1)
  )
)

mortality_premium$Relative_Change <-
  mortality_premium$Net_Premium / P - 1
```

``` r

ggplot(
  mortality_premium,
  aes(
    x = Multiplier,
    y = Net_Premium
  )
) +
  geom_line(
    color = "#2166AC",
    linewidth = 1
  ) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Whole Life Premium Sensitivity to Mortality",
    x = "Mortality Multiplier",
    y = "Annual Net Premium"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-54-1.png)

Higher mortality generally increases the expected present value of whole
life insurance benefits and reduces the expected present value of future
premium payments.

Both effects increase the equivalence premium under the assumptions
considered here.

### Effect of Mortality on Existing Policy Reserves

For an existing insurance contract, the contractual premium remains
fixed.

The reserve under an alternative mortality assumption is

``` math
{}_tV_x^{*}
=
BA_{x+t}^{*}
-
P\ddot{a}_{x+t}^{*}.
```

``` r

mortality_reserve <- data.frame(
  Multiplier = mortality_multipliers,

  Reserve = vapply(

    mortality_multipliers,

    function(multiplier) {

      tbl_new <-
        mortality_scenario_table(
          multiplier
        )

      B * Ax(
        x = x + t,
        i = i,
        tbl = tbl_new
      ) -
        P * adotx(
          x = x + t,
          i = i,
          tbl = tbl_new
        )
    },

    numeric(1)
  )
)

mortality_reserve$Reserve_Change <-
  mortality_reserve$Reserve - V
```

``` r

ggplot(
  mortality_reserve,
  aes(
    x = Multiplier,
    y = Reserve
  )
) +
  geom_line(
    color = "#B2182B",
    linewidth = 1
  ) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_hline(
    yintercept = V,
    linetype = "dotted",
    color = "gray50"
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Reserve Sensitivity to Mortality",
    subtitle = "Original contractual premium held fixed",
    x = "Mortality Multiplier",
    y = "Net Premium Reserve"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-56-1.png)

The distinction between pricing and reserving sensitivity is important.

When pricing new business, the premium may be recalculated under the
alternative assumptions.

When valuing existing business, the original contractual premium
generally remains fixed.

## Mortality Risk and Longevity Risk

Changes in mortality affect different insurance products in different
ways.

For example, higher mortality generally increases the present value of
whole life insurance benefits but reduces the present value of life
annuity payments.

Conversely, mortality improvement generally reduces whole life insurance
benefit values but increases life annuity values.

### Comparing Insurance and Annuity Values

We consider an individual aged 65.

``` r

age_compare <- 65

A_baseline <- Ax(
  x = age_compare,
  i = i,
  tbl = lt
)

adot_baseline <- adotx(
  x = age_compare,
  i = i,
  tbl = lt
)

product_mortality <- do.call(

  rbind,

  lapply(

    mortality_multipliers,

    function(multiplier) {

      tbl_new <-
        mortality_scenario_table(
          multiplier
        )

      A_new <- Ax(
        x = age_compare,
        i = i,
        tbl = tbl_new
      )

      adot_new <- adotx(
        x = age_compare,
        i = i,
        tbl = tbl_new
      )

      data.frame(
        Multiplier = multiplier,

        Product = c(
          "Whole Life Insurance",
          "Whole Life Annuity"
        ),

        Relative_Value = c(
          A_new / A_baseline,
          adot_new / adot_baseline
        )
      )
    }
  )
)
```

``` r

ggplot(
  product_mortality,
  aes(
    x = Multiplier,
    y = Relative_Value - 1,
    color = Product
  )
) +
  geom_line(linewidth = 1) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  scale_color_manual(
    values = c(
      "Whole Life Insurance" = "#B2182B",
      "Whole Life Annuity" = "#2166AC"
    )
  ) +
  labs(
    title = "Mortality and Longevity Risk",
    subtitle = "Relative changes in benefit present values at age 65",
    x = "Mortality Multiplier",
    y = "Change Relative to Baseline",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-58-1.png)

The opposing sensitivities illustrate the potential for natural hedging
between insurance and annuity obligations.

### Natural Hedging Between Insurance and Annuities

The whole life insurance and annuity-due values satisfy

``` math
A_x+d\ddot{a}_x=1.
```

Consider a whole life insurance benefit of $`B`$ and an annual life
annuity-due payment of $`R`$.

The combined expected present value of benefits is

``` math
W_x=BA_x+R\ddot{a}_x.
```

If

``` math
R=Bd,
```

then

``` math
W_x=B.
```

Under the simplified model, this combination eliminates sensitivity of
the combined benefit present value to mortality.

``` r

B_hedge <- 100000

R_hedge <- B_hedge * d

hedge_analysis <- do.call(

  rbind,

  lapply(

    mortality_multipliers,

    function(multiplier) {

      tbl_new <-
        mortality_scenario_table(
          multiplier
        )

      A_new <- Ax(
        x = age_compare,
        i = i,
        tbl = tbl_new
      )

      adot_new <- adotx(
        x = age_compare,
        i = i,
        tbl = tbl_new
      )

      data.frame(
        Multiplier = multiplier,

        Insurance = B_hedge * A_new,

        Annuity = R_hedge * adot_new,

        Combined = B_hedge * A_new +
          R_hedge * adot_new
      )
    }
  )
)
```

``` r

hedge_long <- rbind(

  data.frame(
    Multiplier = hedge_analysis$Multiplier,
    Component = "Insurance",
    Value = hedge_analysis$Insurance
  ),

  data.frame(
    Multiplier = hedge_analysis$Multiplier,
    Component = "Annuity",
    Value = hedge_analysis$Annuity
  ),

  data.frame(
    Multiplier = hedge_analysis$Multiplier,
    Component = "Combined",
    Value = hedge_analysis$Combined
  )
)

ggplot(
  hedge_long,
  aes(
    x = Multiplier,
    y = Value,
    color = Component
  )
) +
  geom_line(linewidth = 1) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  scale_color_manual(
    values = c(
      "Insurance" = "#B2182B",
      "Annuity" = "#2166AC",
      "Combined" = "#0D9488"
    )
  ) +
  labs(
    title = "Illustration of Natural Mortality Hedging",
    x = "Mortality Multiplier",
    y = "Expected Present Value of Benefits",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-60-1.png)

The exact cancellation follows from the insurance-annuity identity under
the assumed payment timing and fixed interest rate.

Actual insurance and annuity portfolios may differ in mortality
experience, policyholder characteristics, expenses, benefit timing, and
other risk factors.

Consequently, natural hedging may reduce, but generally does not
eliminate, mortality and longevity risk in practice.

## Interest Rate Sensitivity Analysis

Interest rates influence the present value of future insurance benefits,
premiums, and annuity payments.

We examine the effect of alternative interest rates on insurance pricing
and valuation.

### Premium Sensitivity

``` r

interest_rates <- seq(
  0.01,
  0.10,
  by = 0.005
)

interest_premium <- data.frame(
  i = interest_rates,

  Net_Premium = vapply(

    interest_rates,

    function(rate) {

      B * Px(
        x = x,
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
  interest_premium,
  aes(
    x = i,
    y = Net_Premium
  )
) +
  geom_line(
    color = "#2166AC",
    linewidth = 1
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
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Net Premium Sensitivity to Interest Rates",
    x = "Pricing Interest Rate",
    y = "Annual Net Premium"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-62-1.png)

### Reserve Sensitivity

For an existing policy, the original contractual premium remains fixed.

``` r

interest_reserve <- data.frame(
  i = interest_rates,

  Reserve = vapply(

    interest_rates,

    function(rate) {

      B * Ax(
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
)

interest_reserve$Reserve_Change <-
  interest_reserve$Reserve - V
```

``` r

ggplot(
  interest_reserve,
  aes(
    x = i,
    y = Reserve
  )
) +
  geom_line(
    color = "#B2182B",
    linewidth = 1
  ) +
  geom_vline(
    xintercept = i,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_hline(
    yintercept = V,
    linetype = "dotted",
    color = "gray50"
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Reserve Sensitivity to Interest Rates",
    subtitle = "Original contractual premium held fixed",
    x = "Valuation Interest Rate",
    y = "Net Premium Reserve"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-64-1.png)

### Local Interest Rate Sensitivity

A numerical approximation to the first derivative of the reserve with
respect to interest is

``` math
\frac{\partial V}{\partial i}
\approx
\frac{
V(i+h)-V(i-h)
}{
2h
}.
```

We define a function for the prospective reserve with the contractual
premium held fixed.

``` r

reserve_at_rate <- function(rate) {

  B * Ax(
    x = x + t,
    i = rate,
    tbl = lt
  ) -
    P * adotx(
      x = x + t,
      i = rate,
      tbl = lt
    )
}
```

``` r

h <- 0.0001

reserve_derivative <- (
  reserve_at_rate(i + h) -
    reserve_at_rate(i - h)
) / (2 * h)

reserve_derivative
#> [1] -319894.6
```

The approximate change in the reserve associated with a one-basis-point
increase in the interest rate is

``` r

reserve_derivative * 0.0001
#> [1] -31.98946
```

The approximate change associated with a 100-basis-point increase is

``` r

reserve_derivative * 0.01
#> [1] -3198.946
```

The derivative provides a local measure of interest rate sensitivity.

Its accuracy as a linear approximation may decrease for larger changes
in interest rates.

### Reserve Duration and Convexity

For a nonzero reserve, we define the relative interest rate sensitivity

``` math
D_V
=
-\frac{1}{V}
\frac{\partial V}{\partial i}.
```

A corresponding measure of relative convexity is

``` math
C_V
=
\frac{1}{V}
\frac{\partial^2V}{\partial i^2}.
```

The second derivative can be approximated by

``` math
\frac{\partial^2V}{\partial i^2}
\approx
\frac{
V(i+h)-2V(i)+V(i-h)
}{
h^2
}.
```

``` r

reserve_second_derivative <- (
  reserve_at_rate(i + h) -
    2 * reserve_at_rate(i) +
    reserve_at_rate(i - h)
) / h^2

reserve_duration <- if (
  abs(V) > 1e-8
) {

  -reserve_derivative / V

} else {

  NA_real_
}

reserve_convexity <- if (
  abs(V) > 1e-8
) {

  reserve_second_derivative / V

} else {

  NA_real_
}

c(
  Reserve = V,
  First_Derivative = reserve_derivative,
  Second_Derivative =
    reserve_second_derivative,
  Relative_Duration = reserve_duration,
  Relative_Convexity = reserve_convexity
)
#>            Reserve   First_Derivative  Second_Derivative  Relative_Duration 
#>       8.569546e+03      -3.198946e+05       1.055628e+07       3.732923e+01 
#> Relative_Convexity 
#>       1.231837e+03
```

Because a prospective reserve represents the difference between benefit
and premium present values, its relative duration and convexity may
behave differently from those of conventional bonds.

These relative measures can also become unstable when the reserve is
close to zero.

### Comparing Linear and Quadratic Approximations

The second-order Taylor approximation is

``` math
V(i+\Delta i)
\approx
V(i)
+
V'(i)\Delta i
+
\frac{1}{2}
V''(i)(\Delta i)^2.
```

``` r

rate_changes <- seq(
  -0.03,
  0.03,
  by = 0.001
)

approximation_data <- data.frame(
  Rate_Change = rate_changes,

  Exact = vapply(
    i + rate_changes,
    reserve_at_rate,
    numeric(1)
  ),

  Linear =
    V + reserve_derivative *
    rate_changes,

  Quadratic =
    V + reserve_derivative *
    rate_changes +
    0.5 *
    reserve_second_derivative *
    rate_changes^2
)
```

``` r

approximation_long <- rbind(

  data.frame(
    Rate_Change = rate_changes,
    Method = "Exact",
    Reserve = approximation_data$Exact
  ),

  data.frame(
    Rate_Change = rate_changes,
    Method = "Linear",
    Reserve = approximation_data$Linear
  ),

  data.frame(
    Rate_Change = rate_changes,
    Method = "Quadratic",
    Reserve = approximation_data$Quadratic
  )
)

ggplot(
  approximation_long,
  aes(
    x = Rate_Change,
    y = Reserve,
    color = Method,
    linetype = Method
  )
) +
  geom_line(linewidth = 1) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Approximating Reserve Interest Rate Sensitivity",
    x = "Change in Interest Rate",
    y = "Prospective Reserve",
    color = NULL,
    linetype = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-71-1.png)

The quadratic approximation incorporates curvature in the relationship
between the reserve and interest rates.

## Joint Mortality and Interest Rate Sensitivity

Actuarial assumptions may change simultaneously.

We examine the combined effect of mortality and interest rate changes on
the reserve of an existing insurance contract.

``` r

scenario_grid <- expand.grid(
  Mortality_Multiplier = seq(
    0.70,
    1.30,
    by = 0.05
  ),

  Interest_Rate = seq(
    0.03,
    0.09,
    by = 0.005
  )
)
```

We construct the mortality tables once for each distinct mortality
multiplier.

``` r

unique_multipliers <- sort(
  unique(
    scenario_grid$Mortality_Multiplier
  )
)

mortality_tables <- lapply(
  unique_multipliers,
  mortality_scenario_table
)

scenario_grid$Reserve <- mapply(

  function(multiplier, rate) {

    tbl_new <- mortality_tables[[
      match(
        multiplier,
        unique_multipliers
      )
    ]]

    B * Ax(
      x = x + t,
      i = rate,
      tbl = tbl_new
    ) -
      P * adotx(
        x = x + t,
        i = rate,
        tbl = tbl_new
      )
  },

  scenario_grid$Mortality_Multiplier,

  scenario_grid$Interest_Rate
)

scenario_grid$Reserve_Change <-
  scenario_grid$Reserve - V
```

``` r

ggplot(
  scenario_grid,
  aes(
    x = Interest_Rate,
    y = Mortality_Multiplier,
    fill = Reserve_Change
  )
) +
  geom_tile() +
  geom_point(
    data = data.frame(
      Interest_Rate = i,
      Mortality_Multiplier = 1
    ),
    aes(
      x = Interest_Rate,
      y = Mortality_Multiplier
    ),
    inherit.aes = FALSE,
    shape = 21,
    size = 3,
    fill = "white",
    color = "black"
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    labels = scales::label_dollar()
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Joint Mortality and Interest Rate Sensitivity",
    subtitle = "White point indicates the baseline assumptions",
    x = "Valuation Interest Rate",
    y = "Mortality Multiplier",
    fill = "Reserve Change"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-74-1.png)

The heatmap illustrates how alternative combinations of mortality and
interest assumptions affect the remaining insurance obligation.

Joint sensitivity analysis can reveal financial effects that may not be
apparent when assumptions are examined individually.

## Expense Risk

Insurance expenses represent another important source of financial
uncertainty.

We extend the previous net premium model to incorporate the expense
assumptions introduced in the article on gross premiums and reserves.

``` r

alpha_0 <- 0.75

alpha_r <- 0.10

e_0 <- 150

e_r <- 40

settlement <- 250
```

The gross equivalence premium is

``` r

G <- Gx(
  x = x,
  i = i,
  benefit = B,
  first_premium_pct = alpha_0,
  renewal_premium_pct = alpha_r,
  first_policy_exp = e_0,
  renewal_policy_exp = e_r,
  settlement_exp = settlement,
  tbl = lt
)

G
#> [1] 991.1776
```

The baseline gross premium reserve is

``` r

V_gross <- tVGx(
  x = x,
  t = t,
  i = i,
  G = G,
  benefit = B,
  renewal_premium_pct = alpha_r,
  renewal_policy_exp = e_r,
  settlement_exp = settlement,
  tbl = lt
)

V_gross
#> [1] 7901.341
```

### Gross Reserve Sensitivity to Renewal Expenses

Suppose fixed renewal expenses increase relative to the original
assumptions.

``` r

expense_multipliers <- seq(
  0.50,
  2,
  by = 0.05
)

expense_risk <- data.frame(
  Multiplier = expense_multipliers,

  Gross_Reserve = vapply(

    expense_multipliers,

    function(multiplier) {

      tVGx(
        x = x,
        t = t,
        i = i,
        G = G,
        benefit = B,
        renewal_premium_pct = alpha_r,
        renewal_policy_exp =
          multiplier * e_r,
        settlement_exp = settlement,
        tbl = lt
      )
    },

    numeric(1)
  )
)

expense_risk$Reserve_Change <-
  expense_risk$Gross_Reserve -
  V_gross
```

``` r

ggplot(
  expense_risk,
  aes(
    x = Multiplier,
    y = Reserve_Change
  )
) +
  geom_line(
    color = "#D97706",
    linewidth = 1
  ) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Gross Reserve Sensitivity to Fixed Expenses",
    subtitle = "Original gross premium held fixed",
    x = "Renewal Expense Multiplier",
    y = "Change in Gross Premium Reserve"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-79-1.png)

Under the assumed expense structure, the relationship is linear because
future fixed renewal expenses enter the gross reserve formula linearly.

### Expense Inflation

The preceding examples assume a constant fixed renewal expense.

In practice, expenses may increase over time because of inflation.

Suppose the fixed renewal expense at the valuation date is $`e_r`$ and
grows at an annual rate $`g`$.

The expected present value of future fixed renewal expenses is

``` math
\operatorname{EPV}(E)
=
e_r
\sum_{k=0}^{\omega-y-1}
v^k(1+g)^k{}_kp_y,
```

where $`y=x+t`$.

``` r

expense_inflation_pv <- function(
    age,
    i,
    g,
    expense,
    tbl,
    omega
) {

  k <- 0:(omega - age - 1)

  survival <- lx(
    tbl,
    x = age + k
  ) / lx(
    tbl,
    x = age
  )

  sum(
    expense *
      ((1 + g) / (1 + i))^k *
      survival
  )
}
```

When the expense inflation rate is zero, the expected present value
reduces to the ordinary annuity-due expense present value.

``` r

all.equal(

  expense_inflation_pv(
    age = x + t,
    i = i,
    g = 0,
    expense = e_r,
    tbl = lt,
    omega = omega
  ),

  e_r * adotx(
    x = x + t,
    i = i,
    tbl = lt
  )
)
#> [1] TRUE
```

We now consider alternative expense inflation rates.

``` r

inflation_rates <- seq(
  0,
  0.06,
  by = 0.005
)

expense_inflation <- data.frame(
  Inflation = inflation_rates,

  Expense_PV = vapply(

    inflation_rates,

    function(g) {

      expense_inflation_pv(
        age = x + t,
        i = i,
        g = g,
        expense = e_r,
        tbl = lt,
        omega = omega
      )
    },

    numeric(1)
  )
)

expense_inflation$Gross_Reserve <-
  V_gross +
  expense_inflation$Expense_PV -
  e_r * adotx(
    x = x + t,
    i = i,
    tbl = lt
  )
```

``` r

ggplot(
  expense_inflation,
  aes(
    x = Inflation,
    y = Gross_Reserve
  )
) +
  geom_line(
    color = "#D97706",
    linewidth = 1
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Gross Reserve Sensitivity to Expense Inflation",
    x = "Annual Renewal Expense Inflation Rate",
    y = "Gross Premium Reserve"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-83-1.png)

Expense inflation is particularly relevant for long-duration insurance
contracts because expenses may continue for many years.

## Integrated Scenario Analysis

Scenario analysis evaluates financial outcomes under alternative
combinations of assumptions.

We consider simultaneous changes in mortality, interest rates, and
future expenses.

The original gross premium remains fixed throughout the analysis.

### Defining Alternative Scenarios

``` r

scenarios <- data.frame(
  Scenario = c(
    "Baseline",
    "Mortality Improvement",
    "Mortality Deterioration",
    "Lower Interest Rates",
    "Higher Interest Rates",
    "Expense Increase",
    "Combined Adverse Scenario",
    "Combined Favorable Scenario"
  ),

  Mortality_Multiplier = c(
    1.00,
    0.85,
    1.15,
    1.00,
    1.00,
    1.00,
    1.20,
    0.85
  ),

  Interest_Rate = c(
    0.06,
    0.06,
    0.06,
    0.04,
    0.08,
    0.06,
    0.04,
    0.08
  ),

  Expense_Multiplier = c(
    1.00,
    1.00,
    1.00,
    1.00,
    1.00,
    1.25,
    1.25,
    0.90
  )
)

knitr::kable(
  scenarios,
  digits = 3
)
```

| Scenario | Mortality_Multiplier | Interest_Rate | Expense_Multiplier |
|:---|---:|---:|---:|
| Baseline | 1.00 | 0.06 | 1.00 |
| Mortality Improvement | 0.85 | 0.06 | 1.00 |
| Mortality Deterioration | 1.15 | 0.06 | 1.00 |
| Lower Interest Rates | 1.00 | 0.04 | 1.00 |
| Higher Interest Rates | 1.00 | 0.08 | 1.00 |
| Expense Increase | 1.00 | 0.06 | 1.25 |
| Combined Adverse Scenario | 1.20 | 0.04 | 1.25 |
| Combined Favorable Scenario | 0.85 | 0.08 | 0.90 |

The scenarios are illustrative and do not represent regulatory stress
testing requirements.

The expense multiplier applies to fixed renewal and settlement expenses.
The premium-related expense rate remains unchanged.

### Calculating Scenario Reserves

``` r

scenarios$Gross_Reserve <- mapply(

  function(
      mortality,
      rate,
      expense
  ) {

    tbl_new <-
      mortality_scenario_table(
        mortality
      )

    tVGx(
      x = x,
      t = t,
      i = rate,
      G = G,
      benefit = B,
      renewal_premium_pct = alpha_r,
      renewal_policy_exp =
        expense * e_r,
      settlement_exp =
        expense * settlement,
      tbl = tbl_new
    )
  },

  scenarios$Mortality_Multiplier,

  scenarios$Interest_Rate,

  scenarios$Expense_Multiplier
)

scenarios$Reserve_Change <-
  scenarios$Gross_Reserve -
  V_gross

scenarios$Relative_Change <- if (
  abs(V_gross) > 1e-8
) {

  scenarios$Reserve_Change /
    V_gross

} else {

  rep(
    NA_real_,
    nrow(scenarios)
  )
}

knitr::kable(
  scenarios,
  digits = 3
)
```

| Scenario | Mortality_Multiplier | Interest_Rate | Expense_Multiplier | Gross_Reserve | Reserve_Change | Relative_Change |
|:---|---:|---:|---:|---:|---:|---:|
| Baseline | 1.00 | 0.06 | 1.00 | 7901.341 | 0.000 | 0.000 |
| Mortality Improvement | 0.85 | 0.06 | 1.00 | 6092.396 | -1808.946 | -0.229 |
| Mortality Deterioration | 1.15 | 0.06 | 1.00 | 9553.838 | 1652.496 | 0.209 |
| Lower Interest Rates | 1.00 | 0.04 | 1.00 | 16875.346 | 8974.004 | 1.136 |
| Higher Interest Rates | 1.00 | 0.08 | 1.00 | 3302.539 | -4598.803 | -0.582 |
| Expense Increase | 1.00 | 0.06 | 1.25 | 8055.280 | 153.938 | 0.019 |
| Combined Adverse Scenario | 1.20 | 0.04 | 1.25 | 19663.201 | 11761.860 | 1.489 |
| Combined Favorable Scenario | 0.85 | 0.08 | 0.90 | 1821.651 | -6079.691 | -0.769 |

### Visualizing Scenario Impacts

``` r

scenarios$Impact <- ifelse(
  scenarios$Reserve_Change > 1e-6,
  "Reserve Increase",
  ifelse(
    scenarios$Reserve_Change < -1e-6,
    "Reserve Decrease",
    "No Material Change"
  )
)

ggplot(
  scenarios,
  aes(
    x = reorder(
      Scenario,
      Reserve_Change
    ),
    y = Reserve_Change,
    fill = Impact
  )
) +
  geom_col(width = 0.7) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "Reserve Increase" = "#B2182B",
      "Reserve Decrease" = "#2166AC",
      "No Material Change" = "gray60"
    )
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Gross Reserve Scenario Analysis",
    subtitle = "Changes relative to the baseline valuation",
    x = NULL,
    y = "Change in Gross Premium Reserve",
    fill = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-86-1.png)

The scenario analysis identifies the financial impact of different
combinations of actuarial assumptions.

An increase in the liability reserve is adverse from the perspective of
the liability valuation alone.

A complete assessment of insurer financial condition must also consider
the corresponding changes in asset values.

## Stress Testing

Stress testing examines the consequences of specified adverse changes in
assumptions.

Unlike local sensitivity analysis, stress testing may consider
relatively large changes in one or more risk factors.

### Standardized Illustrative Shocks

We consider the following individual shocks:

- A 20% increase in mortality probabilities.
- A 200-basis-point reduction in interest rates.
- A 25% increase in fixed renewal and settlement expenses.

We also consider the combined effect of these shocks.

``` r

stress_scenarios <- data.frame(
  Scenario = c(
    "Mortality Stress",
    "Interest Rate Stress",
    "Expense Stress",
    "Combined Stress"
  ),

  Mortality_Multiplier = c(
    1.20, 1.00, 1.00, 1.20
  ),

  Interest_Rate = c(
    0.06, 0.04, 0.06, 0.04
  ),

  Expense_Multiplier = c(
    1.00, 1.00, 1.25, 1.25
  )
)
```

``` r

stress_scenarios$Gross_Reserve <- mapply(

  function(
      mortality,
      rate,
      expense
  ) {

    tbl_new <-
      mortality_scenario_table(
        mortality
      )

    tVGx(
      x = x,
      t = t,
      i = rate,
      G = G,
      benefit = B,
      renewal_premium_pct = alpha_r,
      renewal_policy_exp =
        expense * e_r,
      settlement_exp =
        expense * settlement,
      tbl = tbl_new
    )
  },

  stress_scenarios$Mortality_Multiplier,

  stress_scenarios$Interest_Rate,

  stress_scenarios$Expense_Multiplier
)

stress_scenarios$Impact <-
  stress_scenarios$Gross_Reserve -
  V_gross

knitr::kable(
  stress_scenarios,
  digits = 2
)
```

| Scenario | Mortality_Multiplier | Interest_Rate | Expense_Multiplier | Gross_Reserve | Impact |
|:---|---:|---:|---:|---:|---:|
| Mortality Stress | 1.2 | 0.06 | 1.00 | 10075.26 | 2173.92 |
| Interest Rate Stress | 1.0 | 0.04 | 1.00 | 16875.35 | 8974.00 |
| Expense Stress | 1.0 | 0.06 | 1.25 | 8055.28 | 153.94 |
| Combined Stress | 1.2 | 0.04 | 1.25 | 19663.20 | 11761.86 |

### Interaction Between Risk Factors

The combined impact of multiple shocks does not necessarily equal the
sum of their individual impacts.

``` r

sum_individual_impacts <- sum(
  stress_scenarios$Impact[
    stress_scenarios$Scenario !=
      "Combined Stress"
  ]
)

combined_impact <-
  stress_scenarios$Impact[
    stress_scenarios$Scenario ==
      "Combined Stress"
  ]

interaction_effect <-
  combined_impact -
  sum_individual_impacts

c(
  Sum_of_Individual_Impacts =
    sum_individual_impacts,

  Combined_Impact =
    combined_impact,

  Interaction_Effect =
    interaction_effect
)
#> Sum_of_Individual_Impacts           Combined_Impact        Interaction_Effect 
#>                11301.8613                11761.8599                  459.9986
```

The interaction effect arises because changes in actuarial assumptions
may affect the same cash flows simultaneously.

Consequently, evaluating risk factors separately may not fully capture
their combined financial impact.

### Portfolio-Level Stress Impact

For a homogeneous portfolio of 1,000 surviving policies, the aggregate
reserve impact under each scenario is

``` r

stress_scenarios$Portfolio_Impact <-
  N * stress_scenarios$Impact

knitr::kable(
  stress_scenarios[
    ,
    c(
      "Scenario",
      "Impact",
      "Portfolio_Impact"
    )
  ],
  digits = 2
)
```

| Scenario             |   Impact | Portfolio_Impact |
|:---------------------|---------:|-----------------:|
| Mortality Stress     |  2173.92 |        2173918.3 |
| Interest Rate Stress |  8974.00 |        8974004.5 |
| Expense Stress       |   153.94 |         153938.5 |
| Combined Stress      | 11761.86 |       11761859.9 |

Unlike independent individual mortality fluctuations, a common change in
valuation assumptions affects the entire portfolio.

This distinction is important when analyzing systematic insurance risk.

## Systematic Risk and the Limits of Diversification

The preceding portfolio examples assume that future lifetimes are
independent under a fixed mortality model.

In practice, insured individuals may be exposed to common risk factors,
including changes in population mortality, medical advances, epidemics,
and economic conditions.

Such factors can introduce dependence between insurance losses.

### A Common Correlation Model

Suppose individual insurance losses have a common variance
$`\sigma_L^2`$ and a common pairwise correlation $`\rho`$.

Then

``` math
\operatorname{Var}(S_N)
=
N\sigma_L^2+
N(N-1)\rho\sigma_L^2.
```

Consequently,

``` math
\operatorname{Var}(\overline{L}_N)
=
\sigma_L^2
\left[
\frac{1-\rho}{N}
+
\rho
\right].
```

When $`\rho=0`$, the variance per policy converges to zero as portfolio
size increases.

When $`\rho>0`$,

``` math
\lim_{N\to\infty}
\operatorname{Var}(\overline{L}_N)
=
\rho\sigma_L^2.
```

Thus, positive dependence introduces a non-diversifiable component of
risk.

### Diversification Under Alternative Correlations

``` r

correlation_grid <- expand.grid(
  Policies = portfolio_sizes,

  Correlation = c(
    0,
    0.001,
    0.01,
    0.05
  )
)

correlation_grid$SD_Per_Policy <-
  sd_future_loss *
  sqrt(
    (
      1 -
        correlation_grid$Correlation
    ) /
      correlation_grid$Policies +
      correlation_grid$Correlation
  )

correlation_grid$Correlation_Label <-
  factor(
    paste0(
      "Correlation = ",
      correlation_grid$Correlation
    )
  )
```

``` r

ggplot(
  correlation_grid,
  aes(
    x = Policies,
    y = SD_Per_Policy,
    color = Correlation_Label
  )
) +
  geom_line(linewidth = 1) +
  scale_x_log10() +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Diversification Under Positive Dependence",
    x = "Number of Policies (Log Scale)",
    y = "Standard Deviation per Policy",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-92-1.png)

Even relatively small positive correlations can materially affect risk
in large insurance portfolios.

The common correlation model is a simplified moment-based illustration.
It does not specify a complete joint distribution of future insurance
losses.

## A Common Mortality Scenario Model

We now construct a simple probabilistic model for systematic mortality
uncertainty.

Suppose a common mortality scenario applies to all policies in the
portfolio.

Conditional on the mortality scenario, future lifetimes are independent.

Unconditionally, insurance losses are dependent because they share the
same mortality environment.

### Mortality Scenarios

We consider three possible mortality environments.

``` r

systematic_scenarios <- data.frame(
  Scenario = c(
    "Lower Mortality",
    "Baseline Mortality",
    "Higher Mortality"
  ),

  Multiplier = c(
    0.85,
    1.00,
    1.15
  ),

  Probability = c(
    0.20,
    0.60,
    0.20
  )
)

knitr::kable(
  systematic_scenarios
)
```

| Scenario           | Multiplier | Probability |
|:-------------------|-----------:|------------:|
| Lower Mortality    |       0.85 |         0.2 |
| Baseline Mortality |       1.00 |         0.6 |
| Higher Mortality   |       1.15 |         0.2 |

The probabilities are illustrative and are not estimated from historical
data.

The mortality scenario is assumed to persist throughout the remaining
lifetime of the portfolio.

### Conditional Loss Distributions

``` r

conditional_distributions <- lapply(

  systematic_scenarios$Multiplier,

  function(multiplier) {

    tbl_new <-
      mortality_scenario_table(
        multiplier
      )

    whole_life_loss_distribution(
      age = x + t,
      i = i,
      benefit = B,
      premium = P,
      tbl = tbl_new,
      omega = omega
    )
  }
)
```

We calculate the conditional mean and variance of future loss under each
scenario.

``` r

systematic_scenarios$Conditional_Mean <-
  vapply(

    conditional_distributions,

    function(dist) {

      sum(
        dist$Loss *
          dist$Probability
      )
    },

    numeric(1)
  )

systematic_scenarios$Conditional_Variance <-
  vapply(

    conditional_distributions,

    function(dist) {

      mu <- sum(
        dist$Loss *
          dist$Probability
      )

      sum(
        (dist$Loss - mu)^2 *
          dist$Probability
      )
    },

    numeric(1)
  )

knitr::kable(
  systematic_scenarios,
  digits = 2
)
```

| Scenario | Multiplier | Probability | Conditional_Mean | Conditional_Variance |
|:---|---:|---:|---:|---:|
| Lower Mortality | 0.85 | 0.2 | 6778.59 | 317764219 |
| Baseline Mortality | 1.00 | 0.6 | 8569.55 | 344830250 |
| Higher Mortality | 1.15 | 0.2 | 10205.61 | 368525502 |

### Law of Total Expectation

Let $`\Theta`$ denote the common mortality scenario.

The unconditional expected loss is

``` math
\operatorname{E}[L]
=
\operatorname{E}
\left[
\operatorname{E}[L\mid\Theta]
\right].
```

``` r

unconditional_mean <- sum(
  systematic_scenarios$Probability *
    systematic_scenarios$Conditional_Mean
)

unconditional_mean
#> [1] 8538.567
```

### Law of Total Variance

The unconditional variance is

``` math
\begin{aligned}
\operatorname{Var}(L)
={}&
\operatorname{E}
\left[
\operatorname{Var}(L\mid\Theta)
\right]\\
&+
\operatorname{Var}
\left[
\operatorname{E}(L\mid\Theta)
\right].
\end{aligned}
```

The first component represents expected individual mortality variation
conditional on the mortality environment.

The second component represents variation in expected loss across
mortality environments.

``` r

individual_variance <- sum(
  systematic_scenarios$Probability *
    systematic_scenarios$Conditional_Variance
)

systematic_variance <- sum(
  systematic_scenarios$Probability *
    (
      systematic_scenarios$Conditional_Mean -
        unconditional_mean
    )^2
)

total_variance <-
  individual_variance +
  systematic_variance

c(
  Individual_Variance =
    individual_variance,

  Systematic_Variance =
    systematic_variance,

  Total_Variance =
    total_variance
)
#> Individual_Variance Systematic_Variance      Total_Variance 
#>           344156094             1175890           345331984
```

### Aggregate Variance Under Systematic Risk

Conditional on the common mortality scenario, individual future losses
are independent.

The aggregate variance is therefore

``` math
\operatorname{Var}(S_N)
=
N
\operatorname{E}
\left[
\operatorname{Var}(L\mid\Theta)
\right]
+
N^2
\operatorname{Var}
\left[
\operatorname{E}(L\mid\Theta)
\right].
```

Dividing by $`N^2`$ gives

``` math
\operatorname{Var}(\overline{L}_N)
=
\frac{
\operatorname{E}
[
\operatorname{Var}(L\mid\Theta)
]
}{N}
+
\operatorname{Var}
[
\operatorname{E}(L\mid\Theta)
].
```

The individual risk component decreases with portfolio size.

The systematic risk component remains.

``` r

systematic_diversification <- data.frame(
  Policies = portfolio_sizes,

  Individual_Component =
    individual_variance /
    portfolio_sizes,

  Systematic_Component =
    systematic_variance
)

systematic_diversification$Total_Variance <-
  systematic_diversification$Individual_Component +
  systematic_diversification$Systematic_Component

systematic_diversification$Total_SD <-
  sqrt(
    systematic_diversification$Total_Variance
  )

systematic_diversification$Systematic_Share <-
  systematic_diversification$Systematic_Component /
  systematic_diversification$Total_Variance
```

### Individual and Systematic Risk Components

``` r

systematic_long <- rbind(

  data.frame(
    Policies = portfolio_sizes,
    Component = "Individual Risk",
    Variance =
      systematic_diversification$Individual_Component
  ),

  data.frame(
    Policies = portfolio_sizes,
    Component = "Systematic Risk",
    Variance =
      systematic_diversification$Systematic_Component
  )
)

ggplot(
  systematic_long,
  aes(
    x = Policies,
    y = Variance,
    color = Component
  )
) +
  geom_line(linewidth = 1) +
  scale_x_log10() +
  scale_color_manual(
    values = c(
      "Individual Risk" = "#2166AC",
      "Systematic Risk" = "#B2182B"
    )
  ) +
  labs(
    title = "Individual and Systematic Risk Components",
    x = "Number of Policies (Log Scale)",
    y = "Variance of Average Loss",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-99-1.png)

### Proportion of Risk Attributable to Systematic Factors

``` r

ggplot(
  systematic_diversification,
  aes(
    x = Policies,
    y = Systematic_Share
  )
) +
  geom_line(
    color = "#B2182B",
    linewidth = 1
  ) +
  scale_x_log10() +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Systematic Share of Portfolio Risk",
    x = "Number of Policies (Log Scale)",
    y = "Proportion of Variance"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-100-1.png)

As the portfolio grows, systematic mortality uncertainty can account for
an increasing proportion of the remaining risk.

This does not mean that systematic variance per policy increases.

Rather, the individual risk component is progressively diversified.

### Simulating Systematic Mortality Risk

We simulate the common mortality scenario first.

Conditional on that scenario, we simulate the aggregate losses of the
policies in the portfolio.

``` r

set.seed(2026)

n_systematic_sim <- 20000

scenario_draw <- sample(
  seq_len(
    nrow(systematic_scenarios)
  ),

  size = n_systematic_sim,

  replace = TRUE,

  prob = systematic_scenarios$Probability
)

systematic_portfolio_loss <- numeric(
  n_systematic_sim
)

for (
  j in seq_len(
    nrow(systematic_scenarios)
  )
) {

  selected <- which(
    scenario_draw == j
  )

  if (length(selected) > 0) {

    dist <-
      conditional_distributions[[j]]

    systematic_portfolio_loss[selected] <-
      simulate_portfolio_loss(
        N = N,
        n_sim = length(selected),
        loss = dist$Loss,
        probability = dist$Probability
      )
  }
}
```

The theoretical aggregate moments under the systematic risk model are

``` r

systematic_aggregate_mean <-
  N * unconditional_mean

systematic_aggregate_variance <-
  N * individual_variance +
  N^2 * systematic_variance

systematic_aggregate_sd <-
  sqrt(
    systematic_aggregate_variance
  )
```

We compare the theoretical and simulated moments.

``` r

systematic_moment_comparison <- data.frame(
  Measure = c(
    "Mean",
    "Standard Deviation"
  ),

  Theoretical = c(
    systematic_aggregate_mean,
    systematic_aggregate_sd
  ),

  Simulated = c(
    mean(systematic_portfolio_loss),
    sd(systematic_portfolio_loss)
  )
)

knitr::kable(
  systematic_moment_comparison,
  digits = 2
)
```

| Measure            | Theoretical | Simulated |
|:-------------------|------------:|----------:|
| Mean               |     8538567 |   8534589 |
| Standard Deviation |     1232901 |   1225783 |

### Comparing Independent and Systematic Risk Models

``` r

systematic_comparison <- rbind(

  data.frame(
    Model = "Fixed Mortality Model",
    Average_Loss = portfolio_sim / N
  ),

  data.frame(
    Model = "Common Mortality Scenario Model",
    Average_Loss =
      systematic_portfolio_loss / N
  )
)

ggplot(
  systematic_comparison,
  aes(
    x = Average_Loss,
    color = Model,
    fill = Model
  )
) +
  geom_density(
    alpha = 0.15,
    linewidth = 1
  ) +
  scale_x_continuous(
    labels = scales::label_dollar()
  ) +
  scale_color_manual(
    values = c(
      "Fixed Mortality Model" = "#2166AC",
      "Common Mortality Scenario Model" = "#B2182B"
    )
  ) +
  scale_fill_manual(
    values = c(
      "Fixed Mortality Model" = "#2166AC",
      "Common Mortality Scenario Model" = "#B2182B"
    )
  ) +
  labs(
    title = "Portfolio Loss Under Systematic Mortality Risk",
    subtitle = "Portfolio of 1,000 surviving insurance policies",
    x = "Average Present Value of Future Loss",
    y = "Estimated Density",
    color = NULL,
    fill = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-104-1.png)

The common mortality scenario model introduces additional uncertainty
into aggregate portfolio losses.

It may also change the unconditional expected loss because the expected
present value of future cash flows is generally a nonlinear function of
mortality probabilities.

### Comparing Portfolio Tail Risk

``` r

systematic_prob <- rep(
  1 / length(systematic_portfolio_loss),
  length(systematic_portfolio_loss)
)

systematic_var <- weighted_var(
  systematic_portfolio_loss,
  systematic_prob,
  alpha = 0.995
)

systematic_tvar <- weighted_tvar(
  systematic_portfolio_loss,
  systematic_prob,
  alpha = 0.995
)

systematic_tail_comparison <- data.frame(
  Measure = c(
    "Mean",
    "Standard Deviation",
    "VaR",
    "TVaR"
  ),

  Fixed_Mortality = c(
    mean(portfolio_sim),
    sd(portfolio_sim),
    portfolio_var_sim,
    portfolio_tvar_sim
  ),

  Common_Mortality_Scenario = c(
    mean(systematic_portfolio_loss),
    sd(systematic_portfolio_loss),
    systematic_var,
    systematic_tvar
  )
)

knitr::kable(
  systematic_tail_comparison,
  digits = 2
)
```

| Measure            | Fixed_Mortality | Common_Mortality_Scenario |
|:-------------------|----------------:|--------------------------:|
| Mean               |       8568502.9 |                   8534589 |
| Standard Deviation |        587386.8 |                   1225783 |
| VaR                |      10110939.5 |                  11375201 |
| TVaR               |      10260734.7 |                  11627759 |

The results illustrate the importance of considering both individual and
systematic sources of insurance risk.

The model is intended as a simple demonstration of conditional
independence and common-factor risk, rather than a calibrated stochastic
mortality model.

## Risk-Based Insurance Pricing

The equivalence principle determines a premium for which the expected
loss is zero.

Alternative pricing principles may incorporate additional allowances for
uncertainty, profitability, or adverse financial outcomes.

### Premium Loading

Suppose the charged premium is

``` math
P_{\theta}
=
(1+\theta)P,
```

where $`\theta`$ denotes a proportional premium loading.

The corresponding loss random variable is

``` math
L_0(\theta)
=
BZ_x-P_{\theta}Y_x.
```

Because $`P`$ satisfies the equivalence principle,

``` math
\operatorname{E}[L_0(\theta)]
=
-\theta BA_x.
```

A positive premium loading therefore produces a negative expected loss
under the assumed net premium model.

``` r

loading_levels <- seq(
  0,
  0.50,
  by = 0.01
)

pricing_risk <- do.call(

  rbind,

  lapply(

    loading_levels,

    function(theta) {

      premium <- (1 + theta) * P

      loss <-
        loss_issue$Insurance_PV -
        premium *
        loss_issue$Premium_PV / P

      measures <- risk_summary(
        loss,
        loss_issue$Probability,
        alpha = 0.95
      )

      data.frame(
        Loading = theta,

        Premium = premium,

        Expected_Profit =
          -unname(measures["Mean"]),

        SD =
          unname(measures["SD"]),

        Probability_of_Loss =
          unname(
            measures["Probability_of_Loss"]
          ),

        Expected_Positive_Loss =
          unname(
            measures["Expected_Positive_Loss"]
          ),

        VaR =
          unname(measures["VaR"]),

        TVaR =
          unname(measures["TVaR"])
      )
    }
  )
)
```

### Expected Profit and Standard Deviation

``` r

pricing_moments_long <- rbind(

  data.frame(
    Loading = pricing_risk$Loading,
    Measure = "Expected Profit",
    Value = pricing_risk$Expected_Profit
  ),

  data.frame(
    Loading = pricing_risk$Loading,
    Measure = "Standard Deviation",
    Value = pricing_risk$SD
  )
)

ggplot(
  pricing_moments_long,
  aes(
    x = Loading,
    y = Value,
    color = Measure
  )
) +
  geom_line(linewidth = 1) +
  facet_wrap(
    ~ Measure,
    scales = "free_y",
    ncol = 1
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Premium Loading and Loss Moments",
    x = "Premium Loading",
    y = "Amount",
    color = NULL
  ) +
  theme(
    legend.position = "none"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-107-1.png)

An increase in the premium can increase both expected profit and the
standard deviation of loss.

The increase in standard deviation does not necessarily indicate an
increase in adverse financial outcomes.

### Premium Loading and Probability of Loss

``` r

ggplot(
  pricing_risk,
  aes(
    x = Loading,
    y = Probability_of_Loss
  )
) +
  geom_step(
    color = "#2166AC",
    linewidth = 1
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Premium Loading and Probability of Loss",
    x = "Premium Loading",
    y = "Probability of Positive Loss"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-108-1.png)

### Premium Loading and Tail Risk

``` r

pricing_tail_long <- rbind(

  data.frame(
    Loading = pricing_risk$Loading,
    Measure = "VaR",
    Value = pricing_risk$VaR
  ),

  data.frame(
    Loading = pricing_risk$Loading,
    Measure = "TVaR",
    Value = pricing_risk$TVaR
  )
)

ggplot(
  pricing_tail_long,
  aes(
    x = Loading,
    y = Value,
    color = Measure
  )
) +
  geom_line(linewidth = 1) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_dollar()
  ) +
  labs(
    title = "Premium Loading and Tail Risk",
    subtitle = "95% confidence level",
    x = "Premium Loading",
    y = "Loss Risk Measure",
    color = NULL
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](risk-sensitivity_files/figure-html/unnamed-chunk-109-1.png)

For every possible future lifetime, increasing the premium reduces the
insurer’s loss when all other assumptions remain unchanged.

Consequently, risk measures that respect this ordering cannot increase
as the premium increases.

Variance, however, is a measure of dispersion and does not necessarily
respect this ordering.

### Pricing for a Target Expected Profit

Suppose an insurer requires a specified expected present value of
profit, denoted by $`\pi`$.

The premium must satisfy

``` math
BA_x-P_{\pi}\ddot{a}_x
=
-\pi.
```

Therefore,

``` math
P_{\pi}
=
\frac{
BA_x+\pi
}{
\ddot{a}_x
}.
```

``` r

target_profit <- 1000

A_issue <- Ax(
  x = x,
  i = i,
  tbl = lt
)

adot_issue <- adotx(
  x = x,
  i = i,
  tbl = lt
)

premium_target_profit <- (
  B * A_issue +
    target_profit
) / adot_issue

c(
  Equivalence_Premium = P,

  Target_Profit_Premium =
    premium_target_profit,

  Additional_Annual_Premium =
    premium_target_profit - P
)
#>       Equivalence_Premium     Target_Profit_Premium Additional_Annual_Premium 
#>                 801.31819                 865.93514                  64.61696
```

The target expected profit is measured as a present value at policy
issue, not as annual accounting profit.

### Pricing for a Target Probability of Loss

Another illustrative pricing objective is to limit the probability of a
positive lifetime loss.

For a given future lifetime, the loss is nonpositive if

``` math
BZ_x-PY_x\leq 0.
```

Since $`Y_x>0`$,

``` math
P\geq\frac{BZ_x}{Y_x}.
```

Define the random break-even premium

``` math
P_{\mathrm{BE}}
=
\frac{BZ_x}{Y_x}.
```

The probability of a positive loss is

``` math
\Pr(L_0>0)
=
\Pr(P_{\mathrm{BE}}>P).
```

Consequently, a premium satisfying a target loss probability
$`\epsilon`$ can be determined from the $`(1-\epsilon)`$ quantile of the
break-even premium distribution.

``` r

Y_issue <- (
  1 -
    v^(loss_issue$k + 1)
) / d

break_even_premium <-
  loss_issue$Insurance_PV /
  Y_issue

target_loss_probability <- 0.10

premium_probability_target <-
  weighted_var(
    loss = break_even_premium,
    probability = loss_issue$Probability,
    alpha = 1 - target_loss_probability
  )

c(
  Equivalence_Premium = P,

  Probability_Target_Premium =
    premium_probability_target,

  Relative_Loading =
    premium_probability_target / P - 1
)
#>        Equivalence_Premium Probability_Target_Premium 
#>                 801.318185                2007.404216 
#>           Relative_Loading 
#>                   1.505127
```

We verify the result using the distribution of break-even premiums.

``` r

achieved_loss_probability <- sum(
  loss_issue$Probability[
    break_even_premium >
      premium_probability_target
  ]
)

achieved_loss_probability
#> [1] 0.09231911
```

Because the loss distribution is discrete, the achieved probability may
be smaller than the specified target.

A pricing objective based on the loss probability of an individual
policy may produce a substantially higher premium than the equivalence
premium.

Commercial insurance pricing must also consider portfolio
diversification, expenses, capital costs, market competition, and other
factors.

### Comparing Alternative Pricing Objectives

``` r

alternative_premiums <- c(
  P,
  1.10 * P,
  premium_target_profit,
  premium_probability_target
)

pricing_comparison <- do.call(

  rbind,

  lapply(

    seq_along(alternative_premiums),

    function(j) {

      premium <-
        alternative_premiums[j]

      loss <-
        loss_issue$Insurance_PV -
        premium * Y_issue

      measures <- risk_summary(
        loss,
        loss_issue$Probability,
        alpha = 0.95
      )

      data.frame(
        Pricing_Method = c(
          "Equivalence Principle",
          "10% Premium Loading",
          "Target Expected Profit",
          "Target Probability of Loss"
        )[j],

        Annual_Premium = premium,

        Expected_Profit =
          -unname(measures["Mean"]),

        Probability_of_Loss =
          unname(
            measures["Probability_of_Loss"]
          ),

        Expected_Positive_Loss =
          unname(
            measures["Expected_Positive_Loss"]
          ),

        VaR =
          unname(measures["VaR"]),

        TVaR =
          unname(measures["TVaR"])
      )
    }
  )
)

knitr::kable(
  pricing_comparison,
  digits = 4
)
```

| Pricing_Method | Annual_Premium | Expected_Profit | Probability_of_Loss | Expected_Positive_Loss | VaR | TVaR |
|:---|---:|---:|---:|---:|---:|---:|
| Equivalence Principle | 801.3182 | 0.000 | 0.2859 | 4615.059 | 28237.09 | 49521.59 |
| 10% Premium Loading | 881.4500 | 1240.105 | 0.2644 | 4329.234 | 27347.15 | 48895.61 |
| Target Expected Profit | 865.9351 | 1000.000 | 0.2644 | 4381.672 | 27519.46 | 49016.81 |
| Target Probability of Loss | 2007.4042 | 18665.163 | 0.0923 | 2314.718 | 14842.42 | 40099.72 |

The comparison illustrates how alternative pricing objectives can
produce different financial outcomes and risk profiles.

These examples use a net premium model and do not incorporate all
components of commercial insurance pricing.

## Integrated Actuarial Risk Management

The examples in this article illustrate how actuarial valuation and
statistical risk analysis can be combined within a common computational
framework.

A simplified actuarial risk management workflow may involve the
following steps.

### Step 1: Establish Baseline Assumptions

Specify the mortality, interest, expense, and contractual assumptions
used in the actuarial model.

### Step 2: Calculate Actuarial Values

Determine the expected present values of benefits, premiums, expenses,
and policy reserves.

### Step 3: Construct Loss Distributions

Use the underlying probability model to determine possible financial
outcomes and their associated probabilities.

### Step 4: Measure Financial Risk

Calculate appropriate risk measures, including expected loss, variance,
probability of loss, VaR, and TVaR.

### Step 5: Evaluate Portfolio Effects

Investigate diversification, dependence, and the distinction between
individual and systematic risk.

### Step 6: Perform Sensitivity and Scenario Analysis

Evaluate the financial consequences of changes in mortality, interest
rates, expenses, and other actuarial assumptions.

### Step 7: Assess Alternative Decisions

Compare pricing, reserving, funding, and risk management alternatives
using the resulting actuarial and statistical information.

### Step 8: Review Model Limitations

Assess the appropriateness of the assumptions, the quality of the
underlying data, and the limitations of the model.

Actual actuarial risk management may additionally require
asset-liability modeling, policyholder behavior models, stochastic
economic scenarios, reinsurance modeling, and regulatory capital
calculations.

## Summary

This article demonstrates how actuarial valuation functions in `mqriskR`
can be combined with statistical methods, simulation, and visualization
to perform actuarial risk analysis.

The examples illustrate:

- Exact insurance loss distributions.
- Expected loss and loss variance.
- Probability of loss and expected positive loss.
- Value at Risk and Tail Value at Risk.
- Reserve adequacy under a lifetime loss model.
- Monte Carlo simulation.
- Aggregate portfolio loss distributions.
- Diversification of independent insurance risks.
- Mortality and longevity sensitivity.
- Natural hedging between insurance and annuity benefits.
- Interest rate sensitivity, duration, and convexity.
- Expense risk and expense inflation.
- Integrated scenario analysis and stress testing.
- Systematic mortality risk.
- Alternative risk-based pricing objectives.

An important conclusion is that actuarial present values and policy
reserves describe expected financial obligations, but do not fully
describe the uncertainty associated with those obligations.

Risk analysis provides additional information about the distribution of
financial outcomes, the potential severity of adverse events, and the
sensitivity of insurance obligations to changes in underlying
assumptions.

The integration of actuarial valuation and statistical risk analysis
provides a foundation for more comprehensive insurance pricing,
reserving, and risk management applications.

## Related Functions

### Mortality and Life Tables

| Function | Description |
|:---|:---|
| [`life_table()`](https://aokine.github.io/mqriskR/reference/life_table.md) | Construct a life table |
| [`lx()`](https://aokine.github.io/mqriskR/reference/lx.md) | Number of survivors |
| [`dx()`](https://aokine.github.io/mqriskR/reference/dx.md) | Number of deaths |
| [`npx()`](https://aokine.github.io/mqriskR/reference/npx.md) | Survival probability |
| [`qx_tab()`](https://aokine.github.io/mqriskR/reference/qx_tab.md) | Annual mortality probability |
| [`qx_proj()`](https://aokine.github.io/mqriskR/reference/mortality_improvement_projection.md) | Mortality projection |

### Insurance and Annuity Valuation

| Function | Description |
|:---|:---|
| [`Ax()`](https://aokine.github.io/mqriskR/reference/Ax.md) | Whole life insurance APV |
| [`A2x()`](https://aokine.github.io/mqriskR/reference/A2x.md) | Whole life insurance second moment |
| [`var_Ax()`](https://aokine.github.io/mqriskR/reference/var_Ax.md) | Whole life insurance variance |
| [`Axn1()`](https://aokine.github.io/mqriskR/reference/Axn1.md) | Term insurance APV |
| [`Axn()`](https://aokine.github.io/mqriskR/reference/Axn.md) | Endowment insurance APV |
| [`nEx()`](https://aokine.github.io/mqriskR/reference/nEx.md) | Pure endowment APV |
| [`nAx()`](https://aokine.github.io/mqriskR/reference/nAx.md) | Deferred insurance APV |
| [`adotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md) | Whole life annuity-due |
| [`adotxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md) | Temporary life annuity-due |

### Premiums and Reserves

| Function | Description |
|:---|:---|
| [`Px()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Whole life net premium |
| [`tVx()`](https://aokine.github.io/mqriskR/reference/tVx.md) | Whole life net premium reserve |
| [`Gx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Whole life gross premium |
| [`tVGx()`](https://aokine.github.io/mqriskR/reference/gross_premium_expense_reserves.md) | Whole life gross premium reserve |
| [`tVEx()`](https://aokine.github.io/mqriskR/reference/gross_premium_expense_reserves.md) | Whole life expense reserve |

### Loss Random Variables

| Function | Description |
|:---|:---|
| [`EL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Expected whole life loss at issue |
| [`varL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Variance of whole life loss at issue |
| [`ELtx()`](https://aokine.github.io/mqriskR/reference/ELtx.md) | Expected whole life future loss |
| [`varLtx()`](https://aokine.github.io/mqriskR/reference/varLtx.md) | Variance of whole life future loss |

### Supporting R Functions

| Function | Description |
|:---|:---|
| [`sample()`](https://rdrr.io/r/base/sample.html) | Simulate discrete outcomes |
| [`rmultinom()`](https://rdrr.io/r/stats/Multinom.html) | Simulate multinomial counts |
| [`qnorm()`](https://rdrr.io/r/stats/Normal.html) | Normal distribution quantiles |
| [`dnorm()`](https://rdrr.io/r/stats/Normal.html) | Normal probability density |
| [`vapply()`](https://rdrr.io/r/base/lapply.html) | Apply calculations across scenarios |
| [`mapply()`](https://rdrr.io/r/base/mapply.html) | Evaluate combinations of inputs |
| [`expand.grid()`](https://rdrr.io/r/base/expand.grid.html) | Construct scenario grids |
| `ggplot()` | Statistical visualization |

The risk measure, simulation, and scenario helper functions defined in
this article are illustrative R functions rather than exported functions
of `mqriskR`.

For detailed information about the package functions, consult the
[function
reference](https://aokine.github.io/mqriskR/reference/index.html).
