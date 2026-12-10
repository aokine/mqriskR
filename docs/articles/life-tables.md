# Working with Life Tables

## Introduction

Life tables provide a fundamental framework for representing mortality
and survival patterns in actuarial mathematics.

They describe how a population of lives decreases over time as a result
of mortality and provide the basis for calculating survival
probabilities, death probabilities, actuarial present values, insurance
premiums, and policy reserves.

The `mqriskR` package supports actuarial calculations using both
parametric survival models and life table data. Life table objects
provide a convenient way to organize mortality information and reuse it
across different actuarial functions.

This article demonstrates how to:

- Load and prepare mortality data.
- Construct life table objects.
- Compute standard life table quantities.
- Calculate single-year and multi-year survival probabilities.
- Perform vectorized actuarial calculations.
- Visualize mortality and survival patterns.
- Construct life tables from user-supplied data.
- Use life tables in actuarial valuation.

## Loading Mortality Data

The `mqriskR` package includes a mortality table corresponding to the
female population of the United States for 1989–1991, as presented in
Appendix A of *Models for Quantifying Risk*.

The mortality data contain two variables:

- `x`: attained age.
- `lx`: number of survivors at age $`x`$, denoted by $`\ell_x`$.

The data can be accessed directly from the installed package.

``` r

file_path <- system.file(
  "extdata", "LifeTable.csv",
  package = "mqriskR"
)

lt_data <- read.csv(file_path)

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

We can examine the structure and range of the mortality data.

``` r

str(lt_data)
#> 'data.frame':    111 obs. of  2 variables:
#>  $ x : num  0 1 2 3 4 5 6 7 8 9 ...
#>  $ lx: num  100000 99172 99105 99063 99031 ...

range(lt_data$x)
#> [1]   0 110

tail(lt_data)
#>       x  lx
#> 106 105 293
#> 107 106 177
#> 108 107 103
#> 109 108  57
#> 110 109  30
#> 111 110  15
```

The number of survivors decreases with age as deaths occur within the
population represented by the life table.

Although the mortality data are historical, they provide a useful
illustration of life table calculations and actuarial valuation.

## Constructing a Life Table

### Closing the Life Table

A finite life table must account for the eventual death of all remaining
lives.

The mortality data included with the package contain a positive number
of survivors at the final recorded age.

``` r

tail(lt_data, 1)
#>       x lx
#> 111 110 15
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

tail(lt_data_closed)
#>       x  lx
#> 107 106 177
#> 108 107 103
#> 109 108  57
#> 110 109  30
#> 111 110  15
#> 112 111   0
```

This assumes that all individuals surviving to the final recorded age
die before reaching the following age.

The terminal age with zero survivors is therefore

``` r

omega <- max(lt_data_closed$x)

omega
#> [1] 111
```

Closing the life table ensures that the remaining probability of death
is accounted for when computing whole life insurance and annuity values.

### Creating the Life Table Object

The
[`life_table()`](https://aokine.github.io/mqriskR/reference/life_table.md)
function converts mortality data into a life table object.

``` r

lt <- life_table(
  x = lt_data_closed$x,
  lx = lt_data_closed$lx
)
```

The resulting object can be supplied to actuarial functions through the
`tbl` argument.

For example, the number of survivors at age 40 can be obtained using:

``` r

lx(lt, x = 40)
#> [1] 97033
```

Once constructed, the same life table object can be reused for mortality
calculations, insurance and annuity valuation, premium calculations, and
policy reserves.

This avoids the need to repeatedly specify the underlying mortality
data.

## Basic Life Table Functions

A life table contains several quantities that describe mortality and
survival at different ages.

The following sections illustrate the calculation of these quantities
for a life aged 40.

``` r

x <- 40
```

### Number of Survivors

The number of individuals surviving to age $`x`$ is denoted by
$`\ell_x`$.

``` r

lx(lt, x = x)
#> [1] 97033
```

### Number of Deaths

The number of deaths between ages $`x`$ and $`x+1`$ is denoted by
$`d_x`$ and is given by

``` math
d_x = \ell_x - \ell_{x+1}.
```

The corresponding value can be obtained using:

``` r

dx(lt, x = x)
#> [1] 138
```

We can verify the life table identity directly.

``` r

lx(lt, x = x) - lx(lt, x = x + 1)
#> [1] 138

all.equal(
  dx(lt, x = x),
  lx(lt, x = x) - lx(lt, x = x + 1)
)
#> [1] TRUE
```

### One-Year Survival Probability

The probability that a life aged $`x`$ survives for at least one
additional year is denoted by $`p_x`$.

``` math
p_x = \frac{\ell_{x+1}}{\ell_x}.
```

The [`npx()`](https://aokine.github.io/mqriskR/reference/npx.md)
function computes survival probabilities over a specified number of
years.

Setting `n = 1` gives the one-year survival probability.

``` r

npx(lt, x = x, n = 1)
#> [1] 0.9985778
```

We can verify this probability using the number of survivors at
consecutive ages.

``` r

all.equal(
  npx(lt, x = x, n = 1),
  lx(lt, x = x + 1) / lx(lt, x = x)
)
#> [1] TRUE
```

### One-Year Death Probability

The probability that a life aged $`x`$ dies within one year is denoted
by $`q_x`$.

``` math
q_x = \frac{d_x}{\ell_x}.
```

Equivalently,

``` math
q_x = 1-p_x.
```

The one-year death probability can be obtained using the
[`qx_tab()`](https://aokine.github.io/mqriskR/reference/qx_tab.md)
function.

``` r

qx_tab(lt, x = x)
#> [1] 0.001422197
```

We can verify the relationship between survival and death probabilities.

``` r

all.equal(
  qx_tab(lt, x = x),
  1 - npx(lt, x = x, n = 1)
)
#> [1] TRUE
```

We can also verify that

``` math
p_x + q_x = 1.
```

``` r

npx(lt, x = x, n = 1) +
  qx_tab(lt, x = x)
#> [1] 1
```

## Vectorized Life Table Calculations

Many functions in `mqriskR` support vectorized inputs, allowing
actuarial quantities to be computed simultaneously for multiple ages.

For example, we can compute standard life table quantities for ages 20,
40, 60, and 80.

``` r

ages <- c(20, 40, 60, 80)

life_table_selected <- data.frame(
  x = ages,
  lx = lx(lt, x = ages),
  dx = dx(lt, x = ages),
  px = npx(lt, x = ages, n = 1),
  qx = qx_tab(lt, x = ages)
)

knitr::kable(
  life_table_selected,
  digits = 6,
  col.names = c("Age", "lx", "dx", "px", "qx")
)
```

| Age |    lx |   dx |       px |       qx |
|----:|------:|-----:|---------:|---------:|
|  20 | 98597 |   51 | 0.999483 | 0.000517 |
|  40 | 97033 |  138 | 0.998578 | 0.001422 |
|  60 | 89742 |  803 | 0.991052 | 0.008948 |
|  80 | 56986 | 2909 | 0.948952 | 0.051048 |

The same approach can be used to construct a complete table of mortality
and survival quantities.

We exclude the terminal age with zero survivors because conditional
survival and death probabilities are not defined at an age where no
lives remain.

``` r

x_vals <- lt_data$x[lt_data$lx > 0]

life_table_full <- data.frame(
  x = x_vals,
  lx = lx(lt, x = x_vals),
  dx = dx(lt, x = x_vals),
  px = npx(lt, x = x_vals, n = 1),
  qx = qx_tab(lt, x = x_vals)
)

head(life_table_full)
#>   x     lx  dx        px           qx
#> 1 0 100000 828 0.9917200 0.0082800000
#> 2 1  99172  67 0.9993244 0.0006755939
#> 3 2  99105  42 0.9995762 0.0004237929
#> 4 3  99063  32 0.9996770 0.0003230268
#> 5 4  99031  25 0.9997476 0.0002524462
#> 6 5  99006  23 0.9997677 0.0002323092
```

We can verify the relationship $`p_x+q_x=1`$ across all ages
simultaneously.

``` r

all.equal(
  life_table_full$px + life_table_full$qx,
  rep(1, nrow(life_table_full))
)
#> [1] TRUE
```

Vectorization is particularly useful when constructing actuarial tables,
comparing mortality across ages, or evaluating insurance contracts for
large groups of lives.

## Multi-Year Survival and Death Probabilities

### Multi-Year Survival Probabilities

The probability that a life aged $`x`$ survives for at least $`n`$
additional years is denoted by $`{}_np_x`$.

For integer ages and durations,

``` math
{}_np_x = \frac{\ell_{x+n}}{\ell_x}.
```

Equivalently,

``` math
{}_np_x =
\prod_{k=0}^{n-1}p_{x+k}.
```

For example, the probability that a life aged 40 survives for at least
10 additional years is

``` r

npx(lt, x = 40, n = 10)
#> [1] 0.9783476
```

This can be verified directly using the life table.

``` r

all.equal(
  npx(lt, x = 40, n = 10),
  lx(lt, x = 50) / lx(lt, x = 40)
)
#> [1] TRUE
```

We can also verify the relationship using consecutive one-year survival
probabilities.

``` r

all.equal(
  npx(lt, x = 40, n = 10),
  prod(npx(lt, x = 40:49, n = 1))
)
#> [1] TRUE
```

### Comparing Survival Across Ages

The following example computes 5-year, 10-year, and 20-year survival
probabilities for several initial ages.

``` r

ages <- c(20, 40, 60, 80)

survival_comparison <- data.frame(
  x = ages,
  p5 = npx(lt, x = ages, n = 5),
  p10 = npx(lt, x = ages, n = 10),
  p20 = npx(lt, x = ages, n = 20)
)

knitr::kable(
  survival_comparison,
  digits = 6,
  col.names = c(
    "Initial Age",
    "5-Year Survival",
    "10-Year Survival",
    "20-Year Survival"
  )
)
```

| Initial Age | 5-Year Survival | 10-Year Survival | 20-Year Survival |
|------------:|----------------:|-----------------:|-----------------:|
|          20 |        0.997241 |         0.994077 |         0.984137 |
|          40 |        0.991642 |         0.978348 |         0.924861 |
|          60 |        0.947995 |         0.874975 |         0.634998 |
|          80 |        0.721493 |         0.415295 |         0.039501 |

These probabilities describe how survival varies with both initial age
and the length of the observation period.

For a fixed initial age, the probability of survival cannot increase as
the duration increases.

### Multi-Year Death Probabilities

The probability that a life aged $`x`$ dies within the next $`n`$ years
is denoted by $`{}_nq_x`$.

``` math
{}_nq_x = 1-{}_np_x.
```

For example, the probability that a life aged 40 dies within the next 20
years is

``` r

1 - npx(lt, x = 40, n = 20)
#> [1] 0.07513939
```

We can calculate multi-year death probabilities for several ages
simultaneously.

``` r

death_comparison <- data.frame(
  x = ages,
  q5 = 1 - npx(lt, x = ages, n = 5),
  q10 = 1 - npx(lt, x = ages, n = 10),
  q20 = 1 - npx(lt, x = ages, n = 20)
)

knitr::kable(
  death_comparison,
  digits = 6,
  col.names = c(
    "Initial Age",
    "5-Year Death",
    "10-Year Death",
    "20-Year Death"
  )
)
```

| Initial Age | 5-Year Death | 10-Year Death | 20-Year Death |
|------------:|-------------:|--------------:|--------------:|
|          20 |     0.002759 |      0.005923 |      0.015863 |
|          40 |     0.008358 |      0.021652 |      0.075139 |
|          60 |     0.052005 |      0.125025 |      0.365002 |
|          80 |     0.278507 |      0.584705 |      0.960499 |

### Deferred Death Probabilities

The probability that a life aged $`x`$ survives for $`m`$ years and dies
within the following $`n`$ years is denoted by $`{}_{m|n}q_x`$.

``` math
{}_{m|n}q_x =
{}_mp_x \cdot {}_nq_{x+m}.
```

Equivalently,

``` math
{}_{m|n}q_x =
{}_mp_x - {}_{m+n}p_x.
```

For example, consider the probability that a life aged 40 survives for
10 years but dies within the following 5 years.

``` r

x <- 40
m <- 10
n <- 5

deferred_death <- npx(lt, x = x, n = m) *
  (1 - npx(lt, x = x + m, n = n))

deferred_death
#> [1] 0.02113714
```

The equivalent expression based on the difference between survival
probabilities gives the same result.

``` r

all.equal(
  deferred_death,
  npx(lt, x = x, n = m) -
    npx(lt, x = x, n = m + n)
)
#> [1] TRUE
```

Deferred death probabilities are particularly important in the valuation
of deferred insurance contracts and other contingent benefits.

## Visualizing Mortality and Survival

Graphical representations provide additional insight into the mortality
patterns underlying actuarial calculations.

The following examples use `ggplot2` to visualize different quantities
derived from the life table.

### Number of Survivors by Age

The survivorship curve shows how the number of individuals remaining
alive decreases with age.

``` r

ggplot(
  lt_data_closed,
  aes(x = x, y = lx)
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  scale_y_continuous(
    labels = scales::label_comma()
  ) +
  labs(
    title = "Number of Survivors by Age",
    x = "Age",
    y = "Number of Survivors"
  )
```

![](life-tables_files/figure-html/unnamed-chunk-28-1.png)

The curve decreases relatively gradually at younger ages and more
rapidly at older ages, reflecting the increasing mortality experienced
at advanced ages.

### Survival Function

The survival function from birth is given by

``` math
S(x) = \frac{\ell_x}{\ell_0}.
```

It represents the probability that a newborn survives to at least age
$`x`$.

``` r

survival_data <- data.frame(
  x = lt_data_closed$x,
  Sx = lt_data_closed$lx / lt_data_closed$lx[1]
)

ggplot(
  survival_data,
  aes(x = x, y = Sx)
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "Survival Function",
    x = "Age",
    y = "Probability of Survival from Birth"
  )
```

![](life-tables_files/figure-html/unnamed-chunk-29-1.png)

Unlike the number of survivors, the survival function is expressed as a
probability and is independent of the initial size, or radix, of the
life table.

### One-Year Death Probabilities

The one-year death probability describes the likelihood that an
individual dies before reaching the next age, conditional on being alive
at the current age.

``` r

ggplot(
  life_table_full,
  aes(x = x, y = qx)
) +
  geom_line(
    linewidth = 1,
    color = "#B2182B"
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "One-Year Death Probabilities",
    x = "Age",
    y = "Probability of Death"
  )
```

![](life-tables_files/figure-html/unnamed-chunk-30-1.png)

Mortality probabilities generally increase at older ages, although
mortality patterns at younger ages may exhibit different behavior.

### Mortality on a Logarithmic Scale

Mortality probabilities vary substantially across ages.

A logarithmic scale makes it easier to examine mortality patterns at
younger and middle ages, where death probabilities are relatively small.

``` r

mortality_positive <- subset(
  life_table_full,
  qx > 0
)

ggplot(
  mortality_positive,
  aes(x = x, y = qx)
) +
  geom_line(
    linewidth = 1,
    color = "#B2182B"
  ) +
  scale_y_log10(
    labels = scales::label_number()
  ) +
  labs(
    title = "One-Year Death Probabilities",
    subtitle = "Logarithmic scale",
    x = "Age",
    y = "Probability of Death (Log Scale)"
  )
```

![](life-tables_files/figure-html/unnamed-chunk-31-1.png)

This representation is useful for examining mortality patterns across a
wide range of ages.

The sharp increase at the terminal age reflects the assumption used to
close the finite life table.

### Distribution of Deaths by Age

The quantity $`d_x`$ represents the number of deaths between ages $`x`$
and $`x+1`$ in the original life table population.

The corresponding probability of death within this age interval,
measured from birth, is

``` math
\Pr(x \leq T_0 < x+1)
=
\frac{d_x}{\ell_0}.
```

Here, $`T_0`$ denotes the future lifetime of a newborn.

``` r

death_distribution <- data.frame(
  x = life_table_full$x,
  probability = life_table_full$dx /
    lt_data_closed$lx[1]
)

ggplot(
  death_distribution,
  aes(x = x, y = probability)
) +
  geom_col(
    fill = "#B2182B",
    width = 0.9
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Distribution of Deaths by Age",
    x = "Age at Death (Completed Years)",
    y = "Probability"
  )
```

![](life-tables_files/figure-html/unnamed-chunk-32-1.png)

Unlike $`q_x`$, which is conditional on survival to age $`x`$, this
distribution describes the probability of death at each age from the
perspective of the original population.

Because the life table is closed, the probabilities sum to one.

``` r

sum(death_distribution$probability)
#> [1] 1
```

## Conditional Survival Curves

The survival function for a life currently aged $`x`$ is given by

``` math
S_x(t) = {}_tp_x
=
\frac{\ell_{x+t}}{\ell_x}.
```

Conditional survival curves allow us to compare the future survival
prospects of individuals who have already reached different ages.

Consider lives currently aged 20, 40, 60, and 80.

``` r

initial_ages <- c(20, 40, 60, 80)

survival_curves <- do.call(
  rbind,
  lapply(initial_ages, function(age) {

    duration <- 0:(omega - age)

    data.frame(
      age = age,
      t = duration,
      survival = vapply(
        duration,
        function(tt) {
          if (tt == 0) {
            return(1)
          }

          if (age + tt == omega) {
            return(0)
          }

          npx(lt, x = age, n = tt)
        },
        numeric(1)
      )
    )
  })
)

survival_curves$age <- factor(
  survival_curves$age,
  levels = initial_ages
)
```

We can visualize the conditional survival curves on the same graph.

``` r

ggplot(
  survival_curves,
  aes(
    x = t,
    y = survival,
    color = age
  )
) +
  geom_line(linewidth = 1) +
  scale_color_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "Conditional Survival Curves",
    subtitle = "Comparison across initial ages",
    x = "Future Duration (Years)",
    y = "Probability of Survival",
    color = "Initial Age"
  ) +
  theme(
    legend.position = "bottom"
  )
```

![](life-tables_files/figure-html/unnamed-chunk-35-1.png)

Each curve begins at one because survival to the initial age is already
known.

The curves describe the probability of surviving for additional years,
conditional on being alive at the specified initial age.

These differences in future survival patterns have important
implications for life insurance and annuity valuation.

## Expected Curtate Future Lifetime

The curtate future lifetime, denoted by $`K_x`$, represents the number
of complete future years lived by an individual currently aged $`x`$.

Its expected value is denoted by $`e_x`$ and can be expressed as

``` math
e_x = \operatorname{E}[K_x]
=
\sum_{k=1}^{\infty}{}_kp_x.
```

For a finite life table with limiting age $`\omega`$, this becomes

``` math
e_x =
\sum_{k=1}^{\omega-x-1}{}_kp_x.
```

For example, the expected curtate future lifetime of a life aged 40 can
be computed from the corresponding survival probabilities.

``` r

x <- 40

durations <- seq_len(omega - x - 1)

expected_lifetime <- sum(
  vapply(
    durations,
    function(k) npx(lt, x = x, n = k),
    numeric(1)
  )
)

expected_lifetime
#> [1] 40.14516
```

This represents the expected number of complete additional years lived
by an individual aged 40.

It differs from the complete expectation of life, which also accounts
for the fractional year lived during the year of death.

### Expected Future Lifetime Across Ages

We can extend the calculation to multiple ages by defining a reusable
function.

``` r

expected_curtate <- function(x, tbl, omega) {

  if (x == omega - 1) {
    return(0)
  }

  durations <- seq_len(omega - x - 1)

  sum(
    vapply(
      durations,
      function(k) npx(tbl, x = x, n = k),
      numeric(1)
    )
  )
}
```

We can then evaluate the function across all valid ages in the life
table.

``` r

life_expectancy <- data.frame(
  x = x_vals,
  ex = vapply(
    x_vals,
    expected_curtate,
    numeric(1),
    tbl = lt,
    omega = omega
  )
)

head(life_expectancy)
#>   x       ex
#> 1 0 78.31389
#> 2 1 77.96774
#> 3 2 77.02045
#> 4 3 76.05311
#> 5 4 75.07768
#> 6 5 74.09664
```

The resulting values can be visualized as follows.

``` r

ggplot(
  life_expectancy,
  aes(x = x, y = ex)
) +
  geom_line(
    linewidth = 1,
    color = "#2166AC"
  ) +
  labs(
    title = "Expected Curtate Future Lifetime",
    x = "Current Age",
    y = "Expected Complete Future Years"
  )
```

![](life-tables_files/figure-html/unnamed-chunk-39-1.png)

Expected future lifetime provides a useful summary of the survival
distribution at each age.

This example also illustrates how basic functions in `mqriskR` can be
combined to construct additional actuarial quantities.

## Constructing Custom Life Tables

The
[`life_table()`](https://aokine.github.io/mqriskR/reference/life_table.md)
function is not restricted to the mortality data included with the
package.

Users can construct life table objects from their own mortality data,
including data obtained from public mortality databases, insurance
experience studies, or hypothetical mortality assumptions.

### Constructing a Life Table from Survivor Counts

Suppose we have the following hypothetical mortality data.

``` r

custom_data <- data.frame(
  x = 95:101,
  lx = c(
    1000, 800, 600, 400,
    200, 100, 0
  )
)

knitr::kable(custom_data)
```

|   x |   lx |
|----:|-----:|
|  95 | 1000 |
|  96 |  800 |
|  97 |  600 |
|  98 |  400 |
|  99 |  200 |
| 100 |  100 |
| 101 |    0 |

The table is already closed because the final age has zero survivors.

We can construct a life table object directly.

``` r

custom_lt <- life_table(
  x = custom_data$x,
  lx = custom_data$lx
)
```

Standard life table calculations can then be performed using this
object.

``` r

custom_ages <- 95:100

custom_results <- data.frame(
  x = custom_ages,
  lx = lx(custom_lt, x = custom_ages),
  dx = dx(custom_lt, x = custom_ages),
  px = npx(custom_lt, x = custom_ages, n = 1),
  qx = qx_tab(custom_lt, x = custom_ages)
)

knitr::kable(
  custom_results,
  digits = 6
)
```

|   x |   lx |  dx |       px |       qx |
|----:|-----:|----:|---------:|---------:|
|  95 | 1000 | 200 | 0.800000 | 0.200000 |
|  96 |  800 | 200 | 0.750000 | 0.250000 |
|  97 |  600 | 200 | 0.666667 | 0.333333 |
|  98 |  400 | 200 | 0.500000 | 0.500000 |
|  99 |  200 | 100 | 0.500000 | 0.500000 |
| 100 |  100 | 100 | 0.000000 | 1.000000 |

The same functions used with the mortality table included in the package
can be applied to user-supplied mortality data.

### Constructing a Life Table from Death Probabilities

Mortality data are often available in the form of age-specific death
probabilities rather than survivor counts.

Given an initial number of survivors and a sequence of death
probabilities, the survivor counts can be constructed recursively using

``` math
\ell_{x+1} = \ell_x(1-q_x).
```

Suppose the following hypothetical death probabilities are available for
ages 95 through 100.

``` r

qx_data <- data.frame(
  x = 95:100,
  qx = c(
    0.20, 0.25, 0.30,
    0.40, 0.50, 1.00
  )
)

qx_data
#>     x   qx
#> 1  95 0.20
#> 2  96 0.25
#> 3  97 0.30
#> 4  98 0.40
#> 5  99 0.50
#> 6 100 1.00
```

The final death probability is set equal to one to close the life table.

Using a radix of 100,000, the survivor counts can be obtained as
follows.

``` r

radix <- 100000

lx_values <- radix * cumprod(
  c(1, 1 - qx_data$qx)
)

lt_from_qx_data <- data.frame(
  x = 95:101,
  lx = lx_values
)

knitr::kable(
  lt_from_qx_data,
  digits = 2
)
```

|   x |     lx |
|----:|-------:|
|  95 | 100000 |
|  96 |  80000 |
|  97 |  60000 |
|  98 |  42000 |
|  99 |  25200 |
| 100 |  12600 |
| 101 |      0 |

The resulting survivor counts can be converted into a life table object.

``` r

lt_from_qx <- life_table(
  x = lt_from_qx_data$x,
  lx = lt_from_qx_data$lx
)
```

We can verify that the original death probabilities are recovered.

``` r

all.equal(
  qx_tab(lt_from_qx, x = qx_data$x),
  qx_data$qx
)
#> [1] TRUE
```

This approach allows mortality tables expressed in terms of death
probabilities to be used throughout the package.

### Preparing User-Supplied Mortality Data

Before constructing a life table, users should ensure that:

- Ages are ordered and consecutive.
- Survivor counts are nonnegative.
- Survivor counts do not increase with age.
- Death probabilities lie between zero and one.
- The terminal age is treated appropriately.
- Calculations are restricted to ages for which the required mortality
  information is available.

The choice of how to close a mortality table should reflect the intended
application and the available mortality information.

For example, forcing all remaining deaths into a single final age may be
suitable for an educational example but may not be appropriate for every
professional actuarial application.

## Actuarial Applications

Once a life table object has been constructed, it can be used directly
in a wide range of actuarial calculations.

For example, consider whole life insurance and annuity contracts issued
to individuals aged 20, 40, 60, and 80 at an annual effective interest
rate of 6%.

``` r

ages <- c(20, 40, 60, 80)

i <- 0.06

actuarial_values <- data.frame(
  x = ages,
  Ax = Ax(x = ages, i = i, tbl = lt),
  adotx = adotx(x = ages, i = i, tbl = lt),
  Px = Px(x = ages, i = i, tbl = lt)
)

knitr::kable(
  actuarial_values,
  digits = 6,
  col.names = c(
    "Issue Age",
    "Whole Life Insurance",
    "Whole Life Annuity-Due",
    "Annual Net Premium"
  )
)
```

| Issue Age | Whole Life Insurance | Whole Life Annuity-Due | Annual Net Premium |
|----------:|---------------------:|-----------------------:|-------------------:|
|        20 |             0.046321 |              16.848325 |           0.002749 |
|        40 |             0.124011 |              15.475814 |           0.008013 |
|        60 |             0.303977 |              12.296411 |           0.024721 |
|        80 |             0.601018 |               7.048682 |           0.085267 |

The same underlying mortality information is used to compute:

- $`A_x`$: the actuarial present value of a whole life insurance.
- $`\ddot{a}_x`$: the actuarial present value of a whole life
  annuity-due.
- $`P_x`$: the annual net premium for a whole life insurance.

This demonstrates the role of the life table object as a common
foundation for different actuarial models.

More detailed insurance and annuity calculations, including second
moments, variances, and actuarial identities, are developed in the
accompanying article on Life Insurance and Annuity Valuation.

## Summary

This article demonstrates how life table data can be transformed into
reusable actuarial models using `mqriskR`.

The main steps are:

1.  Obtain and prepare mortality data.
2.  Construct a life table object using
    [`life_table()`](https://aokine.github.io/mqriskR/reference/life_table.md).
3.  Compute standard mortality and survival quantities.
4.  Use vectorized calculations to evaluate multiple ages.
5.  Visualize and analyze mortality and survival patterns.
6.  Supply the life table object to actuarial valuation functions.

The life table framework provides a common foundation for insurance
valuation, annuity valuation, premium calculations, policy reserves, and
other actuarial applications.

Additional tutorials and function documentation are available on the
[package website](https://aokine.github.io/mqriskR/).

## Related Functions

The following functions are particularly relevant to the examples in
this article.

| Function | Description |
|:---|:---|
| [`life_table()`](https://aokine.github.io/mqriskR/reference/life_table.md) | Construct a life table object |
| [`lx()`](https://aokine.github.io/mqriskR/reference/lx.md) | Number of survivors |
| [`dx()`](https://aokine.github.io/mqriskR/reference/dx.md) | Number of deaths |
| [`npx()`](https://aokine.github.io/mqriskR/reference/npx.md) | Multi-year survival probability |
| [`qx_tab()`](https://aokine.github.io/mqriskR/reference/qx_tab.md) | One-year death probability |
| [`Ax()`](https://aokine.github.io/mqriskR/reference/Ax.md) | Whole life insurance actuarial present value |
| [`adotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md) | Whole life annuity-due actuarial present value |
| [`Px()`](https://aokine.github.io/mqriskR/reference/premium_functions.md) | Annual net premium for whole life insurance |

For detailed information about individual functions, consult the
[function
reference](https://aokine.github.io/mqriskR/reference/index.html) or use
the standard R help system.

``` r

?life_table
?lx
?dx
?npx
?qx_tab
```
