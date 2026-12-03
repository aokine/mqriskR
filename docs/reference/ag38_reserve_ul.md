# AG 38 reserve calculation

Computes the prefunding ratio, net amount of additional premiums,
reduced deficiency reserve, actual reserve (total AG 38 reserve), and
increased basic reserve under the nine-step AG 38 procedure presented in
Section 16.4.4 of Models for Quantifying Risk.

## Usage

``` r
ag38_reserve_ul(
  basic_reserve,
  deficiency_reserve = 0,
  excess_payment,
  nsp_required,
  valuation_nsp,
  surrender_charge = 0
)
```

## Arguments

- basic_reserve:

  Nonnegative basic reserve.

- deficiency_reserve:

  Nonnegative deficiency reserve.

- excess_payment:

  Nonnegative excess payment or shadow-fund amount.

- nsp_required:

  Positive net single premium required to fully fund the guarantee.

- valuation_nsp:

  Nonnegative valuation net single premium.

- surrender_charge:

  Nonnegative surrender charge.

## Value

For scalar inputs, a named list. For vectorized inputs, a data frame
containing the following quantities:

- prefunding_ratio:

  Prefunding ratio from Step (4).

- net_amount_additional:

  Net amount of additional premiums from Step (6).

- reduced_deficiency_reserve:

  Reduced deficiency reserve from Step (7).

- step8_reserve:

  Actual reserve determined in Step (8).

- increased_basic_reserve:

  Increased basic reserve determined in Step (9).

- final_reserve:

  Alias for the increased basic reserve, retained for backward
  compatibility.

- total_ag38_reserve:

  Total AG 38 reserve, equal to the actual reserve determined in Step
  (8).

## Details

The total AG 38 reserve is the actual reserve determined in Step (8).
The increased basic reserve determined in Step (9) is the actual reserve
less the reduced deficiency reserve determined in Step (7).

Scalar inputs preserve the original named-list output. Vectorized inputs
return a data frame with one row per calculation.

## Examples

``` r
ag38_reserve_ul(
  basic_reserve = 10000,
  deficiency_reserve = 0,
  excess_payment = 60000,
  nsp_required = 100000,
  valuation_nsp = 150000,
  surrender_charge = 5000
)
#> $prefunding_ratio
#> [1] 0.6
#> 
#> $net_amount_additional
#> [1] 84000
#> 
#> $reduced_deficiency_reserve
#> [1] 0
#> 
#> $step8_reserve
#> [1] 89000
#> 
#> $increased_basic_reserve
#> [1] 89000
#> 
#> $final_reserve
#> [1] 89000
#> 
#> $total_ag38_reserve
#> [1] 89000
#> 
```
