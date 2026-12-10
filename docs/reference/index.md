# Package index

## Interest Theory

Interest rate conversions, discounting, cash flow valuation, and
annuities-certain.

- [`interest_convert()`](https://aokine.github.io/mqriskR/reference/interest_convert.md)
  : Convert between compound-interest quantities
- [`discount()`](https://aokine.github.io/mqriskR/reference/discount.md)
  : Discount factor for compound interest
- [`pv_cashflows()`](https://aokine.github.io/mqriskR/reference/pv_cashflows.md)
  : Present value of cash flows at time 0
- [`solve_yield()`](https://aokine.github.io/mqriskR/reference/solve_yield.md)
  : Solve the yield rate by the equation of value
- [`annuity_certain()`](https://aokine.github.io/mqriskR/reference/annuity_certain.md)
  : Present value of a level annuity-certain

## Survival Models

Survival distributions, mortality probabilities, hazard functions, and
life expectancies.

- [`S0()`](https://aokine.github.io/mqriskR/reference/S0.md) : Survival
  function for age-at-failure
- [`F0()`](https://aokine.github.io/mqriskR/reference/dist0.md)
  [`f0()`](https://aokine.github.io/mqriskR/reference/dist0.md) :
  Distribution functions for age-at-failure
- [`hazard0()`](https://aokine.github.io/mqriskR/reference/hazard0.md) :
  Hazard or force of mortality for age-at-failure
- [`cumhaz0()`](https://aokine.github.io/mqriskR/reference/cumhaz0.md) :
  Cumulative hazard for age-at-failure
- [`tpx()`](https://aokine.github.io/mqriskR/reference/tpx.md) :
  Conditional survival probability
- [`tqx()`](https://aokine.github.io/mqriskR/reference/tqx.md) :
  Conditional failure probability
- [`fx()`](https://aokine.github.io/mqriskR/reference/fx.md) :
  Conditional density
- [`ex_complete()`](https://aokine.github.io/mqriskR/reference/ex_complete.md)
  : Complete expectation of life
- [`ex_curtate()`](https://aokine.github.io/mqriskR/reference/ex_curtate.md)
  : Curtate expectation of life

## Life Tables

Construction and manipulation of life tables, mortality probabilities,
and life expectancies.

- [`S0_to_lx()`](https://aokine.github.io/mqriskR/reference/S0_to_lx.md)
  : Convert survival probabilities to life-table values
- [`lx_to_S0()`](https://aokine.github.io/mqriskR/reference/lx_to_S0.md)
  : Convert life-table values to survival probabilities
- [`px_to_lx()`](https://aokine.github.io/mqriskR/reference/px_to_lx.md)
  : Construct life-table values from p_x values
- [`qx_to_lx()`](https://aokine.github.io/mqriskR/reference/qx_to_lx.md)
  : Construct life-table values from q_x values
- [`life_table()`](https://aokine.github.io/mqriskR/reference/life_table.md)
  : Construct a life table
- [`lx()`](https://aokine.github.io/mqriskR/reference/lx.md) : Extract
  life-table survivor values
- [`dx()`](https://aokine.github.io/mqriskR/reference/dx.md) : Compute
  deaths between ages x and x+1
- [`ndx()`](https://aokine.github.io/mqriskR/reference/ndx.md) : Compute
  deaths over an n-year interval from a life table
- [`qx_tab()`](https://aokine.github.io/mqriskR/reference/qx_tab.md) :
  Compute one-year death probability from a life table
- [`npx()`](https://aokine.github.io/mqriskR/reference/npx.md) : Compute
  n-year survival probability from a life table
- [`nqx()`](https://aokine.github.io/mqriskR/reference/nqx.md) : Compute
  n-year death probability from a life table
- [`nmxq()`](https://aokine.github.io/mqriskR/reference/nmxq.md) :
  Deferred death probability from a life table
- [`nkqx()`](https://aokine.github.io/mqriskR/reference/nkqx.md) :
  Curtate death probability from a life table
- [`tpx_tab()`](https://aokine.github.io/mqriskR/reference/tpx_tab.md) :
  Fractional survival probability from a life table
- [`tqx_tab()`](https://aokine.github.io/mqriskR/reference/tqx_tab.md) :
  Fractional failure probability from a life table
- [`mux_tab()`](https://aokine.github.io/mqriskR/reference/mux_tab.md) :
  Fractional force of mortality from a life table
- [`fx_tab()`](https://aokine.github.io/mqriskR/reference/fx_tab.md) :
  Fractional conditional density from a life table
- [`ex_curtate_tab()`](https://aokine.github.io/mqriskR/reference/ex_curtate_tab.md)
  : Curtate expectation of life from a life table
- [`ex_complete_tab()`](https://aokine.github.io/mqriskR/reference/ex_complete_tab.md)
  : Complete expectation of life from a life table
- [`ex_temp_curtate_tab()`](https://aokine.github.io/mqriskR/reference/ex_temp_curtate_tab.md)
  : Temporary curtate expectation of life from a life table
- [`ex_temp_complete_tab()`](https://aokine.github.io/mqriskR/reference/ex_temp_complete_tab.md)
  : Temporary complete expectation of life from a life table

### Select and Ultimate Life Tables

- [`select_life_table()`](https://aokine.github.io/mqriskR/reference/select_life_table.md)
  : Construct a select life table
- [`lx_select()`](https://aokine.github.io/mqriskR/reference/lx_select.md)
  : Extract select-table survivor value
- [`npx_select()`](https://aokine.github.io/mqriskR/reference/npx_select.md)
  : Select-life survival probability
- [`nqx_select()`](https://aokine.github.io/mqriskR/reference/nqx_select.md)
  : Select-life death probability
- [`nmxq_select()`](https://aokine.github.io/mqriskR/reference/nmxq_select.md)
  : Deferred select-life death probability

## Mortality Improvement

Mortality projections and annuity valuation under mortality improvement
assumptions.

- [`qx_proj()`](https://aokine.github.io/mqriskR/reference/mortality_improvement_projection.md)
  [`px_proj()`](https://aokine.github.io/mqriskR/reference/mortality_improvement_projection.md)
  [`tpx_improved()`](https://aokine.github.io/mqriskR/reference/mortality_improvement_projection.md)
  [`axn_improved()`](https://aokine.github.io/mqriskR/reference/mortality_improvement_projection.md)
  [`naxn_improved()`](https://aokine.github.io/mqriskR/reference/mortality_improvement_projection.md)
  [`ax_improved()`](https://aokine.github.io/mqriskR/reference/mortality_improvement_projection.md)
  : Mortality improvement projection functions

## Life Insurance Models

Actuarial present values, second moments, variances, and covariances of
insurance benefit random variables.

### Annual Insurance Benefits

- [`Ax()`](https://aokine.github.io/mqriskR/reference/Ax.md) : Whole
  life insurance APV
- [`Axn1()`](https://aokine.github.io/mqriskR/reference/Axn1.md) : Term
  insurance APV
- [`nEx()`](https://aokine.github.io/mqriskR/reference/nEx.md) : Pure
  endowment APV
- [`Axn()`](https://aokine.github.io/mqriskR/reference/Axn.md) :
  Endowment insurance APV
- [`nAx()`](https://aokine.github.io/mqriskR/reference/nAx.md) :
  Deferred insurance APV

### Second Moments and Variances

- [`A2x()`](https://aokine.github.io/mqriskR/reference/A2x.md) : Second
  moment of whole life insurance PV
- [`A2xn1()`](https://aokine.github.io/mqriskR/reference/A2xn1.md) :
  Second moment of term insurance PV
- [`A2nEx()`](https://aokine.github.io/mqriskR/reference/A2nEx.md) :
  Second moment of pure endowment PV
- [`A2xn()`](https://aokine.github.io/mqriskR/reference/A2xn.md) :
  Second moment of endowment insurance PV
- [`A2nAx()`](https://aokine.github.io/mqriskR/reference/A2nAx.md) :
  Second moment of deferred insurance PV
- [`var_Ax()`](https://aokine.github.io/mqriskR/reference/var_Ax.md) :
  Variance of whole life insurance PV
- [`var_Axn1()`](https://aokine.github.io/mqriskR/reference/var_Axn1.md)
  : Variance of term insurance PV
- [`var_nEx()`](https://aokine.github.io/mqriskR/reference/var_nEx.md) :
  Variance of pure endowment PV
- [`var_Axn()`](https://aokine.github.io/mqriskR/reference/var_Axn.md) :
  Variance of endowment insurance PV
- [`var_nAx()`](https://aokine.github.io/mqriskR/reference/var_nAx.md) :
  Variance of deferred insurance PV
- [`cov_term_deferred()`](https://aokine.github.io/mqriskR/reference/cov_term_deferred.md)
  : Covariance of term and deferred insurance PVs
- [`cov_term_endow()`](https://aokine.github.io/mqriskR/reference/cov_term_endow.md)
  : Covariance of term insurance and pure endowment PVs

### Continuous Insurance Benefits

- [`Abarx()`](https://aokine.github.io/mqriskR/reference/Abarx.md) :
  Continuous whole life insurance APV
- [`Abarxn1()`](https://aokine.github.io/mqriskR/reference/Abarxn1.md) :
  Continuous term insurance APV
- [`Abarxn()`](https://aokine.github.io/mqriskR/reference/Abarxn.md) :
  Continuous endowment insurance APV
- [`nAbarx()`](https://aokine.github.io/mqriskR/reference/nAbarx.md) :
  Continuous deferred insurance APV
- [`A2barx()`](https://aokine.github.io/mqriskR/reference/A2barx.md) :
  Second moment of continuous whole life insurance PV
- [`A2barxn1()`](https://aokine.github.io/mqriskR/reference/A2barxn1.md)
  : Second moment of continuous term insurance PV
- [`A2barxn()`](https://aokine.github.io/mqriskR/reference/A2barxn.md) :
  Second moment of continuous endowment insurance PV
- [`A2nAbarx()`](https://aokine.github.io/mqriskR/reference/A2nAbarx.md)
  : Second moment of continuous deferred insurance PV
- [`var_Abarx()`](https://aokine.github.io/mqriskR/reference/var_Abarx.md)
  : Variance of continuous whole life insurance PV
- [`var_Abarxn1()`](https://aokine.github.io/mqriskR/reference/var_Abarxn1.md)
  : Variance of continuous term insurance PV
- [`var_Abarxn()`](https://aokine.github.io/mqriskR/reference/var_Abarxn.md)
  : Variance of continuous endowment insurance PV
- [`var_nAbarx()`](https://aokine.github.io/mqriskR/reference/var_nAbarx.md)
  : Variance of continuous deferred insurance PV

### Fractional Insurance Benefits

- [`Ax_m()`](https://aokine.github.io/mqriskR/reference/Ax_m.md) :
  m-thly whole life insurance APV
- [`Axn1_m()`](https://aokine.github.io/mqriskR/reference/Axn1_m.md) :
  m-thly term insurance APV
- [`Axn_m()`](https://aokine.github.io/mqriskR/reference/Axn_m.md) :
  m-thly endowment insurance APV
- [`nAx_m()`](https://aokine.github.io/mqriskR/reference/nAx_m.md) :
  m-thly deferred insurance APV
- [`A2x_m()`](https://aokine.github.io/mqriskR/reference/A2x_m.md) :
  Second moment of m-thly whole life insurance PV
- [`A2xn1_m()`](https://aokine.github.io/mqriskR/reference/A2xn1_m.md) :
  Second moment of m-thly term insurance PV
- [`A2xn_m()`](https://aokine.github.io/mqriskR/reference/A2xn_m.md) :
  Second moment of m-thly endowment insurance PV
- [`A2nAx_m()`](https://aokine.github.io/mqriskR/reference/A2nAx_m.md) :
  Second moment of m-thly deferred insurance PV
- [`var_Ax_m()`](https://aokine.github.io/mqriskR/reference/var_Ax_m.md)
  : Variance of m-thly whole life insurance PV
- [`var_Axn1_m()`](https://aokine.github.io/mqriskR/reference/var_Axn1_m.md)
  : Variance of m-thly term insurance PV
- [`var_Axn_m()`](https://aokine.github.io/mqriskR/reference/var_Axn_m.md)
  : Variance of m-thly endowment insurance PV
- [`var_nAx_m()`](https://aokine.github.io/mqriskR/reference/var_nAx_m.md)
  : Variance of m-thly deferred insurance PV

### Varying Insurance Benefits

- [`IAx()`](https://aokine.github.io/mqriskR/reference/IAx.md) :
  Increasing whole life insurance
- [`IAxn1()`](https://aokine.github.io/mqriskR/reference/IAxn1.md) :
  Increasing n-year term insurance
- [`DAxn1()`](https://aokine.github.io/mqriskR/reference/DAxn1.md) :
  Decreasing n-year term insurance
- [`IbarAbarx()`](https://aokine.github.io/mqriskR/reference/IbarAbarx.md)
  : Fully continuous increasing whole life insurance
- [`IAbarx()`](https://aokine.github.io/mqriskR/reference/IAbarx.md) :
  Piecewise-continuous increasing whole life insurance
- [`IbarAbarxn1()`](https://aokine.github.io/mqriskR/reference/IbarAbarxn1.md)
  : Fully continuous increasing n-year term insurance
- [`DbarAbarxn1()`](https://aokine.github.io/mqriskR/reference/DbarAbarxn1.md)
  : Fully continuous decreasing n-year term insurance
- [`DAbarxn1()`](https://aokine.github.io/mqriskR/reference/DAbarxn1.md)
  : Piecewise-continuous decreasing n-year term insurance

### Insurance Valuation under UDD

- [`udd_continuous_multiplier()`](https://aokine.github.io/mqriskR/reference/udd_continuous_multiplier.md)
  : UDD multiplier for continuous insurance approximations
- [`udd_mthly_multiplier()`](https://aokine.github.io/mqriskR/reference/udd_mthly_multiplier.md)
  : UDD multiplier for m-thly insurance approximations
- [`Abarx_udd()`](https://aokine.github.io/mqriskR/reference/Abarx_udd.md)
  : UDD approximation of continuous whole life insurance
- [`Abarxn1_udd()`](https://aokine.github.io/mqriskR/reference/Abarxn1_udd.md)
  : UDD approximation of continuous term insurance
- [`Abarxn_udd()`](https://aokine.github.io/mqriskR/reference/Abarxn_udd.md)
  : UDD approximation of continuous endowment insurance
- [`nAbarx_udd()`](https://aokine.github.io/mqriskR/reference/nAbarx_udd.md)
  : UDD approximation of continuous deferred insurance
- [`Ax_m_udd()`](https://aokine.github.io/mqriskR/reference/Ax_m_udd.md)
  : UDD approximation of m-thly whole life insurance
- [`Axn1_m_udd()`](https://aokine.github.io/mqriskR/reference/Axn1_m_udd.md)
  : UDD approximation of m-thly term insurance
- [`Axn_m_udd()`](https://aokine.github.io/mqriskR/reference/Axn_m_udd.md)
  : UDD approximation of m-thly endowment insurance
- [`nAx_m_udd()`](https://aokine.github.io/mqriskR/reference/nAx_m_udd.md)
  : UDD approximation of m-thly deferred insurance

### Supporting Interest Rate Functions

- [`double_force_i()`](https://aokine.github.io/mqriskR/reference/double_force_i.md)
  : Effective annual interest at doubled force
- [`double_force_delta()`](https://aokine.github.io/mqriskR/reference/double_force_delta.md)
  : Doubled force of interest

## Life Annuity Models

Present and accumulated values of life-contingent annuities under
alternative payment frequencies and benefit structures.

### Annual Life Annuities

- [`ax()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`adotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`abarx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`axn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`adotxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`abarxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`nax()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`nadotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`nabarx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`sxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`sdotxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`sbarxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  : Annual annuity functions

### Continuous Life Annuities

- [`ax()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`adotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`abarx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`axn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`adotxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`abarxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`nax()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`nadotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`nabarx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`sxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`sdotxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`sbarxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  : Annual annuity functions

### Fractional Life Annuities

- [`ax_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`adotx_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`axn_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`adotxn_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`nax_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`nadotx_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`sxn_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`sdotxn_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  : m-thly contingent annuity functions

### Accumulated Values of Life Annuities

- [`ax()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`adotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`abarx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`axn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`adotxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`abarxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`nax()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`nadotx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`nabarx()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`sxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`sdotxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  [`sbarxn()`](https://aokine.github.io/mqriskR/reference/annuity_annual.md)
  : Annual annuity functions
- [`ax_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`adotx_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`axn_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`adotxn_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`nax_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`nadotx_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`sxn_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  [`sdotxn_m()`](https://aokine.github.io/mqriskR/reference/annuity_mthly.md)
  : m-thly contingent annuity functions

### Varying Life Annuities

- [`Iax()`](https://aokine.github.io/mqriskR/reference/annuity_varying_payments.md)
  [`Iaxn()`](https://aokine.github.io/mqriskR/reference/annuity_varying_payments.md)
  [`Daxn()`](https://aokine.github.io/mqriskR/reference/annuity_varying_payments.md)
  [`Iadotx()`](https://aokine.github.io/mqriskR/reference/annuity_varying_payments.md)
  [`Iadotxn()`](https://aokine.github.io/mqriskR/reference/annuity_varying_payments.md)
  [`Dadotxn()`](https://aokine.github.io/mqriskR/reference/annuity_varying_payments.md)
  [`Iabarx()`](https://aokine.github.io/mqriskR/reference/annuity_varying_payments.md)
  [`Iabarxn()`](https://aokine.github.io/mqriskR/reference/annuity_varying_payments.md)
  [`Dabarxn()`](https://aokine.github.io/mqriskR/reference/annuity_varying_payments.md)
  : Varying-payment annuity functions

### Insurance-Annuity Identities

- [`annuity_identity_ax()`](https://aokine.github.io/mqriskR/reference/annuity_relationships.md)
  [`annuity_identity_adotx()`](https://aokine.github.io/mqriskR/reference/annuity_relationships.md)
  [`annuity_identity_abarx()`](https://aokine.github.io/mqriskR/reference/annuity_relationships.md)
  [`annuity_identity_axn()`](https://aokine.github.io/mqriskR/reference/annuity_relationships.md)
  [`annuity_identity_adotxn()`](https://aokine.github.io/mqriskR/reference/annuity_relationships.md)
  [`annuity_identity_abarxn()`](https://aokine.github.io/mqriskR/reference/annuity_relationships.md)
  [`annuity_identity_nax()`](https://aokine.github.io/mqriskR/reference/annuity_relationships.md)
  [`annuity_identity_nadotx()`](https://aokine.github.io/mqriskR/reference/annuity_relationships.md)
  [`annuity_identity_nabarx()`](https://aokine.github.io/mqriskR/reference/annuity_relationships.md)
  : Annuity-insurance relationships

### Annuity Valuation under UDD

- [`adotx_m_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md)
  [`adotxn_m_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md)
  [`nadotx_m_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md)
  [`ax_m_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md)
  [`axn_m_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md)
  [`nax_m_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md)
  [`sdotxn_m_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md)
  [`sxn_m_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md)
  [`abarx_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md)
  [`abarxn_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md)
  [`nabarx_udd()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_udd.md)
  : UDD annuity approximations

### Two-Term Woolhouse Approximations

- [`ax_m_woolhouse2()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse2.md)
  [`adotx_m_woolhouse2()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse2.md)
  [`nax_m_woolhouse2()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse2.md)
  [`nadotx_m_woolhouse2()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse2.md)
  [`axn_m_woolhouse2()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse2.md)
  [`adotxn_m_woolhouse2()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse2.md)
  [`sxn_m_woolhouse2()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse2.md)
  [`sdotxn_m_woolhouse2()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse2.md)
  [`abarx_woolhouse2()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse2.md)
  : Woolhouse 2-term annuity approximations

### Three-Term Woolhouse Approximations

- [`ax_m_woolhouse3()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse3.md)
  [`adotx_m_woolhouse3()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse3.md)
  [`nax_m_woolhouse3()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse3.md)
  [`nadotx_m_woolhouse3()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse3.md)
  [`axn_m_woolhouse3()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse3.md)
  [`adotxn_m_woolhouse3()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse3.md)
  [`abarx_woolhouse3()`](https://aokine.github.io/mqriskR/reference/annuity_approximations_woolhouse3.md)
  : Woolhouse 3-term annuity approximations

## Net Premiums

Net premium calculations for life insurance and annuity contracts under
the equivalence principle.

### Annual Net Premiums

- [`Px()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Px_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Gx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  : Premium, loss, and expense functions

### Limited-Payment Net Premiums

- [`Px()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Px_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Gx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  : Premium, loss, and expense functions

### Continuous Insurance and Premiums

- [`Px()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Px_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Gx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  : Premium, loss, and expense functions

### Fractional Net Premiums

- [`Px()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Px_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Gx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  : Premium, loss, and expense functions

### Premiums for Deferred Annuities

- [`PnAdotx()`](https://aokine.github.io/mqriskR/reference/PnAdotx.md) :
  Net premium for a deferred annuity-due
- [`Pnax()`](https://aokine.github.io/mqriskR/reference/Pnax.md) : Net
  premium for a deferred annuity-immediate

## Loss Random Variables

Expected values and variances of loss random variables at issue and
subsequent policy durations.

### Loss at Issue

- [`Px()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Px_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Gx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  : Premium, loss, and expense functions

### Future Loss

- [`ELtx()`](https://aokine.github.io/mqriskR/reference/ELtx.md) : Mean
  present value of loss at duration t for whole life insurance
- [`varLtx()`](https://aokine.github.io/mqriskR/reference/varLtx.md) :
  Variance of present value of loss at duration t for whole life
  insurance

## Net Premium Reserves

Prospective and retrospective reserves for life insurance and annuity
contracts.

### Prospective Reserves

- [`tVx()`](https://aokine.github.io/mqriskR/reference/tVx.md) : Whole
  life net level premium reserve
- [`tVxn1()`](https://aokine.github.io/mqriskR/reference/tVxn1.md) :
  Term insurance net level premium reserve
- [`tVnEx()`](https://aokine.github.io/mqriskR/reference/tVnEx.md) :
  Pure endowment net level premium reserve
- [`tVxn()`](https://aokine.github.io/mqriskR/reference/tVxn.md) :
  Endowment insurance net level premium reserve
- [`tVnAx()`](https://aokine.github.io/mqriskR/reference/deferred_insurance_reserves.md)
  [`htVnAx()`](https://aokine.github.io/mqriskR/reference/deferred_insurance_reserves.md)
  : Deferred insurance reserves
- [`tVnAdotx()`](https://aokine.github.io/mqriskR/reference/tVnAdotx.md)
  : Reserve for a deferred annuity-due
- [`tVnax()`](https://aokine.github.io/mqriskR/reference/tVnax.md) :
  Reserve for a deferred annuity-immediate

### Limited-Payment Reserves

- [`htVx()`](https://aokine.github.io/mqriskR/reference/htVx.md) : h-pay
  whole life net level premium reserve
- [`tVnAx()`](https://aokine.github.io/mqriskR/reference/deferred_insurance_reserves.md)
  [`htVnAx()`](https://aokine.github.io/mqriskR/reference/deferred_insurance_reserves.md)
  : Deferred insurance reserves

### Continuous and Fractional Reserves

- [`tVbarx()`](https://aokine.github.io/mqriskR/reference/tVbarx.md) :
  Whole life reserve with continuous premiums
- [`tVbarAbarx()`](https://aokine.github.io/mqriskR/reference/tVbarAbarx.md)
  : Fully continuous whole life reserve
- [`tVx_m()`](https://aokine.github.io/mqriskR/reference/tVx_m.md) :
  Whole life reserve with m-thly premiums

### Retrospective Reserves

- [`tVx_ret()`](https://aokine.github.io/mqriskR/reference/tVx_ret.md) :
  Retrospective whole life reserve
- [`tVxn_ret()`](https://aokine.github.io/mqriskR/reference/tVxn_ret.md)
  : Retrospective endowment insurance reserve
- [`tVxn1_ret()`](https://aokine.github.io/mqriskR/reference/tVxn1_ret.md)
  : Retrospective term insurance reserve

### Thiele’s Differential Equation

- [`thiele_dVdt()`](https://aokine.github.io/mqriskR/reference/thiele_dVdt.md)
  : Reserve derivative from Thiele's equation
- [`thiele_backward_step()`](https://aokine.github.io/mqriskR/reference/thiele_backward_step.md)
  : One backward numerical step for Thiele's equation
- [`thiele_backward_path()`](https://aokine.github.io/mqriskR/reference/thiele_backward_path.md)
  : Backward reserve path from a terminal value

## Gross Premiums and Expense Reserves

Gross premium and reserve calculations incorporating acquisition,
renewal, and settlement expenses.

- [`Px()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnEx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`tPnAx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PbarAbarxn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Px_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn1_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Pxn_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`PnAx_m()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0x()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn1()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0xn()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`EL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`varL0barAbarx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  [`Gx()`](https://aokine.github.io/mqriskR/reference/premium_functions.md)
  : Premium, loss, and expense functions
- [`tVGx()`](https://aokine.github.io/mqriskR/reference/gross_premium_expense_reserves.md)
  [`tVEx()`](https://aokine.github.io/mqriskR/reference/gross_premium_expense_reserves.md)
  : Whole life gross premium and expense reserves

## Modified and Fractional-Duration Reserves

Modified reserve methods and reserve valuation between policy
anniversaries.

- [`alphaF()`](https://aokine.github.io/mqriskR/reference/full_preliminary_term.md)
  [`betaF()`](https://aokine.github.io/mqriskR/reference/full_preliminary_term.md)
  [`tVFx()`](https://aokine.github.io/mqriskR/reference/full_preliminary_term.md)
  : Full preliminary term modified premiums and reserves
- [`tsVx()`](https://aokine.github.io/mqriskR/reference/fractional_duration_reserves.md)
  [`meanVx()`](https://aokine.github.io/mqriskR/reference/fractional_duration_reserves.md)
  : Fractional-duration whole life reserves
- [`tsVxn()`](https://aokine.github.io/mqriskR/reference/fractional_duration_term_endowment_reserves.md)
  [`tsVxn1()`](https://aokine.github.io/mqriskR/reference/fractional_duration_term_endowment_reserves.md)
  : Fractional-duration term and endowment reserves

## Gain and Loss Analysis

Analysis and decomposition of actuarial gains arising from deviations
from valuation assumptions.

### Net Premium Gain Analysis

- [`GT_disc()`](https://aokine.github.io/mqriskR/reference/GT_disc.md) :
  Total gain for a discrete insurance contract
- [`GM_disc()`](https://aokine.github.io/mqriskR/reference/GM_disc.md) :
  Mortality gain for a discrete insurance contract
- [`GI_disc()`](https://aokine.github.io/mqriskR/reference/GI_disc.md) :
  Interest gain for a discrete insurance contract
- [`GT_cont()`](https://aokine.github.io/mqriskR/reference/GT_cont.md) :
  Total gain for a continuous-style one-step recursion
- [`GM_cont()`](https://aokine.github.io/mqriskR/reference/GM_cont.md) :
  Mortality gain for a continuous-style recursion
- [`GI_cont()`](https://aokine.github.io/mqriskR/reference/GI_cont.md) :
  Interest gain for a continuous-style recursion

### Gross Premium Gain Analysis

- [`GTg_disc()`](https://aokine.github.io/mqriskR/reference/GTg_disc.md)
  : Total gross gain for a discrete insurance contract
- [`decompGg_disc()`](https://aokine.github.io/mqriskR/reference/decompGg_disc.md)
  : Ordered decomposition of gross gain

## Multiple-Life Models

Joint-life, last-survivor, and contingent insurance and annuity models.

### Survival and Failure Probabilities

- [`tpxy()`](https://aokine.github.io/mqriskR/reference/multilife_survival_probabilities.md)
  [`tqxy()`](https://aokine.github.io/mqriskR/reference/multilife_survival_probabilities.md)
  [`tpxybar()`](https://aokine.github.io/mqriskR/reference/multilife_survival_probabilities.md)
  [`tqxybar()`](https://aokine.github.io/mqriskR/reference/multilife_survival_probabilities.md)
  : Multi-life survival and failure probabilities
- [`tqxy1()`](https://aokine.github.io/mqriskR/reference/multilife_contingent_probabilities.md)
  [`tqyx1()`](https://aokine.github.io/mqriskR/reference/multilife_contingent_probabilities.md)
  [`tqxy2()`](https://aokine.github.io/mqriskR/reference/multilife_contingent_probabilities.md)
  [`tqyx2()`](https://aokine.github.io/mqriskR/reference/multilife_contingent_probabilities.md)
  : Contingent multi-life probabilities

### Joint-Life Insurance and Annuities

- [`nExy()`](https://aokine.github.io/mqriskR/reference/multilife_pure_endowments.md)
  [`nExybar()`](https://aokine.github.io/mqriskR/reference/multilife_pure_endowments.md)
  : Multi-life pure endowments
- [`adotxyn()`](https://aokine.github.io/mqriskR/reference/joint_life_annuities.md)
  [`axyn()`](https://aokine.github.io/mqriskR/reference/joint_life_annuities.md)
  [`adotxy()`](https://aokine.github.io/mqriskR/reference/joint_life_annuities.md)
  [`axy()`](https://aokine.github.io/mqriskR/reference/joint_life_annuities.md)
  : Joint-life annuities
- [`Axyn1()`](https://aokine.github.io/mqriskR/reference/joint_life_insurance.md)
  [`Axyn()`](https://aokine.github.io/mqriskR/reference/joint_life_insurance.md)
  [`Axy()`](https://aokine.github.io/mqriskR/reference/joint_life_insurance.md)
  : Joint-life insurance functions
- [`abarxy()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  [`abarxybar()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  [`abarx_y()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  [`abary_x()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  : Continuous multi-life annuities
- [`Abarxy()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abarxybar()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abarxy1()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abaryx1()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abarxy2()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abaryx2()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  : Continuous multi-life insurance

### Last-Survivor Insurance and Annuities

- [`nExy()`](https://aokine.github.io/mqriskR/reference/multilife_pure_endowments.md)
  [`nExybar()`](https://aokine.github.io/mqriskR/reference/multilife_pure_endowments.md)
  : Multi-life pure endowments
- [`adotxybarn()`](https://aokine.github.io/mqriskR/reference/last_survivor_annuities.md)
  [`axybarn()`](https://aokine.github.io/mqriskR/reference/last_survivor_annuities.md)
  [`adotxybar()`](https://aokine.github.io/mqriskR/reference/last_survivor_annuities.md)
  [`axybar()`](https://aokine.github.io/mqriskR/reference/last_survivor_annuities.md)
  : Last-survivor annuity functions
- [`Axybarn1()`](https://aokine.github.io/mqriskR/reference/last_survivor_insurance.md)
  [`Axybarn()`](https://aokine.github.io/mqriskR/reference/last_survivor_insurance.md)
  [`Axybar()`](https://aokine.github.io/mqriskR/reference/last_survivor_insurance.md)
  : Last-survivor insurance functions
- [`abarxy()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  [`abarxybar()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  [`abarx_y()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  [`abary_x()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  : Continuous multi-life annuities
- [`Abarxy()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abarxybar()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abarxy1()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abaryx1()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abarxy2()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abaryx2()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  : Continuous multi-life insurance

### Contingent and Reversionary Benefits

- [`ax_y()`](https://aokine.github.io/mqriskR/reference/reversionary_annuities.md)
  [`ay_x()`](https://aokine.github.io/mqriskR/reference/reversionary_annuities.md)
  : Reversionary annuity functions
- [`abarxy()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  [`abarxybar()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  [`abarx_y()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  [`abary_x()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_annuities.md)
  : Continuous multi-life annuities
- [`Abarxy()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abarxybar()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abarxy1()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abaryx1()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abarxy2()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  [`Abaryx2()`](https://aokine.github.io/mqriskR/reference/continuous_multilife_insurance.md)
  : Continuous multi-life insurance

## Multiple-Decrement Models

Multiple-decrement tables, associated single-decrement probabilities,
and fractional-duration assumptions.

### Multiple-Decrement Tables and Probabilities

- [`qxtau()`](https://aokine.github.io/mqriskR/reference/qxtau.md) :
  Total one-year decrement probability
- [`pxtau()`](https://aokine.github.io/mqriskR/reference/pxtau.md) :
  Total one-year survival probability
- [`dxj()`](https://aokine.github.io/mqriskR/reference/dxj.md) :
  Cause-specific numbers of decrements
- [`dxtau()`](https://aokine.github.io/mqriskR/reference/dxtau.md) :
  Total number of decrements
- [`md_table()`](https://aokine.github.io/mqriskR/reference/md_table.md)
  : Construct a multiple-decrement table
- [`npxtau_md()`](https://aokine.github.io/mqriskR/reference/npxtau_md.md)
  : Multiple-decrement survival probability from a table
- [`nqxj_md()`](https://aokine.github.io/mqriskR/reference/nqxj_md.md) :
  Cause-specific multiple-decrement probability from a table
- [`nqxtau_md()`](https://aokine.github.io/mqriskR/reference/nqxtau_md.md)
  : Total multiple-decrement probability from a table

### Constant Force Assumptions

- [`tpxprimej_cf()`](https://aokine.github.io/mqriskR/reference/tpxprimej_cf.md)
  : Single-decrement survival under a constant force
- [`tqxprimej_cf()`](https://aokine.github.io/mqriskR/reference/tqxprimej_cf.md)
  : Single-decrement failure under a constant force
- [`tpx_tau_cf()`](https://aokine.github.io/mqriskR/reference/tpx_tau_cf.md)
  : Total survival under constant cause-specific forces
- [`tqxj_cf()`](https://aokine.github.io/mqriskR/reference/tqxj_cf.md) :
  Cause-specific decrement probability under constant forces
- [`qx_dep_cf()`](https://aokine.github.io/mqriskR/reference/qx_dep_cf.md)
  : Multiple-decrement probabilities under constant forces

### Uniform Distribution of Decrements

- [`qxprime_mudd()`](https://aokine.github.io/mqriskR/reference/qxprime_mudd.md)
  : Associated single-decrement probabilities under MUDD
- [`tqxprime_mudd()`](https://aokine.github.io/mqriskR/reference/tqxprime_mudd.md)
  : Fractional-year associated single-decrement probabilities under MUDD
- [`qx_dep_sudd()`](https://aokine.github.io/mqriskR/reference/qx_dep_sudd.md)
  : Multiple-decrement probabilities under SUDD
- [`qxprime_sudd()`](https://aokine.github.io/mqriskR/reference/qxprime_sudd.md)
  : Associated single-decrement probabilities under SUDD

## Multiple-Decrement and Multi-State Applications

Insurance valuation, asset shares, transition probabilities, premiums,
and reserves in multiple-decrement and multi-state models.

### Insurance Valuation

- [`Axj_md()`](https://aokine.github.io/mqriskR/reference/Axj_md.md) :
  Discrete multiple-decrement insurance present value
- [`Abarxj_md()`](https://aokine.github.io/mqriskR/reference/Abarxj_md.md)
  : Continuous multiple-decrement insurance present value

### Asset Shares and Gain Analysis

- [`AS_path()`](https://aokine.github.io/mqriskR/reference/AS_path.md) :
  Projected asset-share path for two decrement causes
- [`AS_path_md()`](https://aokine.github.io/mqriskR/reference/AS_path_md.md)
  : General projected asset-share path
- [`gain_loss_md()`](https://aokine.github.io/mqriskR/reference/gain_loss_md.md)
  : Gain or loss in a two-cause multiple-decrement model

### Multi-State Models

- [`tp00_tp01_euler()`](https://aokine.github.io/mqriskR/reference/tp00_tp01_euler.md)
  : Euler approximation of disability-state probabilities
- [`markov_nstep_prob()`](https://aokine.github.io/mqriskR/reference/markov_nstep_prob.md)
  : Multi-step transition probability
- [`Pbar_trapz_ms()`](https://aokine.github.io/mqriskR/reference/Pbar_trapz_ms.md)
  : Continuous premium approximation in a disability model
- [`thiele_dVdt_01()`](https://aokine.github.io/mqriskR/reference/thiele_dVdt_01.md)
  : Reserve derivatives for a disability model with recovery
- [`thiele_path_01()`](https://aokine.github.io/mqriskR/reference/thiele_path_01.md)
  : Backward reserve path for a disability model with recovery

## Variable Interest Models

Actuarial valuation under variable interest rates, spot rates, forward
rates, and yield curves.

### Variable Interest Rate Valuation

- [`vt_var()`](https://aokine.github.io/mqriskR/reference/vt_var.md) :
  Discount factors under variable annual interest rates
- [`nEx_var()`](https://aokine.github.io/mqriskR/reference/variable_interest_apvs.md)
  [`Axn1_var()`](https://aokine.github.io/mqriskR/reference/variable_interest_apvs.md)
  [`Axn_var()`](https://aokine.github.io/mqriskR/reference/variable_interest_apvs.md)
  [`axn_var()`](https://aokine.github.io/mqriskR/reference/variable_interest_apvs.md)
  : Actuarial present values under variable annual interest rates

### Spot Rate Valuation

- [`nEx_spot()`](https://aokine.github.io/mqriskR/reference/spot_interest_apvs.md)
  [`Axn1_spot()`](https://aokine.github.io/mqriskR/reference/spot_interest_apvs.md)
  [`Axn_spot()`](https://aokine.github.io/mqriskR/reference/spot_interest_apvs.md)
  [`axn_spot()`](https://aokine.github.io/mqriskR/reference/spot_interest_apvs.md)
  : Actuarial present values under spot rates
- [`pv_spot_cashflows()`](https://aokine.github.io/mqriskR/reference/pv_spot_cashflows.md)
  : Present value of deterministic cash flows using spot rates

### Yield Curves and Forward Rates

- [`z_from_coupon_semi()`](https://aokine.github.io/mqriskR/reference/z_from_coupon_semi.md)
  : Bootstrap semiannual nominal spot rates
- [`z_from_coupon_annual()`](https://aokine.github.io/mqriskR/reference/z_from_coupon_annual.md)
  : Bootstrap annual effective spot rates
- [`fnk_from_z()`](https://aokine.github.io/mqriskR/reference/fnk_from_z.md)
  : Forward rate implied by spot rates
- [`forward_matrix_from_z()`](https://aokine.github.io/mqriskR/reference/forward_matrix_from_z.md)
  : Matrix of forward rates implied by spot rates
- [`z_from_fn1()`](https://aokine.github.io/mqriskR/reference/z_from_fn1.md)
  : Spot rates from one-year forward rates

## Universal Life Insurance

Universal life account values, equity-indexed interest crediting,
secondary guarantees, and statutory reserve calculations.

### Account Value Models

- [`coi_ul_typeB()`](https://aokine.github.io/mqriskR/reference/coi_ul_typeB.md)
  : Cost of insurance for Type B universal life
- [`AV_path_ul_typeB()`](https://aokine.github.io/mqriskR/reference/AV_path_ul_typeB.md)
  : Type B universal life account-value path
- [`AV_path_ul_typeA()`](https://aokine.github.io/mqriskR/reference/AV_path_ul_typeA.md)
  : Type A universal life account-value path

### Equity-Indexed Universal Life

- [`iP_eiul()`](https://aokine.github.io/mqriskR/reference/iP_eiul.md) :
  Point-to-point index growth rates
- [`iMA_eiul()`](https://aokine.github.io/mqriskR/reference/iMA_eiul.md)
  : Monthly-average index growth rate
- [`i_credit_eiul()`](https://aokine.github.io/mqriskR/reference/i_credit_eiul.md)
  : Credited rates from index growth rates

### Universal Life Decrement Models

- [`pxtau_ul()`](https://aokine.github.io/mqriskR/reference/ul_persistency.md)
  [`tpxtau_ul()`](https://aokine.github.io/mqriskR/reference/ul_persistency.md)
  : Universal life persistency probabilities

### Universal Life Reserves and Secondary Guarantees

- [`GMF_rollforward_ul()`](https://aokine.github.io/mqriskR/reference/GMF_rollforward_ul.md)
  : Guaranteed maturity fund roll-forward
- [`rt_ul()`](https://aokine.github.io/mqriskR/reference/rt_ul.md) :
  Account-value to guaranteed-fund ratio
- [`Vprefloor_crvm_ul()`](https://aokine.github.io/mqriskR/reference/Vprefloor_crvm_ul.md)
  : Pre-floor CRVM reserve
- [`ag38_prefunding_ratio()`](https://aokine.github.io/mqriskR/reference/ag38_prefunding_ratio.md)
  : AG 38 prefunding ratio
- [`ag38_reserve_ul()`](https://aokine.github.io/mqriskR/reference/ag38_reserve_ul.md)
  : AG 38 reserve calculation

## Profit Analysis

Profit testing, profitability measures, discounted payback periods, and
reserve adjustments.

- [`Pr_vector_disc()`](https://aokine.github.io/mqriskR/reference/Pr_vector_disc.md)
  : Profit vector for a discrete profit-analysis model
- [`Pi_signature()`](https://aokine.github.io/mqriskR/reference/Pi_signature.md)
  : Profit signature
- [`NPV_profit()`](https://aokine.github.io/mqriskR/reference/NPV_profit.md)
  : Net present value of a profit signature
- [`NPV_partial()`](https://aokine.github.io/mqriskR/reference/NPV_partial.md)
  : Partial net present values
- [`discounted_payback_period()`](https://aokine.github.io/mqriskR/reference/discounted_payback_period.md)
  : Discounted payback period
- [`IRR_profit()`](https://aokine.github.io/mqriskR/reference/IRR_profit.md)
  : Internal rate of return
- [`APV_gross_premiums()`](https://aokine.github.io/mqriskR/reference/APV_gross_premiums.md)
  : Actuarial present value of gross premiums
- [`profit_margin()`](https://aokine.github.io/mqriskR/reference/profit_margin.md)
  : Profit margin
- [`V_zeroized()`](https://aokine.github.io/mqriskR/reference/V_zeroized.md)
  : Zeroized reserves for a discrete death-benefit contract

## Pension Benefits

Defined contribution and defined benefit pension models, retirement
income, and actuarial funding methods.

### Salary Projection

- [`salary_scale()`](https://aokine.github.io/mqriskR/reference/salary_scale.md)
  : Salary scale under constant annual growth

### Defined Contribution Plans

- [`AVz_dc()`](https://aokine.github.io/mqriskR/reference/AVz_dc.md) :
  Accumulated value of defined contribution plan contributions
- [`Income_dc()`](https://aokine.github.io/mqriskR/reference/Income_dc.md)
  : Retirement income from a defined contribution accumulation
- [`replacement_ratio_dc()`](https://aokine.github.io/mqriskR/reference/replacement_ratio_dc.md)
  : Replacement ratio for a defined contribution plan
- [`contribution_rate_target()`](https://aokine.github.io/mqriskR/reference/contribution_rate_target.md)
  : Target contribution rate for a defined contribution plan

### Defined Benefit Plans

- [`PAB_fas()`](https://aokine.github.io/mqriskR/reference/PAB_fas.md) :
  Projected annual benefit under a final-average-salary plan
- [`PAB_cae()`](https://aokine.github.io/mqriskR/reference/PAB_cae.md) :
  Projected annual benefit under a career-average-earnings plan
- [`replacement_ratio_db()`](https://aokine.github.io/mqriskR/reference/replacement_ratio_db.md)
  : Replacement ratio for a defined benefit plan
- [`AB_fas()`](https://aokine.github.io/mqriskR/reference/AB_fas.md) :
  Accrued benefit under a final-average-salary plan
- [`AB_cae()`](https://aokine.github.io/mqriskR/reference/AB_cae.md) :
  Accrued benefit under a career-average-earnings plan
- [`APV_NR_db()`](https://aokine.github.io/mqriskR/reference/APV_NR_db.md)
  : Actuarial present value of a normal retirement benefit

### Actuarial Funding Methods

- [`NC_EAN_db()`](https://aokine.github.io/mqriskR/reference/NC_EAN_db.md)
  : Entry Age Normal normal cost
- [`NC_TUC_db()`](https://aokine.github.io/mqriskR/reference/NC_TUC_db.md)
  : Traditional Unit Credit normal cost
- [`AAL_TUC_db()`](https://aokine.github.io/mqriskR/reference/AAL_TUC_db.md)
  : Traditional Unit Credit accrued liability
- [`NC_PUC_db()`](https://aokine.github.io/mqriskR/reference/NC_PUC_db.md)
  : Projected Unit Credit normal cost
- [`AAL_PUC_db()`](https://aokine.github.io/mqriskR/reference/AAL_PUC_db.md)
  : Projected Unit Credit accrued liability
