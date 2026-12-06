# Chapter 4: Optional R Checks
# Exercises 4-5 and 4-9
#
# These exercises are open-ended and do not have unique
# numerical answers. The following analyses illustrate
# how an insurer might evaluate portfolio risk and
# capital adequacy under simplified assumptions.
#
# Assumptions:
# - Claims are independent across insured lives.
# - Each insured life has the same claim probability q.
# - All premiums are collected at the beginning of the year.
# - Claims are evaluated in aggregate at the end of the year.
# - Expenses, interest, and reinsurance are ignored.
#
# Neither exercise specifies a claim probability.
# Therefore, q is treated as a sensitivity parameter.


# --------------------------------------------------
# Common functions
# --------------------------------------------------

# Exact probability of end-of-year insolvency
prob_ruin <- function(n, q, capital,
                      benefit = 1000, prem = 50) {

  # Maximum number of claims the insurer can pay
  k <- floor((capital + n * prem) / benefit)

  # Probability that the claim count exceeds k
  pbinom(k, size = n, prob = q, lower.tail = FALSE)
}


# Minimum capital for a target insolvency probability
required_capital <- function(n, q, alpha = 0.01,
                             benefit = 1000, prem = 50) {

  # Claim count at the (1 - alpha) quantile
  k <- qbinom(1 - alpha, size = n, prob = q)

  # Required capital after allowing for premium income
  max(0, benefit * k - n * prem)
}


# Simulate end-of-year surplus
simulate_surplus <- function(n, q, capital,
                             benefit = 1000, prem = 50,
                             n_sims = 10000) {

  claims <- rbinom(n_sims, size = n, prob = q)

  capital + n * prem - benefit * claims
}


# --------------------------------------------------
# Exercise 4-5: Risk Mitigation, Inc.
# --------------------------------------------------

capital <- 2000
benefit <- 1000
prem <- 50

# Illustrative claim probabilities
q_values <- c(0.01, 0.02, 0.04, 0.05, 0.06)

# Candidate portfolio sizes
n_values <- c(10, 20, 50, 100, 200, 500, 1000)


# (1) How many policies should the insurer sell?
#
# Compare insolvency probabilities and expected profits
# across portfolio sizes and claim probabilities.

res_4_5 <- expand.grid(
  n = n_values,
  q = q_values
)

res_4_5$prob_ruin <- mapply(
  function(n, q) prob_ruin(n, q, capital, benefit, prem),
  res_4_5$n, res_4_5$q
)

res_4_5$expected_profit <-
  res_4_5$n * (prem - benefit * res_4_5$q)

print(res_4_5)


# Interpretation:
# Selling more policies can improve diversification,
# but the appropriate portfolio size depends on the
# claim probability, premium adequacy, available
# capital, and the insurer's tolerance for insolvency.
#
# The expected profit per policy is 50 - 1000*q.
# Ignoring expenses, the break-even claim probability
# is therefore 0.05.
#
# If q > 0.05, expected profit is negative.
# Diversification cannot correct inadequate pricing.


# (2) How much capital should the insurer hold?
#
# Assume an illustrative maximum acceptable
# insolvency probability of 1%.

alpha <- 0.01

res_4_5$capital_required <- mapply(
  function(n, q) required_capital(
    n, q, alpha, benefit, prem
  ),
  res_4_5$n, res_4_5$q
)

print(res_4_5)


# Interpretation:
# Compare the required capital with the available
# capital of 2000.
#
# Portfolio sizes requiring more than 2000 would
# require additional capital, changes in pricing,
# reduced exposure, or other risk-management measures.


# Optional simulation for an illustrative scenario

set.seed(1)

surplus <- simulate_surplus(
  n = 100, q = 0.04, capital = capital
)

c(
  simulated_prob_ruin = mean(surplus < 0),
  exact_prob_ruin = prob_ruin(100, 0.04, capital),
  mean_surplus = mean(surplus),
  q05_surplus = unname(quantile(surplus, 0.05))
)


# (3) What happens if there are no claims?
#
# Suppose the insurer sells 100 policies.

n <- 100

premium_income <- n * prem
claim_expenses <- 0
profit <- premium_income - claim_expenses
ending_surplus <- capital + profit

c(
  initial_capital = capital,
  premium_income = premium_income,
  claim_expenses = claim_expenses,
  profit = profit,
  ending_surplus = ending_surplus
)


# Interpretation:
# Under the simplified assumptions, premium income
# is 5000 and profit is 5000.
# Ending surplus is therefore 7000.
#
# The initial paid-in capital is a contribution
# from shareholders, not income or profit.
#
# Actual insurance accounting would also consider
# expenses, reserves, and other liabilities.


# --------------------------------------------------
# Exercise 4-9: New Beginnings, Inc.
# --------------------------------------------------

capital <- 3000
benefit <- 1000

# Premium is not specified in Exercise 4-9.
# Assume the same premium as in Exercise 4-5.
prem <- 50


# (1) Compare accepting the entire group with
# accepting smaller blocks of employees.

n_values <- c(100, 250, 500, 1000)
q_values <- c(0.01, 0.02, 0.04, 0.05, 0.06)

res_4_9 <- expand.grid(
  n = n_values,
  q = q_values
)

res_4_9$prob_ruin <- mapply(
  function(n, q) prob_ruin(n, q, capital, benefit, prem),
  res_4_9$n, res_4_9$q
)

res_4_9$capital_required <- mapply(
  function(n, q) required_capital(
    n, q, 0.01, benefit, prem
  ),
  res_4_9$n, res_4_9$q
)

print(res_4_9)


# Interpretation:
# Accepting all 1000 employees increases the insurer's
# exposure substantially. Under independent claims
# and adequate pricing, a larger portfolio may benefit
# from diversification.
#
# However, if pricing is inadequate, accepting more
# policies can increase the likelihood of insolvency.
#
# The insurer should evaluate whether its initial
# capital of 3000 is sufficient for the proposed
# portfolio.


# (2) What additional risks arise from insuring
# employees of the same company?
#
# The independent binomial model does not capture
# potential dependence among employee claims.
#
# Employees may share occupational, geographical,
# or other common exposures. A single event could
# therefore generate multiple claims.
#
# Such dependence may reduce the diversification
# benefits suggested by the independent model.


# (3) How could the insurer reduce these risks?
#
# Possible risk-management measures include:
#
# - Obtaining additional capital.
# - Purchasing appropriate reinsurance.
# - Limiting exposure to a single employer.
# - Diversifying across employers and industries.
# - Evaluating occupational and other shared risks.
# - Adjusting premiums to reflect the underlying risk.
#
# There is no unique optimal decision. The appropriate
# strategy depends on the insurer's financial resources,
# risk assessment, and tolerance for insolvency.

