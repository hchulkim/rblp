library(rblp)
# PyBLP 1.3.0, d935faeb6502eb66d2776c7d11d47bcfed172c0a.
# Nevo logit_nested tutorial, full products, default two-step robust GMM.
# Reproduce with tests/nested-reference.py. No random draws.
d <- example_data("nevo_products_full")
logit <- estimate_demand(~ prices, d, absorb = "product_ids")
d$demand_instruments20 <- ave(d$shares, d$market_ids, d$mushy, FUN = length)
nested <- estimate_demand(~ 0 + prices, d, nesting = "mushy")
near <- function(x, y, tol = 1e-7) stopifnot(length(x) == length(y), max(abs(x - y)) < tol)
near(c(logit$beta, logit$beta_se, logit$objective),
     c(-30.047102894012, 1.008588736755, 187.455512975386))
near(c(nested$beta, nested$beta_se, nested$rho, nested$rho_se, nested$objective),
     c(-7.838283450176, .481546179370, .891542790925, .019133272929, 690.259651177))
for (fit in list(logit, nested)) {
  near(compute_shares(fit), d$shares, 1e-12)
  # Perturb one price and check the entire within-market elasticity column.
  i <- which(d$market_ids == d$market_ids[1])
  high <- low <- d$prices
  high[i[2]] <- high[i[2]] + 1e-6
  low[i[2]] <- low[i[2]] - 1e-6
  derivative <- (compute_shares(fit, high) - compute_shares(fit, low)) / 2e-6
  near(compute_elasticities(fit)[i, 2L], derivative[i] * d$prices[i[2]] / d$shares[i])
  near(derivative[-i], rep(0, nrow(d) - length(i)))
}
near(tapply(logit$xi, d$product_ids, mean), rep(0, length(unique(d$product_ids))))
# Missing nest identifiers, unidentifiable singleton nests, and unsupported RC nesting.
small <- example_data("nevo_products")
bad <- transform(small, nest = NA_character_)
fails <- function(x) stopifnot(inherits(try(x, silent = TRUE), "try-error"))
fails(estimate_demand(~ prices, bad, nesting = "nest"))
fails(estimate_demand(~ prices, small, nesting = "product_ids"))
fails(estimate_demand(~ prices, small, random = ~ prices, nesting = "mushy"))
# For exactly generated log-share equations outside the supported interval,
# the quadratic one-step IV criterion attains its constrained minimum at a bound.
y <- log(small$shares / (1 - ave(small$shares, small$market_ids, FUN = sum)))
within <- log(small$shares / ave(small$shares, small$market_ids, small$mushy, FUN = sum))
for (rho in c(-.2, .995)) {
  small$prices <- (y - rho * within) / -3
  fit <- estimate_demand(~ 0 + prices, small, nesting = "mushy", method = "1s")
  near(fit$rho, max(0, min(.99, rho)))
  near(compute_shares(fit), small$shares, 1e-12)
}
