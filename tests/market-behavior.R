library(rblp)

# Reference: PyBLP 1.3.0, d935faeb6502eb66d2776c7d11d47bcfed172c0a.
# tests/reference.py prints the correlated-loadings benchmarks below.
# Use stored integration draws, no RNG. Interleave markets and reverse agents
# to check alignment when product and agent rows are ordered independently.
products <- example_data("nevo_products")[-1L, ]
products <- products[order(products$product_ids, products$market_ids), ]
agents <- example_data("nevo_agents")
agents <- agents[rev(seq_len(nrow(agents))), ]
linear <- ~ prices + sugar + mushy
random <- ~ 0 + prices + mushy
sigma <- matrix(c(.5, -.12, 0, .35), 2)
fit <- estimate_demand(linear, products, random, agents, sigma)
expected_beta <- c(-2.9358517219795, -9.9073590968742, .0467173074701, -.2656150426029)
stopifnot(max(abs(fit$beta - expected_beta)) < 1e-7,
          abs(fit$objective - 53.87335393707969) < 1e-7,
          max(abs(compute_shares(fit) - products$shares)) < 1e-12)

# Find the affected products by ID, independent of their current row numbers.
original <- example_data("nevo_products")
market <- products$market_ids == original$market_ids[1]
rows <- which(market)[match(original$product_ids[2:4], products$product_ids[market])]
new_prices <- products$prices
new_prices[rows[1]] <- 1.1 * new_prices[rows[1]]
changed <- compute_shares(fit, new_prices)
expected_shares <- c(.0069869652339, .0130062405914, .0057746769472)
stopifnot(max(abs(changed[rows] - expected_shares)) < 1e-11,
          max(abs(changed[!market] - products$shares[!market])) < 1e-12)

# Closed-form homogeneous logit elasticity for every product pair. This also
# verifies the meaning of columns and padding with unequal market sizes.
logit <- estimate_demand(linear, products)
elasticities <- compute_elasticities(logit)
stopifnot(identical(dim(elasticities), c(95L, 24L)),
          all(is.nan(elasticities[market, 24L])))
for (i in split(seq_len(nrow(products)), products$market_ids)) {
  j <- seq_along(i)
  weighted <- sweep(diag(length(i)), 2L, products$shares[i], "-")
  expected <- logit$beta["prices"] * sweep(weighted, 2L, products$prices[i], "*")
  stopifnot(max(abs(elasticities[i, j] - expected)) < 1e-7)
}

# Malformed inputs must fail at the relevant validation step.
check_error <- function(expr, message) {
  err <- tryCatch({expr; NULL}, error = identity)
  stopifnot(inherits(err, "error"), grepl(message, conditionMessage(err), fixed = TRUE))
}
missing_market <- agents[agents$market_ids != original$market_ids[1], ]
check_error(estimate_demand(linear, products, random, missing_market, sigma),
            "Agent markets must match")
check_error(estimate_demand(linear, products, random, transform(agents, weights = 2 * weights),
                            sigma), "Invalid agent draws or weights")
check_error(estimate_demand(linear, products, random, agents, t(sigma)), "lower triangular")
gap <- products
gap$demand_instruments1 <- NULL
check_error(estimate_demand(linear, gap), "consecutively numbered")
