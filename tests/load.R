library(rblp)

# PyBLP 1.3.0 d935faeb6502eb66d2776c7d11d47bcfed172c0a.
# tests/reference.py regenerates the numerical benchmarks from the CSV inputs.
# All integration nodes and weights come from the fixture. No sampled draws.
near <- function(x, y, tol = 1e-7) {
  stopifnot(length(x) == length(y), max(abs(as.numeric(x) - as.numeric(y))) < tol)
}
fails <- function(x) stopifnot(inherits(try(x, silent = TRUE), "try-error"))
cereal <- example_data("nevo_products")
agents <- example_data("nevo_agents")
autos <- example_data("blp_products")
stopifnot(nrow(cereal) == 96L, nrow(agents) == 80L, nrow(autos) == 92L)
x <- ~ prices + sugar + mushy
near(build_blp_instruments(~ hpwt + air + mpd, autos),
     as.matrix(autos[paste0("demand_instruments", 0:7)]))
ids <- build_id_data(2, 5, 3)
near(ids$firm_ids, rep(c(0, 0, 1, 1, 2), 2))
unequal <- ids[c(1, 7, 4), ]
stopifnot(identical(build_ownership(unequal), matrix(c(1,1,0,0,NaN,1), 3)),
          identical(build_ownership(unequal["market_ids"], "monopoly"),
                    matrix(c(1,1,1,1,NaN,1), 3)))
near(build_ownership(ids[1:5, ], "single"), diag(5))
asym <- build_ownership(unequal, function(f, g) f + 2 * g)
near(asym[c(1,3), ], rbind(c(0,2),c(1,3)))
for (method in c("1s", "2s")) {
  one <- method == "1s"
  fit <- estimate_demand(x, cereal, method = method)
  near(fit$beta, if (one) c(-2.899822782,-10.579533788,.063059545,-.202303163)
       else c(-2.838305096,-10.812448581,.050212426,-.105173950))
  near(fit$objective, if (one) 62.956894110 else 50.620777039)
  near(head(fit$delta, 3), c(-3.800289010,-4.264046139,-3.754845547))
  rc <- estimate_demand(x, cereal, ~ 0 + prices, agents, matrix(.5), method = method)
  near(rc$shares, cereal$shares, 1e-12)
  near(rc$beta, if (one) c(-2.893384753,-10.654031614,.063146529,-.201525599)
       else c(-2.839363643,-10.848822808,.050868616,-.096572996))
  near(rc$objective, if (one) 63.427939527 else 50.643343262)
  near(head(rc$delta, 3), c(-3.806510507,-4.274315209,-3.766960495))
}
optimized <- estimate_demand(x, cereal, ~ 0 + prices, agents, matrix(.5), matrix(TRUE), "1s")
near(optimized$sigma, 0)
near(optimized$objective, 62.956894110)
fails(build_id_data(1, 2, 3))
fails(build_id_data(NA_real_, 2, 1))
fails(build_matrix(~ shares, transform(cereal, shares = NA_real_)))
fails(build_ownership(cereal[FALSE, ]))
fails(build_ownership(transform(cereal, firm_ids = NA_integer_)))
fails(estimate_demand(x, transform(cereal, shares = .9)))
fails(estimate_demand(x, cereal, ~ prices, agents, matrix(1)))
fails(estimate_demand(x, cereal, ~ 0 + prices, agents, matrix(1), max_iterations = 1))
near(compute_shares(fit), cereal$shares, 1e-12)
near(compute_shares(rc), cereal$shares, 1e-12)
near(head(compute_shares(fit, cereal$prices * 1.1), 3), c(.01218171,.00732042,.01194338))
near(head(compute_shares(rc, cereal$prices * 1.1), 3), c(.01218238,.00732317,.01194975))
elasticities <- compute_elasticities(rc)
stopifnot(identical(dim(elasticities), c(96L, 24L)))
near(elasticities[1:2, 1:3], rbind(c(-.76577238,.00958363,.01848590),
                                    c(.00962089,-1.21772736,.01848364)))
fails(compute_shares(rc, 1))
