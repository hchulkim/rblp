# Demand estimation and a cereal price experiment in R

These examples use the four complete Nevo cereal markets and the first BLP automobile market bundled with rblp. Run the R blocks in order in one session. All draws, prices and shares come from the package fixtures.

## Start R

From the repository root, enter the project shell and install the package into its local R library.

```sh
nix-shell --pure
R CMD INSTALL --library="$PWD/.Rlib" .
R
```

## Compare two cereal demand models

Estimate two-step GMM on 96 product rows. Both models include price, sugar and the mushy-cereal indicator. The mixed logit allows consumers' price coefficients to vary around their mean. Here we fix the loading at 0.5 and integrate over the 80 bundled agent rows.

```r
library(rblp)
products <- example_data("nevo_products")
agents <- example_data("nevo_agents")
x <- ~ prices + sugar + mushy
logit <- estimate_demand(x, products)
mixed <- estimate_demand(x, products, ~ 0 + prices, agents, sigma = matrix(0.5))
round(cbind(logit = logit$beta, mixed = mixed$beta), 4)
```

| Coefficient | Logit | Mixed logit |
| --- | ---: | ---: |
| Intercept | -2.8383 | -2.8394 |
| Price | -10.8124 | -10.8488 |
| Sugar | 0.0502 | 0.0509 |
| Mushy | -0.1052 | -0.0966 |

The negative mean price coefficient implies that higher prices reduce mean utility in both fits. The next calculation translates the mixed-logit coefficient into a change in predicted purchases.

## Raise one cereal's price by 10%

In market `C01Q1`, raise the price of product `F1B04` alone. Hold other prices, product qualities and preferences fixed, then predict how purchases shift within that market.

```r
i <- which(products$market_ids == "C01Q1")
j <- i[products$product_ids[i] == "F1B04"]
prices <- products$prices
prices[j] <- 1.1 * prices[j]
after <- compute_shares(mixed, prices)
before <- products$shares
share_pct <- function(s) {
  100 * c(F1B04 = s[j], other_cereals = sum(s[setdiff(i, j)]),
          outside = 1 - sum(s[i]))
}
round(cbind(before = share_pct(before), after = share_pct(after)), 4)
```

| Share of market (%) | Before | After |
| --- | ---: | ---: |
| F1B04 | 1.2417 | 1.1501 |
| Other cereals combined | 43.2358 | 43.2759 |
| Outside option | 55.5225 | 55.5740 |

The cereal loses about 0.092 percentage points of market share. Other cereals gain about 0.040 points, and the remaining 0.052 points go to the outside option. These are model predictions for a price change with competitors' prices held fixed.

## Build instruments for the automobile market

The BLP instrument builder sums each characteristic over other products sold by the same firm and over products sold by rival firms. The formula includes an intercept, so the first column of each four-column block counts products.

```r
cars <- example_data("blp_products")
z <- build_blp_instruments(~ hpwt + air + mpd, cars)
c(same_firm_other = z[1, 1], rivals = z[1, 5], total_products = nrow(cars))
```

For the first car, the counts are **4 other products from its firm** and **87 rival products**. Including the car itself accounts for all 92 products in the market.
