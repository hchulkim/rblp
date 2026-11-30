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

## Compare logit and nested logit on all 94 markets

This example follows the official PyBLP tutorial using rblp's Python interface and the complete Nevo fake cereal dataset. It estimates both models by two-step GMM on 2,256 product-market observations. The plain logit absorbs product fixed effects. The nested specification omits those effects, divides cereals into two texture groups using `mushy`, and adds the number of products in each market and nest to the excluded instruments. [PyBLP logit and nested logit tutorial](https://pyblp.readthedocs.io/en/stable/_notebooks/tutorial/logit_nested.html)

| Estimate (robust standard error) | Logit | Nested logit |
| --- | ---: | ---: |
| Price coefficient | −30.047 (1.009) | −7.838 (0.482) |
| Common nesting parameter | | 0.892 (0.019) |

The nesting estimate implies a strong tendency to substitute between cereals of the same texture. To compare predicted price sensitivity across specifications, look at own-price elasticities. The median across product-market observations is **−3.65** for logit and **−8.35** for nested logit. At the median, a 1% price increase therefore predicts a local share decline of about 3.65% or 8.35%, respectively. Both the fixed-effects specification and the substitution model change between columns.

![Cumulative distributions of own-price elasticities across 2,256 cereal product-market observations. The nested-logit distribution lies to the left of the logit distribution.](paper/elasticities.png)

*Figure. Each product-market observation has equal weight. At any elasticity on the horizontal axis, the vertical axis gives the percentage of observations at or below it.*

### Reproduce and use the paper outputs

After installing rblp, run the following in the project shell. The script loads the full data through the pinned engine, estimates both models, and writes the table and figure to the directory you supply.

```sh
Rscript inst/examples/cereal-paper.R paper-output
```

The [R script](cereal-paper.R) renders a [LaTeX table](paper/estimates.tex) and a [standalone HTML table](paper/estimates.html) with kableExtra. Use the [vector PDF](paper/elasticities.pdf) for typesetting or the [300 dpi PNG](paper/elasticities.png) in a word processor. The [figure data](paper/elasticities.csv) retain both product and market identifiers.

For LaTeX, load `booktabs` and `graphicx` in the preamble, then include the generated files in the manuscript body.

```latex
\input{paper-output/estimates.tex}

\begin{figure}
  \centering
  \includegraphics[width=\linewidth]{paper-output/elasticities.pdf}
  \caption{Own-price elasticities across the Nevo cereal markets.
  Each curve weights the 2,256 product-market observations equally.}
  \label{fig:cereal-elasticities}
\end{figure}
```
