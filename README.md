# rblp

Estimate differentiated-product demand in R. The native estimator fits homogeneous logit, common-parameter nested logit, and demand-only random-coefficients logit using one- or two-step GMM. It accepts integration nodes and weights, concentrates out linear coefficients, and can estimate selected entries of the random-coefficient loading matrix. The native functions require only R. For the full PyBLP API, including supply, simulation, micro moments and additional inference options, the project Nix shell also includes a pinned Python engine.

## Install from GitHub

Run this in R or RStudio. The native estimators and bundled datasets work with a standard R installation.

```r
install.packages("remotes")  # once
remotes::install_github("hchulkim/rblp")
library(rblp)
```

## Try the cereal example

After installation, run this in R.

```r
library(rblp)
products <- example_data("nevo_products")
agents <- example_data("nevo_agents")
x <- ~ prices + sugar + mushy
estimate_demand(x, products, method = "1s")$beta
# (Intercept)       prices        sugar        mushy
# -2.89982278 -10.57953379   0.06305955  -0.20230316

fit <- estimate_demand(x, products, ~ 0 + prices, agents, sigma = matrix(0.5))
fit$objective  # 50.64334
max(abs(fit$shares - products$shares))
```

The examples include all products and agents from the first four markets of the Nevo fake cereal data (96 products and 80 agent rows), and all 92 automobile products from the first BLP market. The CSVs retain upstream columns, row order, draws and weights. The cereal estimate above uses this subset and a specification without brand fixed effects.

See the [worked analyses](inst/examples/analyses.md) for a cereal price experiment, automobile instruments, and a full-sample nested logit comparison with manuscript-ready tables and figures.

## Fit nested logit in R

Use the complete Nevo cereal data to define texture nests and construct the additional excluded instrument used in the PyBLP tutorial. The related plain logit absorbs product fixed effects.

```r
d <- example_data("nevo_products_full")
plain <- estimate_demand(~ prices, d, absorb = "product_ids")
d$demand_instruments20 <- ave(d$shares, d$market_ids, d$mushy, FUN = length)
nested <- estimate_demand(~ 0 + prices, d, nesting = "mushy")
c(rho = nested$rho, robust_se = nested$rho_se)
#        rho  robust_se
# 0.89154279 0.01913327
```

These fits, their robust standard errors, and their elasticities are computed entirely in R. To render the paper tables, install the optional R package `kableExtra`.

## Optional PyBLP compatibility bridge

Use this interface to call Python explicitly for additional PyBLP features such as supply estimation. The project Nix shell provides the configured engine. For a regular R installation, start a fresh R session with Python 3.12 available and run this one-time setup to install the same upstream revision:

```r
install.packages("reticulate")
reticulate::virtualenv_create("rblp-py", python = "python3.12")
reticulate::virtualenv_install("rblp-py", packages = paste0(
  "https://github.com/jeffgortmaker/pyblp/archive/",
  "d935faeb6502eb66d2776c7d11d47bcfed172c0a.zip"
))
```

Use the path to your Python executable if it has a different name. In each new session, select the environment before the first Python call.

```r
reticulate::use_virtualenv("rblp-py", required = TRUE)  # outside the Nix shell
```

```r
p <- rblp::pyblp()
problem <- p$Problem(p$Formulation("1 + prices + sugar + mushy"),
                     as.list(rblp::example_data("nevo_products")))
results <- problem$solve(method = "1s")
results$compute_elasticities()
```

The engine exposes the classes and functions exported by PyBLP, including its complete example data locations under `p$data`. Pass a named list of columns for a product mapping, a matrix for a two-dimensional parameter, and an integer such as `5L` where Python expects an integer. Native formulas use R syntax and contrasts. Engine formulas use PyBLP syntax.

## How to cite

Cite the installed version of **rblp** when reporting results generated with the package. The following commands return the software reference in plain text and BibTeX.

```r
citation("rblp")
toBibtex(citation("rblp"))
```

Kim, Hyoungchul (2026). *rblp: Estimate Demand in Differentiated Product Markets*. R package version 0.1.0. [Software repository](https://github.com/hchulkim/rblp)

Credit the method, engine and example data as applicable:

- **Original BLP model.** Berry, Steven, James Levinsohn, and Ariel Pakes (1995). “Automobile Prices in Market Equilibrium.” *Econometrica*, 63(4), 841–890. [Article](https://doi.org/10.2307/2171802)
- **PyBLP.** Conlon, Christopher, and Jeff Gortmaker (2020). “Best practices for differentiated products demand estimation with PyBLP.” *The RAND Journal of Economics*, 51(4), 1108–1161. The native nested-logit example reproduces the PyBLP 1.3.0 tutorial. Credit PyBLP as the estimation engine for analyses that call `pyblp()`. [Article](https://doi.org/10.1111/1756-2171.12352) · [PyBLP citation guidance](https://pyblp.readthedocs.io/en/stable/introduction.html#citation)
- **Fake cereal data.** Nevo, Aviv (2000). “A Practitioner's Guide to Estimation of Random-Coefficients Logit Models of Demand.” *Journal of Economics & Management Strategy*, 9(4), 513–548. [Upstream reference](https://pyblp.readthedocs.io/en/stable/references.html#nevo-2000a)

## Reference and coverage

The reference is the supplied [PyBLP 1.3.0 snapshot](https://github.com/jeffgortmaker/pyblp/tree/d935faeb6502eb66d2776c7d11d47bcfed172c0a). PyBLP's MIT notice is in `inst/extdata/PyBLP-LICENSE.txt`. Its data module attributes the cereal data to Aviv Nevo and the automobile data to the Andrews, Gentzkow and Shapiro replication of BLP. The original archive stays under `legacy/`. The R source archive contains its own small fixtures. The Nix shell fetches the engine by revision and verifies its content hash.

| Upstream call or module | R entry point | Coverage |
| --- | --- | --- |
| construction.build_id_data, build_ownership | build_id_data, build_ownership | Uneven firm allocation, single-product and monopoly ownership, asymmetric weights, interleaved markets and padding |
| construction.build_matrix, build_blp_instruments | build_matrix, build_blp_instruments | R model formulas, missing data and all eight stored BLP auto instruments |
| Problem.solve, markets and results | estimate_demand | Nevo coefficients, objective and mean utilities in one- and two-step fits, fixed and optimized loadings, share recovery and convergence errors |
| ProblemResults.compute_shares, compute_elasticities | compute_shares, compute_elasticities | Counterfactual cereal shares and own- and cross-price elasticities |
| configurations, economies, primitives, micro, results, construction, options, utilities | pyblp() | Python API access. Integration test exercises Problem, solve, shares and elasticities |
| data | example_data or pyblp()$data | Native subsets and upstream file locations |

Native estimation uses standard R model matrices, strictly positive shares, complete IDs, a full-rank instrument system and supplied quadrature weights that sum to one per market. Plain and nested logit support one absorbed fixed-effect dimension and robust standard errors. The nested estimator fits one shared parameter on [0, 0.99]. Random-coefficients fits can estimate selected normal loadings. Use the engine interface for demographic interactions, other integration rules, random-coefficients inference, supply-side moments, simulation and additional post-estimation methods. R vectors and coefficient names follow R conventions. Zero-based generated market and firm IDs match upstream.

## Build and check a source checkout

From the repository root, enter `nix-shell --pure`. Run all R commands there.

```sh
Rscript -e 'roxygen2::roxygenise()'
R CMD build .
archive=$(Rscript -e 'd <- read.dcf("DESCRIPTION"); cat(paste0(d[1,"Package"], "_", d[1,"Version"], ".tar.gz"))')
R CMD check --no-manual "$archive"
R CMD INSTALL --library="$PWD/.Rlib" "$archive"
Rscript -e 'library(rblp); print(estimate_demand(~ prices + sugar + mushy, example_data("nevo_products"), method = "1s")$beta)'
```

To reproduce the numerical reference values from the repository root in that shell, run `python tests/reference.py`. The R regression tests use stored values and are independent of Python. The separate bridge test uses the optional engine. Upstream's test entry point is `python -m pytest tests` in its source checkout with its test extras installed. Its formulation, integration, iteration, optimization and BLP suites cover a wider API than the R regression tests.

See [the Nix setup instructions](setup-nix-shell.md) for dependency changes.
