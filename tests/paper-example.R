library(rblp)

if (nzchar(Sys.getenv("RETICULATE_PYTHON")) &&
    requireNamespace("kableExtra", quietly = TRUE) &&
    requireNamespace("reticulate", quietly = TRUE) && reticulate::py_module_available("pyblp")) {
  source(system.file("examples", "cereal-paper.R", package = "rblp", mustWork = TRUE))
  output <- tempfile()
  results <- render_cereal_paper(output)
  # PyBLP 1.3.0, revision d935faeb6502eb66d2776c7d11d47bcfed172c0a.
  # Official logit_nested tutorial, full dataset, two texture nests, no RNG.
  # The upstream tutorial reports alpha/(1-rho) to eight decimal places.
  adjusted <- with(results, as.numeric(nested$beta / (1 - nested$rho)))
  stopifnot(abs(adjusted - (-72.27074638)) < 1e-5)
  d <- read.csv(file.path(output, "elasticities.csv"))
  stopifnot(nrow(d) == 2256L, !anyDuplicated(d[c("market", "product")]),
            max(abs(d$nested - results$elasticities$nested)) < 1e-10)
  # Check the own-price derivative against the closed-form nested-logit formula.
  products <- read.csv(pyblp()$data$NEVO_PRODUCTS_LOCATION)
  group_share <- ave(products$shares, products$market_ids, products$mushy, FUN = sum)
  rho <- as.numeric(results$nested$rho)
  expected <- products$prices * as.numeric(results$nested$beta) *
    ((1 - rho * products$shares / group_share) / (1 - rho) - products$shares)
  stopifnot(identical(d$market, products$market_ids), identical(d$product, products$product_ids),
            max(abs(d$nested - expected)) < 1e-8,
            all(file.size(file.path(output, c("estimates.tex", "estimates.html",
                                              "elasticities.pdf", "elasticities.png"))) > 0))
}
