library(rblp)
# The project shell supplies the pinned engine. Outside Nix the bridge is optional.
if (nzchar(Sys.getenv("RETICULATE_PYTHON")) && requireNamespace("reticulate", quietly = TRUE) &&
    reticulate::py_module_available("pyblp")) {
  p <- pyblp()
  p$options$verbose <- FALSE
  cereal <- example_data("nevo_products")
  problem <- p$Problem(p$Formulation("1 + prices + sugar + mushy"), as.list(cereal))
  fit <- problem$solve(method = "1s")
  stopifnot(max(abs(drop(fit$beta) - estimate_demand(~ prices + sugar + mushy, cereal,
                                                      method = "1s")$beta)) < 1e-7,
            max(abs(drop(fit$compute_shares()) - cereal$shares)) < 1e-12,
            identical(dim(fit$compute_elasticities()), c(96L, 24L)))

  # Compare the native two-step estimator against the pinned engine on every
  # market in its Nevo dataset (fixed data, no draws). See tests/reference.py
  # for the upstream revision. The native-only tests use bundled subsets.
  full <- utils::read.csv(p$data$NEVO_PRODUCTS_LOCATION)
  native <- estimate_demand(~ prices + sugar + mushy, full)
  reference <- p$Problem(p$Formulation("1 + prices + sugar + mushy"), as.list(full))$solve()
  stopifnot(nrow(full) == 2256L, length(unique(full$market_ids)) == 94L,
            max(abs(native$beta - drop(reference$beta))) < 1e-7,
            abs(native$objective - as.numeric(reference$objective)) < 1e-7)
}
