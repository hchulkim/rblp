market_shares <- function(utility, weights) {
  offset <- pmax(0, apply(utility, 2L, max))
  numerator <- exp(sweep(utility, 2L, offset))
  denominator <- exp(-offset) + colSums(numerator)
  drop(numerator %*% (weights / denominator))
}

#' Predict shares at counterfactual prices
#' @param results A fitted model returned by estimate_demand.
#' @param prices Optional numeric price vector in the original product row order.
#'   Product characteristics and unobserved qualities are held fixed.
#' @return Numeric vector of product shares in input order.
#' @examples
#' d <- example_data("nevo_products")
#' fit <- estimate_demand(~ prices + sugar + mushy, d)
#' head(compute_shares(fit, prices = d$prices * 1.1))
#' @export
compute_shares <- function(results, prices = NULL) {
  if (!inherits(results, "rblp_demand")) stop("Expected a fitted rblp demand model.")
  data <- results$product_data
  if (!is.null(prices)) {
    if (!is.numeric(prices) || !is.null(dim(prices)) || length(prices) != nrow(data) ||
        any(!is.finite(prices))) stop("Expected one finite price per product.")
    data$prices <- prices
  }
  design <- build_matrix(results$formulation, data)
  if (!is.null(results$fixed_effects))
    design <- design[, names(results$beta), drop = FALSE]
  delta <- drop(design %*% results$beta) + results$xi
  if (!is.null(results$fixed_effects)) delta <- delta + results$fixed_effects
  groups <- split(seq_len(nrow(data)), data$market_ids, drop = TRUE)
  agents <- results$agent_data
  if (!is.null(results$random)) {
    x2 <- build_matrix(results$random, data)
    nodes <- as.matrix(agents[paste0("nodes", seq_len(ncol(x2)) - 1L)])
    tastes <- results$sigma %*% t(nodes)
    agent_groups <- split(seq_len(nrow(agents)), agents$market_ids, drop = TRUE)
  }
  shares <- numeric(nrow(data))
  for (market in names(groups)) {
    i <- groups[[market]]
    if (!is.null(results$nesting)) {
      nests <- data[[results$nesting]][i]
      g <- match(nests, unique(nests))
      scale <- 1 - results$rho
      u <- delta[i] / scale
      peak <- as.numeric(tapply(u, factor(g, levels = seq_len(max(g))), max))
      numerator <- exp(u - peak[g])
      sums <- as.numeric(rowsum(numerator, g, reorder = FALSE))
      inclusive <- scale * (peak + log(sums))
      shares[i] <- numerator / sums[g] * market_shares(matrix(inclusive), 1)[g]
    } else if (is.null(results$random)) {
      shares[i] <- market_shares(matrix(delta[i]), 1)
    } else {
      a <- agent_groups[[market]]
      utility <- x2[i, , drop = FALSE] %*% tastes[, a, drop = FALSE] + delta[i]
      shares[i] <- market_shares(utility, agents$weights[a])
    }
  }
  shares
}

#' Compute own- and cross-price elasticities
#' @inheritParams compute_shares
#' @details Uses analytical derivatives for homogeneous and nested logit with
#'   an additive untransformed price. Other designs use centered derivatives. The perturbation for
#'   each price is machine epsilon to the one-third power times the greater
#'   of one and the absolute price.
#' @return A stacked matrix. Entry (j,k) is the percentage response of
#'   product j's share to the price of the kth product in its market.
#'   Smaller markets have trailing NaN entries.
#' @examples
#' d <- example_data("nevo_products")
#' fit <- estimate_demand(~ prices + sugar + mushy, d)
#' compute_elasticities(fit)[1:3, 1:3]
#' @export
compute_elasticities <- function(results) {
  baseline <- compute_shares(results)
  prices <- results$product_data[["prices"]]
  if (!is.numeric(prices) || !is.null(dim(prices)) || any(!is.finite(prices)))
    stop("Expected finite prices in the product data.")
  groups <- split(seq_along(prices), results$product_data$market_ids, drop = TRUE)
  out <- matrix(NaN, length(prices), max(lengths(groups)))
  terms <- attr(stats::terms(results$formulation, data = results$product_data), "term.labels")
  prices_used <- vapply(terms, function(term) "prices" %in% all.vars(str2lang(term)), logical(1))
  analytical <- is.null(results$random) && identical(unname(terms[prices_used]), "prices")
  for (i in groups) {
    if (analytical) {
      s <- baseline[i]
      jacobian <- sweep(diag(length(i)), 2L, s, "-")
      if (!is.null(results$nesting)) {
        nest <- results$product_data[[results$nesting]][i]
        within <- s / stats::ave(s, nest, FUN = sum)
        conditional <- sweep(outer(nest, nest, "=="), 2L, within, "*")
        jacobian <- jacobian + results$rho / (1 - results$rho) * (diag(length(i)) - conditional)
      }
      out[i, seq_along(i)] <- sweep(jacobian, 2L, prices[i] * results$beta["prices"], "*")
      next
    }
    for (k in seq_along(i)) {
      j <- i[k]
      step <- .Machine$double.eps^(1/3) * max(1, abs(prices[j]))
      high <- low <- prices
      high[j] <- high[j] + step
      low[j] <- low[j] - step
      diff <- compute_shares(results, high)[i] - compute_shares(results, low)[i]
      out[i, k] <- diff / (2 * step) * prices[j] / baseline[i]
    }
  }
  out
}
