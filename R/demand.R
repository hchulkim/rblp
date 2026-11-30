#' Estimate demand by instrumental variables and GMM
#'
#' Inverts product shares with an outside good of utility zero, then
#' concentrates the linear parameters out of the GMM criterion. With random
#' coefficients, each agent has tastes sigma times its vector of normal draws.
#' The second step uses centered heteroskedasticity-robust moments.
#' @param formulation One-sided formula for the linear utility regressors.
#' @param product_data Product data frame with market_ids, shares, prices and
#'   excluded instruments named demand_instruments0, demand_instruments1, etc.
#'   Terms involving prices are endogenous. All other design columns are
#'   automatically included in the instruments.
#' @param random Optional one-sided formula for random-coefficient regressors.
#' @param agent_data Agent data frame with matching market_ids, weights summing
#'   to one per market, and standard normal draws nodes0, nodes1, etc.
#' @param sigma Lower triangular loading matrix, in random formula column order.
#' @param free Optional logical matrix selecting elements of sigma to estimate.
#'   All elements are fixed by default. Free diagonal elements are nonnegative.
#' @param method "2s" for two-step GMM or "1s" for the initial 2SLS weighting.
#' @param tolerance Positive absolute tolerance for each market contraction.
#' @param max_iterations Maximum contraction updates per market.
#' @return A list with named linear coefficients beta, loading matrix sigma,
#'   mean utilities delta, unobserved quality xi, predicted shares, and the
#'   sample-size-scaled GMM objective. Product vectors follow input row order.
#' @examples
#' cereal <- example_data("nevo_products")
#' estimate_demand(~ prices + sugar + mushy, cereal, method = "1s")$beta
#' @export
estimate_demand <- function(formulation, product_data, random = NULL,
                            agent_data = NULL, sigma = NULL, free = NULL,
                            method = c("2s", "1s"), tolerance = 1e-13,
                            max_iterations = 5000L) {
  method <- match.arg(method)
  markets <- check_ids(product_data, "market_ids")
  groups <- split(seq_along(markets), markets, drop = TRUE)
  shares <- product_data[["shares"]]
  if (!is.numeric(shares) || !is.null(dim(shares)) || any(!is.finite(shares) | shares <= 0))
    stop("Expected positive finite product shares.")
  totals <- vapply(groups, function(i) sum(shares[i]), numeric(1))
  if (any(totals >= 1)) stop("Each market needs a positive outside share.")
  initial <- log(shares) - log1p(-totals[match(as.character(markets), names(groups))])
  x <- build_matrix(formulation, product_data)
  terms <- attr(stats::terms(formulation, data = product_data), "term.labels")
  price_terms <- vapply(terms, function(term) "prices" %in% all.vars(str2lang(term)), logical(1))
  exogenous <- !attr(x, "assign") %in% which(price_terms)
  cols <- numbered_columns(product_data, "demand_instruments")
  excluded <- as.matrix(product_data[, cols, drop = FALSE])
  z <- cbind(excluded, x[, exogenous, drop = FALSE])
  if (!ncol(x) || ncol(z) < ncol(x) || !is.numeric(z) || any(!is.finite(z)))
    stop("Expected finite instruments identifying every linear parameter.")
  n <- nrow(x)
  if (!positive_integer(max_iterations) || !is.numeric(tolerance) ||
      length(tolerance) != 1L || !is.finite(tolerance) || tolerance <= 0)
    stop("Invalid contraction controls.")
  if (is.null(random)) {
    if (!is.null(agent_data) || !is.null(sigma) || !is.null(free))
      stop("Agent data and loadings require a random formula.")
    invert <- function(sigma) list(delta = unname(initial), shares = shares)
  } else {
    x2 <- build_matrix(random, product_data)
    k <- ncol(x2)
    if (!k || !is.numeric(sigma) || !identical(dim(sigma), c(k, k)) ||
        any(!is.finite(sigma)) || any(sigma[upper.tri(sigma)] != 0))
      stop("Expected a finite lower triangular sigma matching the random formula.")
    if (is.null(free)) free <- matrix(FALSE, k, k)
    if (!is.logical(free) || !identical(dim(free), dim(sigma)) || anyNA(free) ||
        any(free[upper.tri(free)]) || any(diag(sigma)[diag(free)] < 0))
      stop("Invalid free loading mask or starting value.")
    agents <- check_ids(agent_data, "market_ids")
    if (!setequal(as.character(markets), as.character(agents))) stop("Agent markets must match products.")
    cols <- paste0("nodes", seq_len(k) - 1L)
    if (!all(cols %in% names(agent_data))) stop("Missing agent nodes.")
    nodes <- as.matrix(agent_data[, cols, drop = FALSE])
    weights <- agent_data[["weights"]]
    if (!is.numeric(nodes) || any(!is.finite(nodes)) || !is.numeric(weights) ||
        !is.null(dim(weights)) || any(!is.finite(weights)) ||
        any(abs(tapply(weights, agents, sum) - 1) > 1e-8, na.rm = TRUE))
      stop("Invalid agent draws or weights.")
    agent_groups <- split(seq_along(agents), agents, drop = TRUE)
    invert <- function(sigma) {
      delta <- unname(initial)
      fitted <- numeric(n)
      for (market in names(groups)) {
        i <- groups[[market]]
        a <- agent_groups[[market]]
        mu <- x2[i, , drop = FALSE] %*% sigma %*% t(nodes[a, , drop = FALSE])
        for (iteration in seq_len(max_iterations)) {
          utility <- mu + delta[i]
          fitted[i] <- market_shares(utility, weights[a])
          if (any(!is.finite(fitted[i]) | fitted[i] <= 0)) stop("Invalid predicted shares.")
          change <- log(shares[i]) - log(fitted[i])
          if (max(abs(change)) <= tolerance) break
          if (iteration == max_iterations) stop("Share inversion did not converge in market ", market)
          delta[i] <- delta[i] + change
        }
      }
      list(delta = delta, shares = fitted)
    }
  }
  zx <- crossprod(z, x) / n
  fit_step <- function(w, sigma) {
    evaluate <- function(values) {
      if (length(values)) sigma[free] <- values
      fit <- invert(sigma)
      zd <- crossprod(z, fit$delta) / n
      left <- crossprod(zx, w)
      beta <- drop(solve(left %*% zx, left %*% zd))
      xi <- fit$delta - drop(x %*% beta)
      g <- crossprod(z, xi) / n
      c(fit, list(beta = beta, xi = xi, sigma = sigma,
                  objective = drop(n * crossprod(g, w %*% g))))
    }
    values <- sigma[free]
    if (length(values)) {
      lower <- ifelse(row(sigma)[free] == col(sigma)[free], 0, -Inf)
      opt <- stats::optim(values, function(v) evaluate(v)$objective,
                          method = "L-BFGS-B", lower = lower)
      if (opt$convergence != 0) stop("Loading optimization failed: ", opt$message)
      values <- opt$par
    }
    evaluate(values)
  }
  fit <- fit_step(solve(crossprod(z) / n), sigma)
  if (method == "2s") {
    centered <- scale(z * fit$xi, center = TRUE, scale = FALSE)
    fit <- fit_step(solve(crossprod(centered) / n), fit$sigma)
  }
  fit$product_data <- product_data
  fit$formulation <- formulation
  fit$random <- random
  fit$agent_data <- agent_data
  class(fit) <- "rblp_demand"
  fit
}

numbered_columns <- function(data, prefix) {
  hits <- grep(paste0("^", prefix, "[0-9]+$"), names(data), value = TRUE)
  expected <- paste0(prefix, seq_along(hits) - 1L)
  if (length(hits) && !setequal(hits, expected)) stop("Expected consecutively numbered ", prefix, " columns.")
  if (length(hits)) expected else character()
}
