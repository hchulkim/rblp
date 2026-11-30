positive_integer <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 && x == floor(x)
}

#' Build balanced market and firm identifiers
#' @param T,J,F Positive counts of markets, products per market, and firms per
#'   market. Each firm has at least one product.
#' @return A data frame with zero-based market_ids and firm_ids.
#' @examples
#' build_id_data(2, 5, 3)
#' @export
build_id_data <- function(T, J, F) {
  if (!all(vapply(list(T, J, F), positive_integer, logical(1))) || J < F)
    stop("T, J and F must be positive integers with J >= F.")
  data.frame(market_ids = rep(seq_len(T) - 1L, each = J),
             firm_ids = rep(floor((seq_len(J) - 1) * F / J), T))
}

check_ids <- function(data, name) {
  x <- data[[name]]
  if (!is.data.frame(data) || !nrow(data) || is.null(x) ||
      !is.atomic(x) || !is.null(dim(x)) || anyNA(x))
    stop("Expected a nonempty data frame with complete ", name, ".")
  x
}

#' Build product ownership matrices
#' @param product_data Product data frame with market_ids and, for
#'   firm-specific ownership, firm_ids.
#' @param kappa_specification NULL for common ownership, "single", "monopoly",
#'   or a function of two scalar firm IDs returning the first firm's weight
#'   on the second firm's profit.
#' @return Numeric matrix in input row order. Columns index products in
#'   within-market order. Smaller markets have trailing NaN entries.
#' @examples
#' build_ownership(build_id_data(1, 3, 2))
#' @export
build_ownership <- function(product_data, kappa_specification = NULL) {
  markets <- check_ids(product_data, "market_ids")
  groups <- split(seq_along(markets), markets, drop = TRUE)
  k <- kappa_specification
  if (is.null(k) || is.function(k)) firms <- check_ids(product_data, "firm_ids")
  else if (!identical(k, "single") && !identical(k, "monopoly"))
    stop("Unknown ownership specification.")
  out <- matrix(NaN, length(markets), max(lengths(groups)))
  for (i in groups) {
    n <- length(i)
    block <- if (is.null(k)) outer(firms[i], firms[i], "==")
    else if (is.function(k)) outer(firms[i], firms[i], Vectorize(k))
    else if (k == "single") diag(n)
    else matrix(1, n, n)
    if (!is.numeric(block) && !is.logical(block)) stop("Expected numeric ownership.")
    out[i, seq_len(n)] <- block
  }
  out
}

#' Construct a product design matrix
#' @param formulation One-sided R model formula. Standard R contrasts, formula
#'   syntax and column ordering apply.
#' @param data Nonempty data frame. Missing or nonfinite design entries fail.
#' @return Numeric matrix with R model column names.
#' @examples
#' build_matrix(~ 0 + prices, data.frame(prices = c(1, 2)))
#' @export
build_matrix <- function(formulation, data) {
  if (!inherits(formulation, "formula") || length(formulation) != 2L ||
      !is.data.frame(data) || !nrow(data)) stop("Expected a one-sided formula and data frame.")
  frame <- stats::model.frame(formulation, data, na.action = stats::na.fail)
  x <- stats::model.matrix(formulation, frame)
  if (nrow(x) != nrow(data) || !all(is.finite(x))) stop("Invalid design matrix.")
  x
}

#' Sum characteristics of other products within each market
#' @inheritParams build_matrix
#' @inheritParams build_ownership
#' @return Numeric matrix with same-firm sums (excluding self) then rival sums.
#' @examples
#' build_blp_instruments(~ 1, build_id_data(1, 3, 2))
#' @export
build_blp_instruments <- function(formulation, product_data) {
  markets <- check_ids(product_data, "market_ids")
  firms <- check_ids(product_data, "firm_ids")
  x <- build_matrix(formulation, product_data)
  expand_sum <- function(id) {
    group <- match(id, unique(id))
    rowsum(x, group, reorder = FALSE)[group, , drop = FALSE]
  }
  own <- expand_sum(interaction(match(markets, unique(markets)), match(firms, unique(firms)), drop = TRUE))
  unname(cbind(own - x, expand_sum(markets) - own))
}
