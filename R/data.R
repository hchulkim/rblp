#' Read a bundled PyBLP example
#' @param name One of "nevo_products", "nevo_agents", "blp_products", or "nevo_products_full" (all 94 cereal markets).
#' @return A data frame of complete markets in upstream row order. The cereal
#'   subsets cover the first four markets and the automobile example the first
#'   market. See the package README for provenance.
#' @examples
#' head(example_data("nevo_products")[c("market_ids", "prices", "shares")])
#' @export
example_data <- function(name) {
  if (!(is.character(name) && length(name) == 1L &&
        name %in% c("nevo_products", "nevo_agents", "blp_products", "nevo_products_full")))
    stop("Unknown example data name.")
  ext <- if (name == "nevo_products_full") ".csv.gz" else ".csv"
  utils::read.csv(system.file("extdata", paste0(name, ext), package = "rblp",
                              mustWork = TRUE), stringsAsFactors = FALSE)
}

#' Access the PyBLP 1.3.0 Python API from R
#' @param convert Let reticulate convert Python results to R where possible.
#' @return The Python module. Constructors and methods are accessible with
#'   the dollar operator. Pass product data as a named list of columns,
#'   Python integers as R integers and multidimensional arrays as matrices.
#'   Python methods retain upstream indexing and formula syntax.
#' @examples
#' \dontrun{
#' p <- pyblp()
#' problem <- p$Problem(p$Formulation("1 + prices + sugar + mushy"),
#'                      as.list(example_data("nevo_products")))
#' problem$solve(method = "1s")$beta
#' }
#' @export
pyblp <- function(convert = TRUE) {
  if (!requireNamespace("reticulate", quietly = TRUE))
    stop("Install reticulate to use the Python interface.")
  p <- reticulate::import("pyblp", convert = convert)
  version <- reticulate::py_to_r(reticulate::py_get_attr(p, "__version__"))
  if (!identical(version, "1.3.0")) stop("The Python interface requires PyBLP 1.3.0.")
  p
}
