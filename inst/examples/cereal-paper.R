# Run with Rscript cereal-paper.R OUTPUT_DIRECTORY inside the project shell.
render_cereal_paper <- function(output_dir) {
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  p <- rblp::pyblp()
  verbose <- p$options$verbose
  on.exit(p$options$verbose <- verbose)
  p$options$verbose <- FALSE
  d <- utils::read.csv(p$data$NEVO_PRODUCTS_LOCATION)
  logit <- p$Problem(p$Formulation("prices", absorb = "C(product_ids)"),
                     as.list(d))$solve()
  d$nesting_ids <- d$mushy
  d$demand_instruments20 <- ave(d$shares, d$market_ids, d$nesting_ids, FUN = length)
  nested <- p$Problem(p$Formulation("0 + prices"), as.list(d))$solve(rho = 0.7)
  stopifnot(isTRUE(as.logical(nested$converged)))

  # extract_diagonals respects the within-market column layout of PyBLP results.
  own_elasticities <- function(fit) {
    as.numeric(fit$extract_diagonals(fit$compute_elasticities()))
  }
  elasticities <- data.frame(market = d$market_ids, product = d$product_ids,
                             logit = own_elasticities(logit),
                             nested = own_elasticities(nested))
  utils::write.csv(elasticities, file.path(output_dir, "elasticities.csv"), row.names = FALSE)

  fmt <- function(x) sprintf("%.3f", x)
  se <- function(x) paste0("(", fmt(x), ")")
  column <- function(fit, is_nested) {
    c(fmt(fit$beta), se(fit$beta_se),
      if (is_nested) fmt(fit$rho) else " ",
      if (is_nested) se(fit$rho_se) else " ",
      if (is_nested) "No" else "Yes",
      format(nrow(d), big.mark = ","), length(unique(d$market_ids)))
  }
  tab <- data.frame(Term = c("Price", "", "Nesting parameter", "", "Product fixed effects",
                             "Product-market observations", "Markets"),
                    Logit = column(logit, FALSE), "Nested logit" = column(nested, TRUE),
                    check.names = FALSE)
  table_in <- function(format) {
    kableExtra::kbl(tab, format = format, align = "lrr", booktabs = TRUE,
                    caption = "Demand estimates for the Nevo cereal markets",
                    linesep = "", row.names = FALSE,
                    table.attr = if (format == "html") 'style="margin:auto;"' else "") |>
      kableExtra::footnote(general_title = "", general = c(
        "Two-step GMM. Robust standard errors in parentheses.",
        "Nests group cereals by texture. Source: Nevo fake cereal data."
      ))
  }
  writeLines(as.character(table_in("latex")), file.path(output_dir, "estimates.tex"))
  html <- kableExtra::kable_styling(table_in("html"), full_width = FALSE,
                                    bootstrap_options = "basic")
  writeLines(c('<!doctype html><html lang="en"><meta charset="utf-8">',
               '<title>Cereal demand estimates</title><style>',
               'body{margin:2rem;font:16px Georgia,serif;color:#18232a}',
               'table{border-collapse:collapse}caption{font-weight:bold;padding:.6em}',
               'th,td{padding:.25em .8em}thead,tfoot{border-block:1px solid}',
               '</style><body>', as.character(html), '</body></html>'),
             file.path(output_dir, "estimates.html"))

  # An empirical CDF gives each product-market observation equal weight.
  draw <- function() {
    par(mar = c(4.1, 4.4, 0.7, 0.8), mgp = c(2.7, .7, 0), las = 1,
        family = "DejaVu Sans", bty = "l")
    limits <- range(elasticities[c("logit", "nested")])
    plot(NA, xlim = limits, ylim = c(0, 100), xaxs = "i", yaxs = "i",
         xlab = "Own-price elasticity", ylab = "Cumulative observations (%)")
    abline(h = seq(0, 100, 20), col = "grey90", lwd = 0.6)
    curve_for <- function(values, color, style) {
      values <- sort(values)
      lines(c(limits[1], values, limits[2]), c(0, 100 * seq_along(values) / length(values), 100),
            type = "s", col = color, lty = style, lwd = 2)
    }
    curve_for(elasticities$logit, "#1B576F", 1)
    curve_for(elasticities$nested, "#9B4526", 2)
    legend("topleft", c("Logit", "Nested logit"), lty = 1:2, lwd = 2,
           col = c("#1B576F", "#9B4526"), bty = "n")
  }
  save_plot <- function(device) {
    device()
    on.exit(grDevices::dev.off())
    draw()
  }
  save_plot(function() grDevices::cairo_pdf(file.path(output_dir, "elasticities.pdf"),
                                            width = 6.5, height = 3.8))
  save_plot(function() grDevices::png(file.path(output_dir, "elasticities.png"),
                                      width = 6.5, height = 3.8, units = "in", res = 300))
  invisible(list(logit = logit, nested = nested, elasticities = elasticities))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Supply an output directory.")
  render_cereal_paper(args[1])
}
