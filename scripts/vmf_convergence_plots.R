# Figures I.1 and I.2: densities and QQ plots of the suprema simulated by
# vmf_convergence.R.
#
#   Rscript scripts/vmf_convergence_plots.R INPUT_DIR OUTPUT_DIR

library(ggplot2)

args <- commandArgs(TRUE)
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)

# The curves are those of n = 50, 100, 500 and the limit. Their bandwidths,
# chosen by biased cross-validation, are multiplied by `adjust`.
adjust <- list(simple = c(5, 1, 0.85, 1), composite = c(4.5, 1, 1, 1))
labels <- list(
  simple = expression(n == 50, n == 100, n == 500,
                      "‖" * "𝔾"[0] * "‖"[infinity]),
  composite = expression(n == 50, n == 100, n == 500,
                         "‖" * widetilde("𝔾")[0] * "‖"[infinity])
)
colors <- c(scales::hue_pal()(3), "#000000")

# Text and legend for a plot of a given width, as all the plots are printed with
# the same width in the paper
theme_paper <- function(width, legend_corner) {
  s <- width / 12
  theme_minimal() + theme(
    axis.text = element_text(size = 34.2 * s),
    axis.title = element_text(size = 34.2 * s),
    legend.position = "inside",
    legend.position.inside = legend_corner,
    legend.justification = round(legend_corner),
    legend.text = element_text(size = 38 * s, family = "STIX Two Math",
                               margin = margin(t = 4 * s, b = 4 * s)),
    legend.title = element_text(size = 38 * s, margin = margin(b = 8 * s)),
    legend.key.height = unit(0.6 * s, "in")
  )
}

files <- list.files(args[1], "\\.rds$")
stopifnot(length(files) > 0)
for (file in files) {
  result <- readRDS(file.path(args[1], file))
  suprema <- c(result$empirical_data, list(result$limit_values_vec))
  null <- if (startsWith(file, "simple")) "simple" else "composite"
  # Only the plots of the first concentration have a legend
  guide <- function(...) {
    if (!grepl("kappa0.5", file)) return("none")
    guide_legend(override.aes = list(...))
  }

  # Densities
  p <- ggplot() +
    lapply(1:4, function(i) geom_density(
      aes(x, color = process, linetype = process),
      data.frame(x = suprema[[i]], process = factor(i, 1:4)),
      bw = "bcv", adjust = adjust[[null]][i], linewidth = 1, trim = TRUE,
      show.legend = TRUE, key_glyph = draw_key_path
    )) +
    scale_color_manual(values = colors, labels = labels[[null]], drop = FALSE) +
    scale_linetype_manual(values = c("solid", "solid", "solid", "dashed")) +
    labs(x = "Supremum of the process", y = "Density", color = "Process") +
    theme_paper(12, c(0.98, 0.98)) +
    theme(legend.key.width = unit(0.85, "in")) +
    guides(linetype = "none",
           color = guide(linetype = c("solid", "solid", "solid", "21"),
                         linewidth = c(2.5, 2.5, 2.5, 2)))
  name <- sub("\\.rds$", ".png", file)
  ggsave(file.path(args[2], name), p, width = 12, height = 8, dpi = 300)

  # Quantiles of the empirical suprema against those of the limit
  quantiles <- lapply(suprema, function(x) {
    quantile(x, ppoints(length(x)), type = 8)
  })
  qq <- data.frame(n = factor(rep(result$n_values, lengths(quantiles[1:3]))),
                   limit = rep(quantiles[[4]], 3),
                   empirical = unlist(quantiles[1:3]))
  p <- ggplot(qq, aes(limit, empirical, color = n)) +
    geom_point(alpha = 0.7, size = 1.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    scale_color_manual(values = colors) +
    labs(x = "Limit quantiles", y = "Empirical quantiles",
         color = expression(n)) +
    theme_paper(8, c(0.02, 0.98)) +
    theme(legend.title = element_text(family = "STIX Two Math")) +
    guides(color = guide(size = 3))
  ggsave(file.path(args[2], paste0("qq_", name)), p, width = 8, height = 6,
         dpi = 300)
}
