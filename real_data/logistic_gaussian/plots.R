# Compositional datasets with three parts and the contours of their logistic
# Gaussian fits with probabilities 25%, 50% and 75% (Figure 4).
#
#   Rscript real_data/logistic_gaussian/plots.R OUTPUT_DIR

library(ggplot2)
source("real_data/logistic_gaussian/data.R")
source("scripts/scenarios.R")  # For ilr_inverse()

output_dir <- commandArgs(TRUE)[1]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Coordinates of compositions with three parts in the triangle
ternary <- function(x) {
  data.frame(x = x[, 2] + x[, 3] / 2, y = sqrt(3) / 2 * x[, 3])
}
vertices <- ternary(diag(3))

for (dataset in c("ArcticLake", "Sediments", "PogoJump",
                  "WhiteCells_microscopic", "Yatquat_panel")) {
  x <- composition(dataset)

  # The contours are ellipses in the ilr coordinates
  z <- gofmetric:::logistic_gaussian_ilr_matrix(x)
  angle <- seq(0, 2 * pi, length.out = 401)
  circle <- cbind(cos(angle), sin(angle)) %*% chol(cov(z))
  contours <- do.call(rbind, lapply(c(0.25, 0.5, 0.75), function(p) {
    ellipse <- sweep(sqrt(qchisq(p, 2)) * circle, 2, colMeans(z), "+")
    data.frame(ternary(ilr_inverse(ellipse)),
               probability = paste0(100 * p, "%"))
  }))

  p <- ggplot(mapping = aes(x, y)) +
    geom_path(data = vertices[c(1, 2, 3, 1), ], color = "grey20",
              linewidth = 0.7, lineend = "round") +
    geom_path(aes(color = probability), contours, linewidth = 1.1,
              lineend = "round") +
    geom_point(data = ternary(x), color = "#2b2b2b", size = 2.6, alpha = 0.88) +
    annotate("text", x = c(-0.028, 1.028, 0.5),
             y = c(-0.026, -0.026, sqrt(3) / 2 + 0.028), label = colnames(x),
             hjust = c(1, 0, 0.5), vjust = c(1, 1, 0), color = "grey20",
             size = 9.6) +
    scale_color_manual(values = c("#d95f02", "#1b9e77", "#7570b3")) +
    coord_equal(xlim = c(-0.05, 1.05), ylim = c(-0.045, sqrt(3) / 2 + 0.05),
                expand = FALSE, clip = "off") +
    guides(color = guide_legend(title = NULL,
                                override.aes = list(linewidth = 2.6))) +
    theme_void(base_size = 12) +
    theme(legend.position = if (dataset == "ArcticLake") "inside" else "none",
          legend.position.inside = c(0.8, 0.98),
          legend.justification = c(0, 1),
          legend.text = element_text(size = 30, color = "black"),
          legend.key.width = unit(2, "lines"),
          legend.key.height = unit(2.3, "lines"),
          legend.margin = margin(2, 2, 2, 2),
          plot.margin = margin(24, 40, 28, 28))
  file <- paste0(tolower(dataset), "_simplex_logistic_gaussian_contours.pdf")
  ggsave(file.path(output_dir, file), p, width = 7.2, height = 5.1,
         bg = "white")
}
