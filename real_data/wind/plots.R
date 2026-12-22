# Densities of the wind speed and direction in the two samples of the paper:
# HvMF fit and kernel estimate (Figure 3).
#
#   Rscript real_data/wind/plots.R OUTPUT_DIR

library(ggplot2)

output_dir <- commandArgs(TRUE)[1]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
pdf(NULL)  # Otherwise ggplotGrob() writes Rplots.pdf

# Density of the fitted HvMF in the coordinates (r, theta)
hvmf_density <- function(r, theta, fit) {
  x <- cbind(-cosh(r), sinh(r) * cos(theta), sinh(r) * sin(theta))
  fit$kappa / (2 * pi) * exp(fit$kappa * (1 + drop(x %*% fit$mu))) * sinh(r)
}

# Kernels of the observations (columns) at the points (r, theta) (rows): von
# Mises for the direction, and normal for the speed, reflected at zero
kernels <- function(r, theta, wind, h, kappa) {
  exp(kappa * (cos(outer(theta, wind$theta, "-")) - 1)) /
    (2 * pi * besselI(kappa, 0, expon.scaled = TRUE)) *
    (dnorm(outer(r, wind$r, "-"), sd = h) +
       dnorm(outer(r, wind$r, "+"), sd = h))
}

# Bandwidths by leave-one-out likelihood cross-validation
cv_bandwidths <- function(wind) {
  loss <- function(log_bandwidths) {
    K <- kernels(wind$r, wind$theta, wind, exp(log_bandwidths[1]),
                 exp(log_bandwidths[2]))
    diag(K) <- 0
    -sum(log(rowSums(K)))
  }
  # The search starts where that of the paper did, and has the same limits
  exp(optim(log(c(0.2, 0.645)), loss, method = "L-BFGS-B",
            lower = log(c(0.0226, 0.05)), upper = log(c(1.129, 100)))$par)
}

# Draw a density, the contours of its 25%, 50% and 75% highest-density regions
# and the observations
plot_density <- function(grid, wind, max_density, title_color) {
  o <- order(grid$density, decreasing = TRUE)
  grid$probability[o] <- cumsum(grid$density[o]) / sum(grid$density)
  ggplot(grid, aes(theta, r)) +
    geom_raster(aes(fill = density)) +
    geom_contour(aes(z = probability), breaks = c(0.25, 0.5, 0.75),
                 color = "#17324D", linewidth = 0.32, alpha = 0.9) +
    geom_point(data = wind, shape = 21, size = 1.05, stroke = 0.25,
               color = "#5A1A1A", fill = "#FFF7F2", alpha = 0.86) +
    scale_fill_gradientn(
      colors = colorRampPalette(c("#FFFFFF", "#E8F3F8", "#B9DDE7", "#72B7C5",
                                  "#2A788E", "#234B70"))(256),
      limits = c(0, max_density), name = "Density"
    ) +
    scale_x_continuous(breaks = pi * 0:4 / 2,
                       labels = expression(0, pi / 2, pi, 3 * pi / 2, 2 * pi)) +
    coord_cartesian(c(0, 2 * pi), c(0, 2.5), expand = FALSE) +
    labs(x = expression(theta), y = expression(s / bar(s))) +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), aspect.ratio = 1,
          axis.title = element_text(size = 11, color = title_color),
          plot.margin = margin(4, 4, 4, 4))
}

for (months in c("nov_dec_jan", "may_jun_jul")) {
  wind <- read.csv(sprintf("paper/artifacts/wind/%s_77m_start4.csv", months))
  fit <- gofmetric:::hvmf_mle_hq(as.matrix(wind[c("x0", "x1", "x2")]))
  if (months == "nov_dec_jan") {
    bandwidths <- c(0.3, 1.5)  # Chosen by hand
  } else {
    bandwidths <- cv_bandwidths(wind)
  }

  grid <- expand.grid(theta = seq(0, 2 * pi, length.out = 241),
                      r = seq(0, 2.5, length.out = 181))
  parametric <- hvmf_density(grid$r, grid$theta, fit)
  nonparametric <- rowMeans(kernels(grid$r, grid$theta, wind, bandwidths[1],
                                    bandwidths[2]))
  max_density <- max(parametric, nonparametric)
  # The paper shows the axis titles once
  title_color <- if (months == "nov_dec_jan") "black" else "transparent"

  files <- sprintf("risoe_%s_77m_start4_%s_r_density.pdf", months,
                   c("parametric", "nonparametric"))
  p <- plot_density(cbind(grid, density = parametric), wind, max_density,
                    title_color)
  ggsave(file.path(output_dir, files[1]), p + theme(legend.position = "none"),
         width = 3.25, height = 3.15)

  # The second plot has the legend of both, outside its 3.25 inches
  p <- plot_density(cbind(grid, density = nonparametric), wind, max_density,
                    title_color)
  legend <- ggplotGrob(p)
  legend <- legend$grobs[[which(legend$layout$name == "guide-box-right")]]
  p <- gridExtra::arrangeGrob(p + theme(legend.position = "none"), legend,
                              nrow = 1, widths = unit(c(3.25, 1.2), "in"))
  ggsave(file.path(output_dir, files[2]), p, width = 4.45, height = 3.15)
}
