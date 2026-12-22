# Figure 1: a realization of the limit process G_0 for the vMF((1, 0), 2) on the
# circle, along 16 directions.
#
#   Rscript scripts/figure1.R OUTPUT_DIR

library(ggplot2)

output_dir <- commandArgs(TRUE)[1]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
name <- "limit_gaussian_s1_exact_kappa2_angles16_t200_rainbow"

# The process is drawn at balls centered at 16 points of the circle, given by
# their angles, with 200 radii
angles <- 2 * pi * (0:15) / 16
radii <- seq(0.05, 1.95, length.out = 200)
labels <- c("0", "π/8", "π/4", "3π/8", "π/2", "5π/8", "3π/4", "7π/8", "π",
            "9π/8", "5π/4", "11π/8", "3π/2", "13π/8", "7π/4", "15π/8")
colors <- rainbow(16, end = 5 / 6)

# A ball of chordal radius t is an arc of half-width 2 asin(t / 2)
balls <- expand.grid(angle = angles, radius = radii)
start <- balls$angle - 2 * asin(balls$radius / 2)
end <- balls$angle + 2 * asin(balls$radius / 2)

# Distribution function of the angle, extended to the real line
cdf <- gofmetric:::build_vmf_s1_cdf(mu = c(1, 0), kappa = 2)
H <- function(x) {
  approx(cdf$phi, cdf$cdf, x %% (2 * pi))$y + floor(x / (2 * pi))
}

# Covariance of the process at each pair of balls. Two arcs may also meet after
# a turn around the circle.
joint <- 0
for (turn in 2 * pi * (-1:1)) {
  joint <- joint + pmax(0, H(outer(end, end + turn, pmin)) -
                          H(outer(start, start + turn, pmax)))
}
covariance <- joint - tcrossprod(H(end) - H(start))

# The process is zero at the radii 0 and 2, and is interpolated between the rest
set.seed(3)
G <- matrix(rnorm(nrow(balls)) %*% chol(covariance), nrow = 16)
t <- seq(0, 2, length.out = 200)
curves <- do.call(rbind, lapply(1:16, function(i) {
  data.frame(angle = angles[i], label = labels[i], t = t,
             g = approx(c(0, radii, 2), c(0, G[i, ], 0), t)$y)
}))
curves$label <- factor(curves$label, levels = labels)

# The process as a function of the radius
p <- ggplot(curves, aes(t, g, color = label)) +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.4) +
  geom_line(linewidth = 0.45) +
  scale_color_manual(values = colors, name = "Radians") +
  labs(x = "t", y = expression(G[0](omega, t))) +
  theme_minimal() +
  theme(plot.background = element_rect(fill = "transparent", color = NA),
        panel.background = element_rect(fill = "transparent", color = NA),
        legend.background = element_rect(fill = "transparent", color = NA))
ggsave(file.path(output_dir, paste0(name, "_right.png")), p, width = 7,
       height = 5, dpi = 300, bg = "transparent")

# The same curves leaving the circle along their directions. The circle has
# radius 0.48, to give them more space.
centers <- data.frame(label = factor(labels, levels = labels),
                      x = cos(angles), y = sin(angles))
circle <- seq(0, 2 * pi, length.out = 600)
curves$radius <- 0.48 + 0.87 * curves$t / 2
curves$shift <- 0.1 * curves$g / max(abs(curves$g))
p <- ggplot() +
  annotate("path", x = 0.48 * cos(circle), y = 0.48 * sin(circle),
           color = "grey30", linewidth = 0.9) +
  geom_segment(aes(0, 0, xend = 1.35 * x, yend = 1.35 * y, color = label),
               centers, linewidth = 0.3, linetype = "dashed") +
  geom_path(aes(radius * cos(angle) - shift * sin(angle),
                radius * sin(angle) + shift * cos(angle), color = label),
            curves, linewidth = 0.8) +
  geom_point(aes(0.48 * x, 0.48 * y, color = label), centers, size = 2) +
  scale_color_manual(values = colors, guide = "none") +
  coord_equal() +
  theme_void()
ggsave(file.path(output_dir, paste0(name, "_left.png")), p, width = 6,
       height = 6, dpi = 300)
