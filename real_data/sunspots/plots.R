# Sunspots in five time windows of solar cycle 23, with the 25%, 50% and 75%
# highest-density regions of the fitted model (Figure 2).
#
#   Rscript real_data/sunspots/plots.R INPUT_DIR OUTPUT_DIR
#
# INPUT_DIR has the two files written by gof.R. Those of the paper are in
# paper/artifacts/sunspots.

args <- commandArgs(TRUE)
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
name <- file.path(args[1], "cycle23_joint_time_space_%s.csv")
sunspots <- read.csv(sprintf(name, "retained_data"))
sunspots <- sunspots[order(sunspots$s), ]
fit <- read.csv(sprintf(name, "mle"))
gamma <- list(a = fit$a_N, b = fit$b_N, kappa = fit$c)
n <- nrow(sunspots)

# The sphere is seen from longitude 35 and latitude 18 degrees. The columns of
# `camera` point to the right, upwards and to the viewer.
lon <- 35 * pi / 180
lat <- 18 * pi / 180
camera <- cbind(c(-sin(lon), cos(lon), 0),
                c(-sin(lat) * cos(lon), -sin(lat) * sin(lon), cos(lat)),
                c(cos(lat) * cos(lon), cos(lat) * sin(lon), sin(lat)))

# Position in the plot of the points in one side of the sphere, and NA for those
# in the other
project <- function(x, front) {
  p <- x %*% camera
  p[(p[, 3] >= 0) != front, ] <- NA
  p[, 1:2]
}

# Parallels every 30 degrees and meridians every 60
sphere <- function(lon, lat) {
  cbind(cos(lat) * cos(lon), cos(lat) * sin(lon), sin(lat))
}
degrees <- function(x) x * pi / 180
grid_lines <- c(
  lapply(seq(-60, 60, by = 30), function(b) {
    sphere(degrees(-180:180), degrees(b))
  }),
  lapply(seq(-180, 120, by = 60), function(l) {
    sphere(degrees(l), degrees(-90:90))
  })
)

# The regions are drawn as an image. These are the coordinates of its pixels,
# with their distance to the plane through the center.
right <- matrix(seq(-1, 1, length.out = 701), 701, 701, byrow = TRUE)
up <- matrix(seq(1, -1, length.out = 701), 701, 701)
depth <- sqrt(pmax(0, 1 - right^2 - up^2))
colors <- c("#E2E6BD", "#EEAB65", "#8E063B")

for (i in 1:5) {
  # A fifth of the sunspots, and the density at their median time. It depends on
  # the position only through its height z.
  window <- sunspots[(floor((i - 1) / 5 * n) + 1):floor(i / 5 * n), ]
  x <- as.matrix(window[c("x1", "x2", "x3")])
  time <- sunspots$s[ceiling((2 * i - 1) / 10 * n)]
  density <- function(z) {
    exp(gofmetric:::spherical_time_spatial_log_density(cbind(0, 0, c(z)), time,
                                                       gamma))
  }

  # Densities at the boundaries of the regions. On the sphere, z is uniform.
  z <- (2 * 1:200001 - 1) / 200001 - 1
  d <- sort(density(z), decreasing = TRUE)
  levels <- d[sapply(c(0.75, 0.5, 0.25), function(p) {
    which(cumsum(d) >= p * sum(d))[1]
  })]

  file <- sprintf("cycle23_joint_spatial_window_%02d_hdr_bands.pdf", i)
  pdf(file.path(args[2], file), width = 3.2, height = 3.2, bg = "transparent")
  par(mar = c(0, 0, 0, 0), xpd = NA)
  plot.new()
  plot.window(c(-1.08, 1.08), c(-1.08, 1.08), asp = 1, xaxs = "i", yaxs = "i")
  for (front in c(FALSE, TRUE)) {
    side <- if (front) 1 else -1
    z <- cos(lat) * up + side * sin(lat) * depth
    region <- findInterval(density(z), levels)
    region[right^2 + up^2 > 1] <- 0
    pixels <- c(NA, adjustcolor(colors, if (front) 1 else 0.35))[region + 1]
    rasterImage(matrix(pixels, 701), -1, -1, 1, 1, interpolate = FALSE)
  }
  symbols(0, 0, circles = 1, inches = FALSE, add = TRUE, fg = "#111111",
          lwd = 1.05)
  for (line in grid_lines) {
    lines(project(line, FALSE), col = adjustcolor("#555555", 0.117), lwd = 0.45)
    lines(project(line, TRUE), col = adjustcolor("#555555", 0.25), lwd = 0.45)
  }
  points(project(x, FALSE), pch = 16, cex = 0.3375,
         col = adjustcolor("#111111", 0.18))
  points(project(x, TRUE), pch = 16, cex = 0.3375)
  dev.off()
}
