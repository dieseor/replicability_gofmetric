# Goodness-of-fit of the time-space model for the sunspots of solar cycle 23
# (Table 4).
#
#   Rscript real_data/sunspots/gof.R OUTPUT_DIR

library(gofmetric)

output_dir <- commandArgs(TRUE)[1]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
cores <- as.integer(Sys.getenv("CORES", 8))

# Sunspot groups observed from 1996-08-06 to 2008-11-27, in chronological order.
# Times are in seconds.
start <- as.numeric(as.POSIXct("1996-08-06", tz = "UTC"))
end <- as.numeric(as.POSIXct("2008-11-28", tz = "UTC"))
sunspots <- read.csv("real_data/sunspots/output/sunspots_cycle23_s2_all.csv")
sunspots$day <- as.numeric(as.POSIXct(as.Date(sunspots$date)))
sunspots <- subset(sunspots, day >= start & day < end)
sunspots <- sunspots[order(sunspots$day, sunspots$NOAA), ]

# The dates have a resolution of one day. Ties are broken by moving each
# observation at random, at most half a day, and time is scaled to (0, 1).
set.seed(20260712)
time <- sunspots$day + 86400 * runif(nrow(sunspots), -0.5, 0.5)
sunspots$s <- (time - (start - 43200)) / (end - start)

fit <- gof_test(
  list(x = as.matrix(sunspots[c("x1", "x2", "x3")]), s = sunspots$s),
  "spherical_time_mixture", n_cores = cores, seed = 20260714,
  control = list(derivative_mc_size = 10000, derivative_mc_seed = 20260713)
)
stopifnot(!fit$bootstrap$fallback)
print(fit)

# Estimates and p-values. The figures use these two files.
beta <- fit$observed$theta_hat$beta
gamma <- fit$observed$theta_hat$gamma
write.csv(data.frame(w = beta$w, alpha1 = beta$alpha1, beta1 = beta$beta1,
                     alpha2 = beta$alpha2, beta2 = beta$beta2,
                     a_N = gamma$a, b_N = gamma$b, c = gamma$kappa,
                     ks_pvalue = fit$inference$ks$p_value,
                     cvm_pvalue = fit$inference$cvm$p_value),
          file.path(output_dir, "cycle23_joint_time_space_mle.csv"),
          row.names = FALSE)
write.csv(sunspots,
          file.path(output_dir, "cycle23_joint_time_space_retained_data.csv"),
          row.names = FALSE)
