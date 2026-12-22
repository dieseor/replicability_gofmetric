# Goodness-of-fit of the time-space model for the sunspots of solar cycle 23
# (Table 4).
#
#   Rscript real_data/sunspots/gof.R OUTPUT_DIR

library(gofmetric)

output_dir <- commandArgs(TRUE)[1]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
cores <- as.integer(Sys.getenv("CORES", 8))

# Positions of the sunspots, in chronological order
data("sunspots_births", package = "rotasym")
sunspots <- subset(sunspots_births, cycle == 23)
day <- as.numeric(as.Date(sunspots$date))
o <- order(day, as.character(sunspots$NOAA))
day <- day[o]
x <- with(sunspots[o, ], cbind(x1 = cos(phi) * cos(theta),
                               x2 = cos(phi) * sin(theta), x3 = sin(phi)))

# To avoid ties, each sunspot is assigned a random time of its day. The times
# are scaled to (0, 1).
set.seed(20260712)
s <- (day - min(day) + runif(length(day))) / (max(day) - min(day) + 1)

fit <- gof_test(list(x = x, s = s), "spherical_time_mixture", n_cores = cores,
                seed = 20260714,
                control = list(derivative_mc_size = 10000,
                               derivative_mc_seed = 20260713))
stopifnot(!fit$bootstrap$fallback)
beta <- fit$observed$theta_hat$beta
gamma <- fit$observed$theta_hat$gamma
results <- data.frame(
  w = beta$w, alpha1 = beta$alpha1, beta1 = beta$beta1, alpha2 = beta$alpha2,
  beta2 = beta$beta2, a_N = gamma$a, b_N = gamma$b, c = gamma$kappa,
  ks_pvalue = fit$inference$ks$p_value, cvm_pvalue = fit$inference$cvm$p_value
)
print(results, digits = 4)

# The figures are drawn from the estimates and the data
name <- file.path(output_dir, "cycle23_joint_time_space_%s.csv")
write.csv(results, sprintf(name, "mle"), row.names = FALSE)
write.csv(data.frame(x, s), sprintf(name, "retained_data"), row.names = FALSE)
