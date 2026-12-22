# Goodness-of-fit of the HvMF distribution for the wind speed and direction at
# Risø (Table 6).
#
#   Rscript real_data/wind/gof.R OUTPUT_DIR

library(gofmetric)

output_dir <- commandArgs(TRUE)[1]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
cores <- as.integer(Sys.getenv("CORES", 8))
seeds <- c(nov_dec_jan = 2026080404, may_jun_jul = 2026080320)

results <- NULL
for (months in names(seeds)) {
  wind <- read.csv(sprintf("paper/artifacts/wind/%s_77m_start4.csv", months))
  fit <- gof_test(wind[c("x0", "x1", "x2")], "hvmf", n_cores = cores,
                  seed = seeds[[months]])
  stopifnot(!fit$bootstrap$fallback)
  print(fit)
  theta <- fit$observed$theta_hat
  results <- rbind(results, data.frame(
    months = months, n = nrow(wind), mu1 = theta$mu[1], mu2 = theta$mu[2],
    mu3 = theta$mu[3], kappa = theta$kappa,
    ks_pvalue = fit$inference$ks$p_value, cvm_pvalue = fit$inference$cvm$p_value
  ))
}
print(results, digits = 3)
write.csv(results, file.path(output_dir, "wind_gof.csv"), row.names = FALSE)
