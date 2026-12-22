# Tests of logistic normality for the compositional datasets (Table 7): KS, CM
# and the BHEP test of normality of the ilr coordinates.
#
#   Rscript real_data/logistic_gaussian/gof.R OUTPUT_DIR

library(gofmetric)
source("real_data/logistic_gaussian/data.R")

output_dir <- commandArgs(TRUE)[1]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
cores <- as.integer(Sys.getenv("CORES", 8))
M <- 10000  # Samples for the null distribution of BHEP
base_seed <- 20260803

results <- NULL
for (i in seq_len(nrow(datasets))) {
  id <- datasets$id[i]
  x <- composition(datasets$dataset[i])
  fit <- gof_test(x, "logistic_gaussian", n_cores = cores,
                  seed = base_seed + 100 * (id - 1),
                  control = list(derivative_mc_size = 10000,
                                 derivative_mc_seed = base_seed + 50000 + id))
  stopifnot(!fit$bootstrap$fallback)

  # BHEP with the bandwidth of Henze and Zirkler (HZ)
  z <- gofmetric:::logistic_gaussian_ilr_matrix(x)
  null <- unlist(parallel::mclapply(1:M, function(r) {
    set.seed(base_seed + 1e6 * id + r)
    mnt::HZ(matrix(rnorm(length(z)), nrow(z)))
  }, mc.cores = cores))
  results <- rbind(results, data.frame(
    dataset = datasets$dataset[i], n = nrow(z), d = ncol(z),
    ks_pvalue = fit$inference$ks$p_value,
    cvm_pvalue = fit$inference$cvm$p_value,
    bhep_pvalue = (1 + sum(null >= mnt::HZ(z))) / (M + 1)
  ))
}
print(results)
write.csv(results, file.path(output_dir, "compositions_gof.csv"),
          row.names = FALSE)
