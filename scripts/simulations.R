# Rejection rates of the KS and CM tests in the simulation scenarios.
#
#   Rscript scripts/simulations.R          # Tables 1 and 3
#   Rscript scripts/simulations.R S5 S6    # only some scenarios
#   Rscript scripts/simulations.R table2   # Table 2, with both bootstraps
#
# The p-values of each design are saved in simulation_results/, and the finished
# designs are not run again. CORES replications run at once (8 by default). The
# results do not depend on it, as each replication has its own seeds. M sets the
# number of replications (1000 by default).

library(gofmetric)
source("scripts/scenarios.R")

M <- as.integer(Sys.getenv("M", 1000))
cores <- as.integer(Sys.getenv("CORES", 8))

# p-values and seconds of a replication of a design
run_replication <- function(rep, design) {
  start <- proc.time()[["elapsed"]]
  # Seeds of the data, the bootstrap and the Monte Carlo derivative
  seeds <- (design$seed + 1009 * rep + 10000019 * 0:2) %% 2147483647 + 1
  set.seed(seeds[1])
  args <- c(
    list(data = r_scenario(design$scenario, design$n, design$d, design$beta),
         bootstrap = design$bootstrap, seed = seeds[2]),
    null_hypothesis(design$scenario, design$d)
  )
  if (design$bootstrap == "fast" && design$scenario %in% paste0("S", 1:4)) {
    args$control <- list(derivative_mc_size = 10000,
                         derivative_mc_seed = seeds[3])
  }
  fit <- do.call(gof_test, args)
  if (fit$bootstrap$fallback) stop("The fast bootstrap could not be applied.")
  data.frame(rep = rep, ks = fit$inference$ks$p_value,
             cvm = fit$inference$cvm$p_value,
             seconds = proc.time()[["elapsed"]] - start)
}

# Designs of the tables. The seed of a design gives those of its replications.
designs <- read.csv("scripts/seeds.csv")
selected <- commandArgs(TRUE)
if (identical(selected, "table2")) {
  designs <- merge(subset(designs, n == 100 & beta == 0),
                   data.frame(bootstrap = c("fast", "reestimated")))
} else {
  if (length(selected)) designs <- subset(designs, scenario %in% selected)
  designs$bootstrap <- "fast"
}

dir.create("simulation_results", showWarnings = FALSE)
for (i in seq_len(nrow(designs))) {
  design <- designs[i, ]
  file <- with(design, sprintf("simulation_results/%s_d%d_n%d_beta%g_%s.csv",
                               scenario, d, n, beta, bootstrap))
  runs <- if (file.exists(file)) read.csv(file)
  missing <- setdiff(seq_len(M), runs$rep)
  if (length(missing)) {
    new <- parallel::mclapply(missing, run_replication, design,
                              mc.cores = cores)
    failed <- !sapply(new, is.data.frame)
    if (any(failed)) stop("A replication failed: ", new[failed][[1]])
    runs <- rbind(runs, do.call(rbind, new))
    write.csv(runs, paste0(file, ".tmp"), row.names = FALSE)
    file.rename(paste0(file, ".tmp"), file)
  }
  # Rejection rates (%) at the 5% level and mean seconds per replication
  designs[i, c("ks", "cvm")] <- 100 * colMeans(runs[c("ks", "cvm")] <= 0.05)
  designs[i, "seconds"] <- mean(runs$seconds)
  print(designs[i, ], row.names = FALSE)
}
write.csv(designs, "simulation_results/summary.csv", row.names = FALSE)
