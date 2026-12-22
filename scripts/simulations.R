# Rejection rates of the KS and CM tests in the simulation scenarios.
#
#   Rscript scripts/simulations.R          # Table 3
#   Rscript scripts/simulations.R table2   # Table 2, with both bootstraps
#   Rscript scripts/simulations.R S5 S6    # only some scenarios of a table
#
# The p-values are saved in output/simulations every 100 replications, and
# those already saved are not run again. CORES replications run at once (8 by
# default). The results do not depend on it, as each replication has its own
# seeds. M sets the number of replications (1000 by default).

source("scripts/scenarios.R")

M <- as.integer(Sys.getenv("M", 1000))
cores <- as.integer(Sys.getenv("CORES", 8))
args <- commandArgs(TRUE)
stopifnot(args %in% c("table2", paste0("S", 1:8)))
table <- if ("table2" %in% args) "table2" else "table3"
scenarios <- setdiff(args, "table2")

# Designs of the table. The seed of a design gives those of its replications.
designs <- read.csv("scripts/seeds.csv")
if (length(scenarios)) designs <- subset(designs, scenario %in% scenarios)
if (table == "table2") {
  designs <- merge(subset(designs, n == 100 & beta == 0),
                   data.frame(bootstrap = c("fast", "reestimated")))
} else {
  designs$bootstrap <- "fast"
}

dir.create("output/simulations", recursive = TRUE, showWarnings = FALSE)
cluster <- parallel::makeCluster(cores)
invisible(parallel::clusterCall(cluster, source, "scripts/scenarios.R"))
for (i in seq_len(nrow(designs))) {
  design <- designs[i, ]
  file <- with(design, sprintf("output/simulations/%s_d%d_n%d_beta%g_%s.csv",
                               scenario, d, n, beta, bootstrap))
  runs <- if (file.exists(file)) read.csv(file)
  missing <- setdiff(seq_len(M), runs$rep)
  for (reps in split(missing, ceiling(seq_along(missing) / 100))) {
    new <- parallel::parLapply(cluster, reps, run_replication, design)
    runs <- rbind(runs, do.call(rbind, new))
    write.csv(runs, paste0(file, ".tmp"), row.names = FALSE)
    file.rename(paste0(file, ".tmp"), file)
  }
  # Rejection rates (%) at the 5% level and median seconds per replication
  runs <- subset(runs, rep <= M)
  designs[i, c("ks", "cvm")] <- 100 * colMeans(runs[c("ks", "cvm")] <= 0.05)
  designs[i, "seconds"] <- median(runs$seconds)
  print(designs[i, ], row.names = FALSE)
}
parallel::stopCluster(cluster)

# Table 2 has the differences between the rates of both bootstraps, their times
# and the ratios of the times
if (table == "table2") {
  fast <- subset(designs, bootstrap == "fast")
  slow <- subset(designs, bootstrap == "reestimated")
  designs <- data.frame(fast[c("scenario", "d")], ks = slow$ks - fast$ks,
                        cvm = slow$cvm - fast$cvm,
                        seconds_reestimated = slow$seconds,
                        seconds_fast = fast$seconds,
                        ratio = slow$seconds / fast$seconds)
}
write.csv(designs, sprintf("output/simulations/%s.csv", table),
          row.names = FALSE)
