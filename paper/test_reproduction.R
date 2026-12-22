# Check the archived files and repeat, in about a minute, some results of the
# paper: a replication of each design of Table 2, and Tables 6 and 7.
#
#   Rscript paper/test_reproduction.R

source("scripts/scenarios.R")

check <- function(name, new, archived) {
  equal <- all.equal(new, archived, check.attributes = FALSE, use.names = FALSE)
  if (!isTRUE(equal)) stop(name, " differs from the archived results.")
  cat(name, ": equal to the archived results\n", sep = "")
}

# The archived files have not changed
manifest <- read.delim("paper/artifacts/manifest.tsv")
sha256 <- sapply(manifest$artifact, digest::digest, algo = "sha256",
                 file = TRUE)
check("manifest.tsv", sha256, manifest$sha256)

# First replication of the designs of Table 2, with the fast bootstrap
designs <- subset(read.csv("scripts/seeds.csv"), n == 100 & beta == 0)
designs$bootstrap <- "fast"
batches <- "paper/artifacts/bootstrap_comparison/fast_batches"
for (i in seq_len(nrow(designs))) {
  name <- paste0(designs$scenario[i], "_d", designs$d[i])
  new <- run_replication(1, designs[i, ])
  archived <- read.csv(Sys.glob(sprintf("%s/%s_rep0001_*.csv", batches, name)))
  check(name, new[c("ks", "cvm")], archived[1, c("ks_pvalue", "cvm_pvalue")])
}

# Table 6
output_dir <- tempfile()
system2("Rscript", c("real_data/wind/gof.R", output_dir))
new <- read.csv(file.path(output_dir, "wind_gof.csv"))
archived <- read.csv("paper/artifacts/tables/wind_gof.csv")[2:1, ]
check("Table 6", new[c("n", "kappa", "ks_pvalue", "cvm_pvalue")],
      archived[c("n_valid", "kappa_hat", "p_value_KS", "p_value_CvM")])

# Table 7
system2("Rscript", c("real_data/logistic_gaussian/gof.R", output_dir))
new <- read.csv(file.path(output_dir, "compositions_gof.csv"))
archived <- read.csv("paper/artifacts/tables/compositions_ks_cvm.csv")
bhep <- read.csv("paper/artifacts/tables/hz_pvalues.csv")
check("Table 7", new[c("ks_pvalue", "cvm_pvalue", "bhep_pvalue")],
      cbind(archived[c("ks_pvalue", "cvm_pvalue")], bhep$p_value))
