# Usage: R -f paper/reproduction_environment/comets_aic_bic.R --args <run_dir> <out.csv>
# Collects theta_hat, statistics and p-values of a comets rerun (steps 7-8 of
# paper/run_real_data.sh) and adds AIC/BIC from the package log-densities.
args <- commandArgs(trailingOnly = TRUE)
run <- args[[1L]]
library(gofmetric)
source("real_data/comets/utils_comets_data.R", local = TRUE)
comets <- load_comets_real_data(finite_normals = "both")
g <- function(f) getFromNamespace(f, "gofmetric")

loglik <- function(model, x, th) {
  z <- pmin(pmax(drop(x %*% th$mu), -1), 1)
  switch(model,
    C2 = sum(g("cardioid_log_density")(x, th$mu, th$rho, th$k)),
    SC = sum(g("small_circle_log_axial_density")(z, th$kappa, th$nu)) - nrow(x) * log(2 * pi),
    UB = sum(g("uniform_beta_mixture_log_density_y")((z + 1) / 2, th$weight_uniform, th$alpha, th$beta)) -
      nrow(x) * log(4 * pi))
}
n_par <- c(C2 = 3, SC = 4, UB = 5)
rows <- list()
for (model in c("C2", "SC", "UB")) for (period in c("long", "short")) {
  file <- if (model == "UB") {
    file.path(run, "comets/uniform_beta_joint", paste0(period, "_period_uniform_beta_mixture"), "gof_joint_ks_cvm.rds")
  } else file.path(run, "comets/joint", paste0(model, "_", period, ".rds"))
  r <- readRDS(file)
  th <- r$observed$theta_hat
  x <- comets[[period]]$normal
  ll <- loglik(model, x, th)
  par <- unlist(th[setdiff(names(th), c("k", "ambient_dim", "convergence", "coefficients"))])
  rows[[length(rows) + 1L]] <- data.frame(
    model = model, period = period, n = nrow(x), loglik = ll,
    AIC = -2 * ll + 2 * n_par[[model]], BIC = -2 * ll + log(nrow(x)) * n_par[[model]],
    ks = r$inference$ks$observed, ks_p = r$inference$ks$p_value,
    cvm = r$inference$cvm$observed, cvm_p = r$inference$cvm$p_value,
    theta = paste(sprintf("%s=%.15g", names(par), par), collapse = "; "))
}
out <- do.call(rbind, rows)
write.csv(out, args[[2L]], row.names = FALSE)
print(out[, 1:10], digits = 10)
