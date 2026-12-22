# Goodness-of-fit of the C2, small-circle (SC) and uniform-beta (UB) models for
# the orbits of long- and short-period comets (Table 5), and their estimates.
#
#   Rscript real_data/comets/gof.R OUTPUT_DIR

library(gofmetric)

output_dir <- commandArgs(TRUE)[1]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
cores <- as.integer(Sys.getenv("CORES", 8))

# Unit normal vectors of the elliptic orbits, without fragments of other comets
data("comets", package = "sphunif")
comets$normal <- with(comets, cbind(sin(i) * sin(om), -sin(i) * cos(om),
                                    cos(i)))
comets <- subset(comets, !frag & !class %in% c("HYP", "PAR") & !is.na(per_y))
samples <- list(long = comets$normal[comets$per_y >= 200, ],
                short = comets$normal[comets$per_y < 200, ])

# Null hypothesis of each model, and settings of the optimization of its
# likelihood. Only UB is re-estimated in every bootstrap replicate.
tests <- list(C2 = list(h0 = "cardioid", k = 2),
              SC = list(h0 = "small_circle"),
              UB = list(h0 = "uniform_beta_mixture", bootstrap = "reestimated"))
optim_control <- list(C2 = list(maxit = 1000),
                      SC = list(maxit = 300, reltol = 1e-9),
                      UB = list(maxit = 350, reltol = 1e-9))
seeds <- list(C2 = c(long = 20260531, short = 20260530),
              SC = c(long = 20260532, short = 20260532),
              UB = c(long = 20261712, short = 20261711))
n_parameters <- c(C2 = 3, SC = 4, UB = 5)
estimates <- c("mu1", "mu2", "mu3", "rho", "kappa", "nu", "weight_uniform",
               "alpha", "beta")

# Log-likelihood of a fitted model
log_likelihood <- function(model, x, theta) {
  z <- drop(x %*% theta$mu)
  sum(switch(model,
    C2 = gofmetric:::cardioid_log_density(x, theta$mu, theta$rho, k = 2),
    SC = gofmetric:::small_circle_log_axial_density(z, theta$kappa, theta$nu) -
      log(2 * pi),
    UB = gofmetric:::uniform_beta_mixture_log_density_y(
      (z + 1) / 2, theta$weight_uniform, theta$alpha, theta$beta
    ) - log(4 * pi)
  ))
}

results <- NULL
for (model in names(tests)) for (period in names(samples)) {
  x <- samples[[period]]
  seed <- seeds[[model]][[period]]
  control <- list(optim_control = list(observed = optim_control[[model]]))
  if (model != "UB") {
    control$derivative_mc_size <- 10000
    control$derivative_mc_seed <- seed + 50000
  }
  fit <- do.call(gof_test, c(
    list(x, distance_type = "geodesic", n_cores = cores, seed = seed,
         control = control),
    tests[[model]]
  ))
  stopifnot(!fit$bootstrap$fallback)
  theta <- fit$observed$theta_hat
  log_lik <- log_likelihood(model, x, theta)
  results <- rbind(results, data.frame(
    model = model, period = period, n = nrow(x),
    AIC = -2 * log_lik + 2 * n_parameters[[model]],
    BIC = -2 * log_lik + log(nrow(x)) * n_parameters[[model]],
    ks_pvalue = fit$inference$ks$p_value,
    cvm_pvalue = fit$inference$cvm$p_value,
    t(setNames(unlist(theta)[estimates], estimates))
  ))
}
print(results, digits = 5)
write.csv(results, file.path(output_dir, "comets_gof.csv"), row.names = FALSE)
