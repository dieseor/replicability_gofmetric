# Suprema of the empirical process and of its Gaussian limit for vMF data on the
# sphere, under the simple and composite nulls (Figures I.1 and I.2). Both
# processes are evaluated at the same 10 centers and 10 radii. The figures are
# drawn by vmf_convergence_plots.R.
#
#   Rscript scripts/vmf_convergence.R OUTPUT_DIR

library(parallel)

M <- as.integer(Sys.getenv("M", 10000))
cores <- as.integer(Sys.getenv("CORES", 8))
output_dir <- commandArgs(TRUE)[1]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

mu <- c(1, 0, 0)
radii <- seq(1e-8, pi - 1e-8, length.out = 10)
# Fibonacci lattice on the sphere
azimuth <- 2 * pi * (0:9) / ((1 + sqrt(5)) / 2)
polar <- acos(1 - 2 * (0:9 + 0.5) / 10)
centers <- cbind(cos(azimuth) * sin(polar), sin(azimuth) * sin(polar),
                 cos(polar))
grid <- expand.grid(center = 1:10, radius = 1:10)

# Probability that X ~ vMF(mu, kappa) is within distances t1 of w1 and t2 of w2
joint_probability <- function(w1, t1, w2, t2, kappa) {
  a1 <- cos(t1)
  a2 <- cos(t2)
  if (a1 >= 1 || a2 >= 1) return(0)
  if (a1 <= -1 && a2 <= -1) return(1)

  # Density of u = X'w1
  m1 <- sum(mu * w1)
  density <- function(u) {
    lambda <- kappa * sqrt((1 - u^2) * (1 - m1^2))
    exp(rotasym::c_vMF(p = 3, kappa = kappa, log = TRUE) + kappa * m1 * u -
          rotasym::c_vMF(p = 2, kappa = lambda, log = TRUE))
  }
  rho <- sum(w1 * w2)
  if (rho > 1 - 1e-10) {
    return(integrate(density, max(a1, a2), 1, rel.tol = 1e-7, abs.tol = 1e-9,
                     subdivisions = 200)$value)
  }

  # Given u, X lies on a circle around w1. Its angle phi there is von Mises with
  # mean alpha, and X is within t2 of w2 when cos(phi) >= b.
  sin_mu <- sqrt(1 - m1^2)
  sin_rho <- sqrt(1 - rho^2)
  alpha <- acos((sum(mu * w2) - m1 * rho) / (sin_mu * sin_rho))
  arc_probability <- function(u) {
    radius <- sqrt(1 - u^2)
    b <- (a2 - rho * u) / (sin_rho * radius)
    if (b <= -1 + 1e-10) return(1)
    if (b >= 1 - 1e-10) return(0)
    lambda <- kappa * radius * sin_mu
    i0 <- besselI(lambda, nu = 0, expon.scaled = TRUE)
    von_mises <- function(phi) {
      exp(lambda * (cos(phi - alpha) - 1)) / (2 * pi * i0)
    }
    integrate(von_mises, -acos(b), acos(b), rel.tol = 1e-8, abs.tol = 1e-10,
              subdivisions = 200)$value
  }
  integrate(function(u) density(u) * sapply(u, arc_probability), a1, 1,
            rel.tol = 1e-7, abs.tol = 1e-9, subdivisions = 200)$value
}

# Covariance of the limit process on the grid under the simple null
simple_covariance <- function(kappa) {
  force(kappa)  # Evaluated before it is sent to the cluster
  joint <- matrix(0, 100, 100)
  rows <- parLapply(cluster, 1:100, function(i) sapply(i:100, function(j) {
    joint_probability(centers[grid$center[i], ], radii[grid$radius[i]],
                      centers[grid$center[j], ], radii[grid$radius[j]], kappa)
  }))
  for (i in 1:100) joint[i, i:100] <- joint[i:100, i] <- rows[[i]]
  joint - tcrossprod(diag(joint))
}

# What the estimation of xi = kappa * mu subtracts from that covariance under
# the composite null: D I^{-1} D', with D the derivatives of the distance
# profiles in xi and I the Fisher information
composite_correction <- function(kappa) {
  D <- matrix(0, 100, 3)
  for (i in 1:10) {
    D[grid$center == i, ] <- gofmetric:::vmf_profile_and_deriv_xi(
      centers[i, ], kappa * mu, radii)$derivative
  }
  I <- gofmetric:::vmf_canonical_information(kappa * mu, q = 2)
  D %*% solve(I) %*% t(D)
}

# Suprema of the limit process
limit_suprema <- function(covariance) {
  set.seed(42)
  G <- mvtnorm::rmvnorm(M, sigma = covariance)
  apply(abs(G), 1, max)
}

# Distance profiles of vMF(mu, kappa) on the grid, with a row per center
distance_profiles <- function(mu, kappa) {
  t(apply(centers, 1, gofmetric:::profile_vmf, mu, kappa, radii, "geodesic"))
}

# Suprema of the empirical process for samples of size n. They are simulated in
# 10 blocks with their own random number streams, so that the results do not
# depend on the number of cores.
empirical_suprema <- function(n, kappa, null) {
  force(n)
  force(null)
  F0 <- distance_profiles(mu, kappa)
  supremum <- function(i) {
    x <- rotasym::r_vMF(n, mu, kappa)
    distances <- acos(pmax(pmin(x %*% t(centers), 1), -1))
    Fn <- sapply(radii, function(t) colMeans(distances <= t))
    if (null == "composite") {
      theta <- gofmetric:::fit_vmf_theta(x, null = list(type = "composite"))
      F0 <- distance_profiles(theta$mu, theta$kappa)
    }
    sqrt(n) * max(abs(Fn - F0))
  }
  RNGkind("L'Ecuyer-CMRG")
  set.seed(42)
  streams <- Reduce(function(s, i) nextRNGStream(s), 1:9, .Random.seed,
                    accumulate = TRUE)
  blocks <- parLapply(cluster, 1:10, function(b) {
    assign(".Random.seed", streams[[b]], envir = globalenv())
    sapply(seq(b, M, by = 10), supremum)
  })
  RNGkind("default")
  suprema <- numeric(M)
  for (b in 1:10) suprema[seq(b, M, by = 10)] <- blocks[[b]]
  suprema
}

# The processes of the cluster need the functions and constants above
cluster <- makeCluster(cores)
clusterExport(cluster, setdiff(ls(), "cluster"))
for (kappa in c(0.5, 1, 5)) {
  covariance <- simple_covariance(kappa)
  for (null in c("simple", "composite")) {
    if (null == "composite") {
      covariance <- covariance - composite_correction(kappa)
    }
    n <- c(50, 100, 500)
    result <- list(
      n_values = n, limit_values_vec = limit_suprema(covariance),
      empirical_data = setNames(lapply(n, empirical_suprema, kappa, null), n)
    )
    name <- sprintf("%s_kappa%g_mu1p0_0p0_0p0_geodesic_M%d_grid10x10",
                    c(simple = "simple_vmf", composite = "comp_vmf_xi")[null],
                    kappa, M)
    saveRDS(result, file.path(output_dir, paste0(name, ".rds")))
  }
}
stopCluster(cluster)
