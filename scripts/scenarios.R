# Simulation scenarios S1-S8 of the paper (Table 1): a replication of the tests,
# the null hypotheses and the samplers.

library(gofmetric)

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

# Null hypothesis of each scenario, as arguments of gof_test()
null_hypothesis <- function(scenario, d) {
  switch(scenario,
    S1 = list(h0 = "restricted_spiked_normal"),
    S2 = list(h0 = "normal_sigma_Id"),
    S3 = list(h0 = "logistic_gaussian", fixed = list(Sigma = diag(d))),
    S4 = list(h0 = "logistic_gaussian_ar1"),
    S5 = list(h0 = "vmf_fixed_kappa", kappa = 2, distance_type = "geodesic"),
    S6 = list(h0 = "vmf", distance_type = "geodesic"),
    S7 = list(h0 = "hvmf"),
    S8 = list(h0 = "hvmf")
  )
}

# Sample n observations of a scenario in dimension d. Each one comes from the
# alternative with probability beta (beta / 2 in S5-S7) and from the null
# otherwise. The order of the random draws is that of the runs of the paper.
r_scenario <- function(scenario, n, d, beta) {
  switch(scenario,
    # Normal with a second spike in its covariance
    S1 = {
      theta <- rep(1 / sqrt(d), d)
      Sigma <- diag(d) + 2 * tcrossprod(theta / sqrt(sum(theta^2)))
      q <- c(1, -1, rep(0, d - 2)) / sqrt(2)
      alt <- rbinom(n, 1, beta) == 1
      x <- mvtnorm::rmvnorm(n, theta, Sigma)
      r_alt <- function(m) mvtnorm::rmvnorm(m, theta, Sigma + 2 * tcrossprod(q))
    },
    # Normal and standardized t with d + 1 degrees of freedom
    S2 = {
      x <- matrix(rnorm(n * d), n)
      alt <- runif(n) < beta
      r_alt <- function(m) {
        matrix(rnorm(m * d), m) * sqrt((d - 1) / rchisq(m, d + 1))
      }
    },
    # Logistic Gaussian and Dirichlet
    S3 = {
      x <- ilr_inverse(mvtnorm::rmvnorm(n, sigma = diag(d)))
      alt <- runif(n) < beta
      r_alt <- function(m) gtools::rdirichlet(m, rep(1.5, d + 1))
    },
    # Logistic Gaussian and logistic standardized t with 4 degrees of freedom
    S4 = {
      R <- toeplitz(0.5^(0:(d - 1)))
      x <- ilr_inverse(mvtnorm::rmvnorm(n, sigma = R))
      alt <- runif(n) < beta
      r_alt <- function(m) ilr_inverse(mvtnorm::rmvt(m, sigma = R / 2, df = 4))
    },
    # vMF and vMF with an orthogonal mean direction
    S5 = {
      alt <- runif(n) < beta / 2
      x <- rotasym::r_vMF(n, canonical(d + 1, 1), 2)
      r_alt <- function(m) rotasym::r_vMF(m, canonical(d + 1, 2), 2)
    },
    # vMF and projected normal
    S6 = {
      alt <- runif(n) < beta / 2
      x <- rotasym::r_vMF(n, canonical(d + 1, 1), 2 * d)
      r_alt <- function(m) {
        z <- matrix(rnorm(m * (d + 1)), m)
        z[, 1] <- z[, 1] + 2 * sqrt(d)
        z / sqrt(rowSums(z^2))
      }
    },
    # HvMF and HvMF with its mean farther from the pole
    S7 = {
      chi <- asinh(1) + sqrt(2 / d)
      alt <- runif(n) < beta / 2
      x <- rhvmf(n, c(sqrt(2), canonical(d, 1)), d)
      r_alt <- function(m) {
        rhvmf(m, c(cosh(chi), sinh(chi) * canonical(d, 1)), d)
      }
    },
    # HvMF and HvMF with a bimodal angular part
    S8 = {
      mu <- c(sqrt(2), canonical(d, 1))
      alt <- runif(n) < beta
      x <- rhvmf(n, mu, 2 * sqrt(d))
      r_alt <- function(m) rhvmf(m, mu, 2 * sqrt(d), delta = pi / 5)
    }
  )
  if (any(alt)) x[alt, ] <- r_alt(sum(alt))
  x
}

# Canonical vector e_j of R^p
canonical <- function(p, j) replace(numeric(p), j, 1)

# Compositions with the given ilr coordinates. The maximum of each row is
# subtracted to avoid overflow.
ilr_inverse <- function(z) {
  clr <- z %*% t(gofmetric:::logistic_gaussian_ilr_basis(ncol(z) + 1))
  x <- exp(clr - apply(clr, 1, max))
  x / rowSums(x)
}

# Sample HvMF(mu, kappa): the radial part by inversion, up to its 99.9%
# quantile, and the angular part from a vMF. In S8, the mean direction of the
# vMF is rotated by an angle delta towards e_2 or -e_2, with equal probability.
rhvmf <- function(n, mu, kappa, delta = 0) {
  d <- length(mu) - 1
  norm <- sqrt(sum(mu[-1]^2))
  direction <- mu[-1] / norm
  chi <- asinh(norm)
  quantiles <- hvmf_radial_quantiles(d, chi, kappa)
  u <- approx(quantiles$p, quantiles$q, runif(n, 0, 0.999))$y
  side <- if (delta > 0) sample(c(-1, 1), n, replace = TRUE) else rep(0, n)
  v <- t(sapply(seq_len(n), function(i) {
    m <- cos(delta) * direction + side[i] * sin(delta) * canonical(d, 2)
    rotasym::r_vMF(1, m, kappa * sinh(chi) * sinh(u[i]))
  }))
  cbind(cosh(u), sinh(u) * v)
}

# Quantiles of the radial part of the HvMF, interpolated by rhvmf(). They are
# kept for the next samples with the same parameters.
saved_quantiles <- new.env()
hvmf_radial_quantiles <- function(d, chi, kappa) {
  key <- paste(d, chi, kappa)
  if (is.null(saved_quantiles[[key]])) {
    cdf <- function(u) gofmetric:::hvmf_radial_cdf(u, d, kappa, chi)
    upper <- 3
    while (cdf(upper) < 0.999) upper <- 2 * upper
    p <- c(seq(0, 0.99, by = 0.01), 0.999)
    q <- sapply(p, function(p) {
      uniroot(function(u) cdf(u) - p, c(0, upper))$root
    })
    saved_quantiles[[key]] <- list(p = p, q = q)
  }
  saved_quantiles[[key]]
}
