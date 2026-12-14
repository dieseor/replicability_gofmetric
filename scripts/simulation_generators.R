# Preserve the paper generators, including the cached radial approximation.
rlogistic_gaussian_simplex <- function(n, mu_ilr, Sigma_ilr) {
  z <- mvtnorm::rmvnorm(n = n, mean = mu_ilr, sigma = Sigma_ilr)
  gofmetric:::logistic_gaussian_ilr_to_simplex(z)
}

rlogistic_gaussian_ar1 <- function(n, mu_ilr, rho) {
  rlogistic_gaussian_simplex(
    n = n,
    mu_ilr = mu_ilr,
    Sigma_ilr = gofmetric:::logistic_gaussian_ar1_covariance(length(mu_ilr), rho)
  )
}

# Radial quantiles at the probabilities 0, 0.01, ... and p_max, bracketed by
# doubling `upper` until its CDF reaches p_max
hvmf_build_radial_quantile_table <- function(q, kappa, chi, p_max = 0.999,
                                             upper = 3) {
  upper_probability <- gofmetric:::hvmf_radial_cdf(upper, q, kappa, chi)
  while (upper_probability < p_max) {
    upper <- 2 * upper
    if (upper > 96) {
      stop("Could not bracket the requested HvMF radial quantiles.")
    }
    upper_probability <- gofmetric:::hvmf_radial_cdf(upper, q, kappa, chi)
  }
  probabilities <- unique(c(pmin(seq(0, p_max, by = 0.01), p_max), p_max))
  quantile_values <- vapply(probabilities, function(probability) {
    if (probability == 0) {
      return(0)
    }
    uniroot(
      function(u) gofmetric:::hvmf_radial_cdf(u, q, kappa, chi) - probability,
      lower = 0,
      upper = upper,
      f.lower = -probability,
      f.upper = upper_probability - probability
    )$root
  }, numeric(1))

  output <- data.frame(
    base = probabilities,
    quantile_values = quantile_values
  )
  attr(output, "upper") <- upper
  output
}
# Radial part by inversion of a cached quantile table (one per q, kappa and
# chi); angular part von Mises-Fisher around the spatial mean direction.
rhvmf_polar <- local({
  quantile_cache <- new.env(parent = emptyenv())

  function(n, mu, kappa) {
    n <- as.integer(n)
    mu <- as.numeric(mu)
    q <- length(mu) - 1L
    mu <- as.numeric(gofmetric:::normalize_hvmf_hq_data(mu)[1L, , drop = TRUE])
    p_max <- 0.999

    spatial_norm <- sqrt(sum(mu[-1L]^2))
    chi <- asinh(spatial_norm)
    mean_direction <- if (spatial_norm > sqrt(.Machine$double.eps)) {
      mu[-1L] / spatial_norm
    } else {
      gofmetric:::default_unit_vector(q)
    }

    cache_key <- paste(
      q,
      formatC(kappa, digits = 17, format = "fg"),
      formatC(chi, digits = 17, format = "fg"),
      sep = "_"
    )
    if (is.null(quantile_cache[[cache_key]])) {
      quantile_cache[[cache_key]] <- hvmf_build_radial_quantile_table(
        q = q, kappa = kappa, chi = chi, p_max = p_max)
    }
    quantile_table <- quantile_cache[[cache_key]]

    radial_probability <- runif(n, min = 0, max = p_max)
    u <- approx(
      x = quantile_table$base,
      y = quantile_table$quantile_values,
      xout = radial_probability,
      rule = 2
    )$y
    lambda <- kappa * sinh(chi) * sinh(u)
    angular_part <- matrix(NA_real_, nrow = n, ncol = q)
    zero_lambda <- !is.finite(lambda) | lambda <= .Machine$double.eps

    if (any(zero_lambda)) {
      if (q == 2L) {
        uniform_angles <- runif(sum(zero_lambda), min = -pi, max = pi)
        angular_part[zero_lambda, ] <- cbind(cos(uniform_angles),
                                             sin(uniform_angles))
      } else {
        angular_part[zero_lambda, ] <- rotasym::r_unif_sphere(
          n = sum(zero_lambda),
          p = q
        )
      }
    }

    for (index in which(!zero_lambda)) {
      angular_part[index, ] <- rotasym::r_vMF(
        n = 1L,
        mu = mean_direction,
        kappa = lambda[[index]]
      )
    }

    cbind(cosh(u), sinh(u) * angular_part)
  }
})
