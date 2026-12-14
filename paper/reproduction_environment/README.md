# Original reproduction environment

The published real-data results were computed in this environment. The
re-estimated bootstrap of the uniform-beta model is sensitive to the last bits
of floating-point arithmetic: on arm64 (R 4.6), its p-values can move by one or
more bootstrap replicates. Exact reproduction requires the original platform.

- R 4.4.2, x86_64-apple-darwin20, run under Rosetta 2 on macOS (Apple Silicon).
- Reference BLAS/LAPACK shipped with R; `OMP_NUM_THREADS`,
  `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `VECLIB_MAXIMUM_THREADS` set to 1.
- Dependencies as in `renv.lock` (sphunif 1.4.2, rotasym 1.2.0, CompQuadForm
  1.4.4, movMF 0.2-9, mvtnorm 1.3-3); gofmetric built with Rcpp 1.0.14.
- The number of cores does not change the results.

## Check of the weight normalization simplification

gofmetric commit `d4e038b` (branch `simplify`) normalizes the fit weights once
in `small_circle_mle_s2_weighted()` and `uniform_beta_mixture_mle_s2_weighted()`
instead of twice. Steps 7 and 8 of `paper/run_real_data.sh` (comets, B = 1000,
same seeds and controls, scripts unchanged) were run in the environment above
with gofmetric before (`eef2280`, "current") and after this change. From the
repository root:

```sh
bash paper/reproduction_environment/run_comets.sh \
  "$PWD" <R 4.4.2 x86_64 executable> <library with gofmetric> <new output dir>
R -f paper/reproduction_environment/comets_aic_bic.R --args <output dir> <out.csv>
```

The scripts do not compute AIC and BIC; `comets_aic_bic.R` obtains them from the
saved `theta_hat` and the package log-densities (k = 3, 4, 5 for C2, SC, UB).

| Model | Period | Quantity | Paper | Current | New − current |
|---|---|---|---|---|---|
| SC | long | AIC / BIC | 3073.1 / 3090.8 | 3073.121 / 3090.775 | 0 |
| SC | long | KS / CM p | 0.0679 / 0.0969 | 0.067932 / 0.096903 | 0 |
| SC | long | theta_hat | — | | 0 |
| SC | short | AIC / BIC | 2976.2 / 2994.8 | 2976.176 / 2994.834 | 0 |
| SC | short | KS / CM statistic | — | 19.8934322839 / 138.4255643771 | 8e-13 / 4e-12 |
| SC | short | KS / CM p | 0.0010 / 0.0010 | 0.000999 / 0.000999 | 0 |
| SC | short | theta_hat | — | | max 1e-11 |
| UB | long | AIC / BIC | 3051.2 / 3073.3 | 3051.241 / 3073.309 | 0 |
| UB | long | KS / CM statistic | 1.80451103345754 / 0.221480576209797 | as paper | 0 |
| UB | long | KS / CM p | 0.0929 / 0.1918 | 0.092907 / 0.191808 | 0 |
| UB | long | (w, alpha, beta) | 0.3217, 0.6850, 0.7365 | as paper | 0 |
| UB | short | AIC / BIC | 347.7 / 371.0 | 347.708 / 371.030 | -6e-9 |
| UB | short | KS / CM statistic | 1.42784168269406 / 0.144869799967851 | as paper | -3e-10 / 2e-11 |
| UB | short | KS / CM p | 0.5445 / 0.5085 | 0.544456 / 0.508492 | 0 |
| UB | short | (w, alpha, beta) | 0.1204, 39.2691, 0.7683 | as paper | max 3e-9 |

C2 is identical in both runs and matches the paper. No reported value changes at
the precision of the paper. The other applications and the simulations do not
call these fits and were not rerun.
