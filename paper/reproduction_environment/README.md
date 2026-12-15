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

## Check of the final gofmetric version

Steps 7 and 8 of `paper/run_real_data.sh` (comets, B = 1000, same seeds and
controls) were run in the environment above with gofmetric `dac8c77` (the
pinned `cc22f55` only adds a test). From the repository root:

```sh
bash paper/reproduction_environment/run_comets.sh \
  "$PWD" <R 4.4.2 x86_64 executable> <library with gofmetric> <new output dir>
R -f paper/reproduction_environment/comets_aic_bic.R --args <output dir> <out.csv>
```

The scripts do not compute AIC and BIC; `comets_aic_bic.R` obtains them from the
saved `theta_hat` and the package log-densities (k = 3, 4, 5 for C2, SC, UB).

Step 8 was repeated twice more, with 8 and 2 cores. The three runs give
bit-identical estimates, statistics and p-values. C2 and SC match the paper.
The simpler uniform-beta fit (one normalization of mu, no fallback direction)
moves the estimates by less than 4e-7, which changes two p-values of the long
period by a few bootstrap replicates:

| Model | Period | Quantity | Previous | Final |
|---|---|---|---|---|
| UB | long | KS / CM p | 0.0929 / 0.1918 | 0.0919 / 0.1948 |
| UB | long | KS / CM statistic | 1.80451103 / 0.22148058 | 1.80451062 / 0.22148051 |
| UB | long | AIC / BIC | 3051.2 / 3073.3 | 3051.2 / 3073.3 |
| UB | long | (w, alpha, beta) | 0.3217, 0.6850, 0.7365 | 0.3217, 0.6850, 0.7365 |
| UB | short | KS / CM p | 0.5445 / 0.5085 | 0.5445 / 0.5085 |

Both long-period p-values stay above 5%, so no conclusion changes. The archived
`paper/artifacts/tables/comets_ub.csv` holds the final run. The other
applications and the simulations do not call these fits and were not rerun.
