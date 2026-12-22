# Goodness-of-fit for distributions on metric spaces

Code and results of the paper [*Goodness-of-fit for distributions on metric spaces*](https://arxiv.org/abs/2609.38158). The tests are implemented in the R package [gofmetric](https://github.com/dieseor/gofmetric).

## Setup

Use R 4.4.2 and install the package versions of the paper with

```sh
Rscript -e 'renv::restore()'
```

Run this and all the commands below from the root of the repository. The scripts use 8 cores, or those given in the environment variable `CORES`, and the results do not depend on it. If your R has a multithreaded BLAS, set `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `VECLIB_MAXIMUM_THREADS` to 1.

## Tables and figures

The published results are in `paper/artifacts/`. These commands compute them again and save them in the folder `output`, except the simulations, which are saved in `simulation_results`.

| Paper | Command | Published results |
|---|---|---|
| Figure 1 | `Rscript scripts/figure1.R output` | `s1/` |
| Table 2 | `Rscript scripts/simulations.R table2` | `bootstrap_comparison/` |
| Table 3 | `Rscript scripts/simulations.R` | `tables/rejection_rates.csv` |
| Table 4 | `Rscript real_data/sunspots/gof.R output` | `tables/sunspots_gof.csv` |
| Figure 2 | `Rscript real_data/sunspots/plots.R paper/artifacts/sunspots output` | `sunspots/` |
| Table 5 | `Rscript real_data/comets/gof.R output` | `tables/comets_gof.csv` |
| Table 6 | `Rscript real_data/wind/gof.R output` | `tables/wind_gof.csv` |
| Figure 3 | `Rscript real_data/wind/plots.R output` | `wind/` |
| Table 7 | `Rscript real_data/logistic_gaussian/gof.R output` | `tables/compositions_ks_cvm.csv`, `tables/hz_pvalues.csv` |
| Figure 4 | `Rscript real_data/logistic_gaussian/plots.R output` | `simplex/` |
| Figures I.1 and I.2 | `Rscript scripts/vmf_convergence_plots.R paper/artifacts/vmf_convergence output` | `vmf_convergence/` |

The scenarios of the simulations (Table 1) are in `scripts/scenarios.R`. The simulations take days, but `scripts/simulations.R` can also run some scenarios or fewer replications, as explained at its beginning. The rest of the commands take from a few seconds to five minutes. The simulations of Figures I.1 and I.2 are repeated with `Rscript scripts/vmf_convergence.R OUTPUT_DIR`.

The data come from the packages rotasym (sunspots), sphunif (comets) and compositions. The wind samples are in `paper/artifacts/wind/`, with their own license, and were selected by `real_data/wind/data.R` from the file `risoe_m_all.nc` of [Hansen et al. (2021)](https://doi.org/10.11583/DTU.14153204.v1).

For Table 2, the archive has the p-values of all the replications. For Table 3, it has only the rejection rates. The origin of each file is in `paper/artifacts/manifest.tsv`.

## Checks

```sh
Rscript paper/test_reproduction.R
Rscript paper/check_tables.R PAPER.tex
```

The first script checks the archived files and repeats, in about a minute, a replication of each design of Table 2, and Tables 6 and 7. The second one compares Tables 2–7 in the LaTeX source of the paper with the archived results.

The real-data results were computed with R 4.4.2 for x86_64 and its reference BLAS, on macOS. On other platforms, some p-values may change slightly, mainly those of the UB model in Table 5, whose bootstrap repeats a numerical optimization many times.

The tag [replication-2026-12](https://github.com/dieseor/replicability_gofmetric/tree/replication-2026-12) has the code before it was simplified.
