# Goodness-of-fit for distributions on metric spaces

Code and results of the paper [*Goodness-of-fit for distributions on metric spaces*](https://arxiv.org/abs/2609.38158). The tests are implemented in the R package [gofmetric](https://github.com/dieseor/gofmetric).

## Setup

Use R 4.4.2 and install the package versions of the paper with

```sh
Rscript -e 'renv::restore()'
```

Run this and all the commands below from the root of the repository. The scripts use 8 cores, or those given in the environment variable `CORES`. The results do not depend on the number of cores. On Windows, `CORES` must be 1. If your R has a multithreaded BLAS, set `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `VECLIB_MAXIMUM_THREADS` to 1.

## Tables and figures

These commands compute each table and figure from scratch, and save it in the folder `output`, or in `simulation_results` for Tables 2 and 3. The times are approximate, with 8 cores. The published results are in `paper/artifacts/`.

| Paper | Command | Time | Published results |
|---|---|---|---|
| Figure 1 | `Rscript scripts/figure1.R output` | Seconds | `s1/` |
| Table 2 | `Rscript scripts/simulations.R table2` | 17 days | `bootstrap_comparison/` |
| Table 3 | `Rscript scripts/simulations.R` | 3 days | `tables/rejection_rates.csv` |
| Table 4 | `Rscript real_data/sunspots/gof.R output` | 5 minutes | `tables/sunspots_gof.csv` |
| Figure 2 | `Rscript real_data/sunspots/plots.R output output`, after Table 4 | Seconds | `sunspots/` |
| Table 5 | `Rscript real_data/comets/gof.R output` | 2 minutes | `tables/comets_gof.csv` |
| Table 6 | `Rscript real_data/wind/gof.R output` | Seconds | `tables/wind_gof.csv` |
| Figure 3 | `Rscript real_data/wind/plots.R output` | Seconds | |
| Table 7 | `Rscript real_data/logistic_gaussian/gof.R output` | Seconds | `tables/compositions_ks_cvm.csv`, `tables/hz_pvalues.csv` |
| Figure 4 | `Rscript real_data/logistic_gaussian/plots.R output` | Seconds | |
| Figures I.1 and I.2 | `Rscript scripts/vmf_convergence.R output/vmf` and then `Rscript scripts/vmf_convergence_plots.R output/vmf output` | 3 minutes | `vmf_convergence/` |

To save time, Figures 2, I.1 and I.2 can also be drawn from the published results, with `paper/artifacts/sunspots` or `paper/artifacts/vmf_convergence` as the first argument of the script of the plots. For Tables 2 and 3, `scripts/simulations.R` can run only some scenarios, or fewer replications, as explained in its first lines. Each replication has its own seeds, so it gives the same p-values when it is run alone. The scenarios (Table 1) are in `scripts/scenarios.R`.

The data come from the packages rotasym (sunspots), sphunif (comets) and compositions. The wind samples are in `paper/artifacts/wind/`, with their own license, and were selected by `real_data/wind/data.R` from the file `risoe_m_all.nc` of [Hansen et al. (2021)](https://doi.org/10.11583/DTU.14153204.v1).

For Table 2, the archive has the p-values of all the replications. For Table 3, it has the rejection rates and the settings of the runs (`tables/simulation_audit.json`). The origin of each file is in `paper/artifacts/manifest.tsv`.

## Checks

```sh
Rscript paper/test_reproduction.R
Rscript paper/check_tables.R
```

The first script checks the archived files and repeats, in about a minute, a replication of each design of Table 2, and Tables 6 and 7. The second one compares Tables 2–7 of the paper in arXiv with the archived results.

The real-data results were computed with R 4.4.2 for x86_64 and its reference BLAS, on macOS. On other platforms, some p-values may change slightly, mainly those of the UB model in Table 5, whose bootstrap repeats a numerical optimization many times.

The tag [replication-2026-12](https://github.com/dieseor/replicability_gofmetric/tree/replication-2026-12) has the code before it was simplified.
