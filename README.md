# Goodness-of-fit for distributions on metric spaces

Code and results of the paper [*Goodness-of-fit for distributions on metric spaces*](https://arxiv.org/abs/2609.38158). The tests are implemented in the R package [gofmetric](https://github.com/dieseor/gofmetric).

## Setup

With R 4.4.2, download the repository and install the package versions of the paper:

```sh
git clone https://github.com/dieseor/replicability_gofmetric.git
cd replicability_gofmetric
Rscript -e 'renv::restore()'
```

Run all the commands below from this folder. They use 8 cores. To use another number, for example 4, write `CORES=4` before the command. The results are the same. On Windows, `CORES` must be 1.

## Tables and figures

These commands compute the results from scratch and save them in the folder `output`, except those of Tables 2 and 3, saved in `simulation_results`. The scenarios of Table 1 are in `scripts/scenarios.R`.

| Paper | Command | Time |
|---|---|---|
| Figure 1 | `Rscript scripts/figure1.R output` | Seconds |
| Table 2 | `Rscript scripts/simulations.R table2` | 17 days |
| Table 3 | `Rscript scripts/simulations.R` | 3 days |
| Table 4 | `Rscript real_data/sunspots/gof.R output` | 5 minutes |
| Figure 2, after Table 4 | `Rscript real_data/sunspots/plots.R output output` | Seconds |
| Table 5 | `Rscript real_data/comets/gof.R output` | 2 minutes |
| Table 6 | `Rscript real_data/wind/gof.R output` | Seconds |
| Figure 3 | `Rscript real_data/wind/plots.R output` | Seconds |
| Table 7 | `Rscript real_data/logistic_gaussian/gof.R output` | Seconds |
| Figure 4 | `Rscript real_data/logistic_gaussian/plots.R output` | Seconds |
| Simulations of Figures I.1 and I.2 | `Rscript scripts/vmf_convergence.R output/vmf` | 2 minutes |
| Figures I.1 and I.2, after them | `Rscript scripts/vmf_convergence_plots.R output/vmf output` | Seconds |

Tables 2 and 3 can be stopped and continued later with the same command. They can also be run in part:

```sh
Rscript scripts/simulations.R S5 S6          # Scenarios S5 and S6 of Table 3
Rscript scripts/simulations.R table2 S2      # Scenario S2 of Table 2
M=100 Rscript scripts/simulations.R S5       # 100 replications instead of 1000
```

## Published results

The results of the paper are in `paper/artifacts/`:

- `tables/`: values of Tables 3–7.
- `bootstrap_comparison/`: p-values of all the replications of Table 2.
- `s1/`: Figure 1.
- `sunspots/` and `vmf_convergence/`: results from which Figures 2, I.1 and I.2 are drawn. To draw them without computing anything, use these folders as the first argument of the scripts of the plots.

Two scripts check them. The first one repeats a small part of the results in about a minute: a replication of each design of Table 2, and Tables 6 and 7. The second one compares Tables 2–7 of the paper in arXiv with the archived values.

```sh
Rscript paper/test_reproduction.R
Rscript paper/check_tables.R
```

The results of the real data were computed on macOS with R for x86_64 and its reference BLAS. On other platforms, some p-values may change slightly, mainly those of the UB model in Table 5. If your BLAS uses several threads, limit it to one, for example with `OMP_NUM_THREADS=1`.

The code before it was simplified is in the tag [replication-2026-12](https://github.com/dieseor/replicability_gofmetric/tree/replication-2026-12).

## Data

The data come from the R packages rotasym (sunspots), sphunif (comets) and compositions. The wind samples are in `paper/artifacts/wind/`. They were selected with `real_data/wind/data.R` from the file `risoe_m_all.nc` of [Hansen et al. (2021)](https://doi.org/10.11583/DTU.14153204.v1).

The code has an MIT license. The wind data have their own license, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).

## Reference

Serrano, D., García-Portugués, E., and Van Keilegom, I. (2026). Goodness-of-fit for distributions on metric spaces. *arXiv:2609.38158*. [doi:10.48550/arXiv.2609.38158](https://doi.org/10.48550/arXiv.2609.38158).
