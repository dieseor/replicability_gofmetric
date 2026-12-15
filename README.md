# Goodness-of-fit for distributions on metric spaces

Reproduction material for [*Goodness-of-fit for distributions on metric spaces*](https://arxiv.org/abs/2609.38158). The tests are implemented in [gofmetric](https://github.com/dieseor/gofmetric).

## Setup

Use R 4.4.2 and run `Rscript -e 'renv::restore()'` from the repository root. The lockfile pins gofmetric and the package versions used for the paper. Restoring it requires access to gofmetric while its repository is private. Run every command below from the repository root.

The published values of the re-estimated uniform-beta bootstrap depend on the last bits of floating-point arithmetic. The [original environment](paper/reproduction_environment/README.md) reproduces them exactly.

## Tables and figures

| Paper | Archived result in `paper/artifacts/` | Producing script |
|---|---|---|
| Figure 1 | `s1/` | `scripts/gaussian_process_s1_visualization.R` |
| Tables 1 and 3, S1–S8 | `tables/simulation_audit.json`, `tables/scenario1_n800.csv` | `paper/run_simulations.sh` |
| Table 2, FAST and re-estimated bootstrap | `table3/`, `tables/table3_*.csv` | [paired batches](paper/README.md#table-2), `paper/summarize_table3.py` |
| Table 4 and Figure 2, sunspots | `tables/sunspots_gof.csv`, `sunspots/` | `real_data/sunspots/gof.R`, `real_data/sunspots/plots.R` |
| Table 5, comets | `tables/comets_c2_sc.csv`, `tables/comets_ub.csv` | `real_data/comets/gof_joint.R`, `real_data/comets/gof_uniform_beta.R` |
| Table 6 and Figure 3, Risø wind | `tables/wind_gof.csv`, `wind/` | `real_data/wind/gof.R`, `real_data/wind/plots.R` |
| Table 7 and Figure 4, compositions | `tables/compositions_ks_cvm.csv`, `tables/hz_pvalues.csv`, `simplex/` | `real_data/logistic_gaussian/gof.R`, `real_data/logistic_gaussian/bhep.R`, `real_data/logistic_gaussian/plots.R` |
| Figures I.1 and I.2, supplement | `vmf_convergence/` | `scripts/regenerate_paper_vmf_convergence_grid.R`, `scripts/plot_paper_vmf_convergence_from_rds.R` |

The `table3` paths keep the numbering of an earlier draft. [Provenance](paper/artifacts/manifest.tsv) lists the origin and hash of each archived file.

## Recover the published results

These steps use the archive and take minutes.

1. `sh paper/rebuild_figures.sh paper/rendered` restores the published Figure 1 panels and renders the remaining figures from saved inputs.
2. The [reproduction guide](paper/README.md#table-2) summarizes the Table 2 batches.
3. The [checks](paper/README.md#checks) verify the archive, the paper data and, given the manuscript source, every reported table value.

## Regenerate results

1. `CORES=8 bash paper/run_simulations.sh` runs the S1–S8 campaigns. Pass scenario numbers to run a subset.
2. The [paired FAST and re-estimated commands](paper/README.md#table-2) run a local Table 2 batch.
3. `bash paper/run_real_data.sh` runs the four applications with the published settings and seeds.

Start each new campaign in a fresh output directory. The archive remains the reference for historical results, including the 27 campaigns with unavailable raw batches. The [replication tag](https://github.com/dieseor/replicability_gofmetric/tree/replication-2026-12) preserves the earlier code, environment and tests. The guide records the limits of regeneration.
