#!/usr/bin/env bash
# Steps 7-8 of paper/run_real_data.sh (comets) with a given gofmetric library,
# in R 4.4.2 x86_64. Usage: run_comets.sh <repo> <R> <lib> <out> [steps]
set -euo pipefail
REPO=$1; RBIN=$2; LIB=$3; OUT=$4; STEPS=${5:-revision,joint,ub}
cd "$REPO"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export RENV_ACTIVATE_PROJECT=FALSE R_LIBS="$LIB"
R="arch -x86_64 $RBIN --no-echo --no-restore"
mkdir -p "$OUT"
case $STEPS in *revision*) $R -f scripts/gofmetric_revision.R --args "$OUT/gofmetric-package.rds";; esac
mkdir -p "$OUT/logs"
case $STEPS in *joint*) $R -f real_data/comets/gof_joint.R --args --B=1000 --n_cores=3 --output_dir="$OUT/comets/joint" > "$OUT/logs/comets_joint.log" 2>&1;; esac
case $STEPS in *ub*) $R -f real_data/comets/gof_uniform_beta.R --args --B=1000 --n_cores=8 --output_root="$OUT/comets/uniform_beta_joint" > "$OUT/logs/comets_uniform_beta_joint.log" 2>&1;; esac
echo done
