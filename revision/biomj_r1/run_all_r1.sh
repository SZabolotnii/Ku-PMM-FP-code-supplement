#!/bin/sh
# Run every study of revision R1 from scratch, then rebuild every summary,
# table, number and the figure (revision/biomj_r1/make_outputs_r1.sh).
# Usage (from the repository root):  sh revision/biomj_r1/run_all_r1.sh [cores]
# Replicate counts are those of revision/biomj_r1/PROTOCOL.md. About five and a
# half hours on 8 cores; the model-building studies take nearly all of it.
set -u
CORES="${1:-8}"
export PMMFP_CORES="$CORES"
export OMP_NUM_THREADS=1
R="Rscript --vanilla"
LOG=results/r1/run_all.log
mkdir -p results/r1
step() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

step "A1";         $R R/r1/sim_a1_efficiency.R 10000 results/r1/a1          >>"$LOG" 2>&1
step "A5";         $R R/r1/sim_a5_heteroscedastic.R 5000 results/r1/a5      >>"$LOG" 2>&1
step "A4 fixed";   $R R/r1/sim_a4_glm.R fixed 5000 results/r1/a4_fixed      >>"$LOG" 2>&1
step "A3 p=10";    $R R/r1/sim_a3_multivariable.R 1000 results/r1/a3_p10 10 >>"$LOG" 2>&1
step "A4 select";  $R R/r1/sim_a4_glm.R select 1000 results/r1/a4_select    >>"$LOG" 2>&1
step "A3 p=20";    $R R/r1/sim_a3_multivariable.R 500 results/r1/a3_p20 20  >>"$LOG" 2>&1
step "A3 p=50";    $R R/r1/sim_a3_multivariable.R 200 results/r1/a3_p50 50  >>"$LOG" 2>&1
step "simulations done"
sh revision/biomj_r1/make_outputs_r1.sh
