#!/bin/sh
# Rerun the two model-building studies (A3, A4 "select") and their summaries,
# as needed after a change to the selection procedure (PROTOCOL.md, amendment 3).
# The other studies do not use the procedure and are not rerun.
# Usage (from the repository root):
#   sh revision/biomj_r1/rerun_selection_r1.sh [cores] [first step]
# The second argument (1 to 4, default 1) resumes an interrupted run at that step.
# A step writes its replicates only when it has finished, so an interrupted step is
# run again in full; the replicates do not depend on where the run was resumed.
# About four and a half hours on 8 cores.
set -u
CORES="${1:-8}"
FROM="${2:-1}"
export PMMFP_CORES="$CORES"
export OMP_NUM_THREADS=1
R="Rscript --vanilla"
LOG=results/r1/rerun_selection.log
step() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

if [ "$FROM" -le 1 ]; then
  step "A3 p=10";   $R R/r1/sim_a3_multivariable.R 1000 results/r1/a3_p10 10 >>"$LOG" 2>&1
fi
if [ "$FROM" -le 2 ]; then
  step "A4 select"; $R R/r1/sim_a4_glm.R select 1000 results/r1/a4_select    >>"$LOG" 2>&1
fi
if [ "$FROM" -le 3 ]; then
  step "A3 p=20";   $R R/r1/sim_a3_multivariable.R 500 results/r1/a3_p20 20  >>"$LOG" 2>&1
fi
if [ "$FROM" -le 4 ]; then
  step "A3 p=50";   $R R/r1/sim_a3_multivariable.R 200 results/r1/a3_p50 50  >>"$LOG" 2>&1
fi
step "summaries"
$R R/r1/summarise.R a4_select results/r1/a4_select > results/r1/a4_select/summary.txt 2>>"$LOG"
$R R/r1/summarise.R a3 results/r1/a3_p10 > results/r1/a3_p10/summary.txt 2>>"$LOG"
$R R/r1/summarise.R a3 results/r1/a3_p10 results/r1/a3_p20 results/r1/a3_p50 \
   > results/r1/a3_summary.txt 2>>"$LOG"
step "done"
