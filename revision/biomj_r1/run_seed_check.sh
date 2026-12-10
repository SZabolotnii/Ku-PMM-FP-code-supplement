#!/bin/sh
# Independent repetition of the four simulation studies with other seeds, to see
# whether a conclusion of the paper depends on the seeds. The studies that take
# minutes are repeated in full, the model-building studies with fewer replicates.
# Usage (from the top directory):  sh revision/biomj_r1/run_seed_check.sh [cores]
# About 50 minutes on 7 cores. Output: results/r1/seed_check/.
set -eu
PMMFP_CORES="${1:-8}"
PMMFP_SEED_SHIFT=50000000          # larger than any seed offset used in the paper
OMP_NUM_THREADS=1
export PMMFP_CORES PMMFP_SEED_SHIFT OMP_NUM_THREADS
R="Rscript --vanilla"
OUT=results/r1/seed_check
mkdir -p "$OUT"

$R R/r1/sim_a1_efficiency.R 10000 "$OUT/a1"
$R R/r1/sim_a5_heteroscedastic.R 5000 "$OUT/a5"
$R R/r1/sim_a4_glm.R fixed 5000 "$OUT/a4_fixed"
$R R/r1/sim_a3_multivariable.R 200 "$OUT/a3_p10" 10
$R R/r1/sim_a4_glm.R select 200 "$OUT/a4_select"
$R R/r1/sim_a3_multivariable.R 100 "$OUT/a3_p20" 20
$R R/r1/sim_a3_multivariable.R 40 "$OUT/a3_p50" 50

for s in a1 a5 a4_fixed a4_select; do
  $R R/r1/summarise.R "$s" "$OUT/$s" > "$OUT/$s/summary.txt"
done
$R R/r1/summarise.R a3 "$OUT/a3_p10" "$OUT/a3_p20" "$OUT/a3_p50" > "$OUT/a3_summary.txt"
$R R/r1/seed_check.R > "$OUT/seed_check.txt"
