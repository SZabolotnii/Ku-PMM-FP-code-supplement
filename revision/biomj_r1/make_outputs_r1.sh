#!/bin/sh
# Everything of revision R1 that does not need a new simulation run: summaries
# with Monte Carlo standard errors from the stored replicates, the real-data
# screening and the two variance-model screenings, the checks whose results the
# manuscript quotes, every table, the numbers quoted in the text, and Figure 1.
# Usage (from the repository root):  sh revision/biomj_r1/make_outputs_r1.sh
# Needs results/r1/<study>/reps.csv.gz of the simulation runs; all but those of
# Study 1 are shipped with the Supplementary Information, Study 1 is recomputed
# below when missing, and all are regenerated exactly by
# revision/biomj_r1/run_all_r1.sh. About ten minutes on one core, twenty when
# Study 1 has to be recomputed (set PMMFP_CORES to use more cores).
set -u
R="Rscript --vanilla"
LOG=results/r1/make_outputs.log
CHK=results/r1/checks
mkdir -p "$CHK"
step() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }
fail=0
run() { "$@" 2>>"$LOG" || { step "FAILED: $*" >&2; fail=1; }; }

# The replicates of Study 1 (43 MB) are left out of the archive to keep it below the
# portal's file-size limit; they are recomputed here from their seeds, identically.
if [ ! -f results/r1/a1/reps.csv.gz ]; then
  step "Study 1 replicates not found: recomputing them (about 1.5 min on 8 cores, 12 min on one)"
  PMMFP_CORES="${PMMFP_CORES:-1}"; OMP_NUM_THREADS=1
  export PMMFP_CORES OMP_NUM_THREADS
  run $R R/r1/sim_a1_efficiency.R 10000 results/r1/a1 >>"$LOG"
fi

step "summaries"
for s in a1 a5 a4_fixed a4_select; do
  run $R R/r1/summarise.R "$s" "results/r1/$s" > "results/r1/$s/summary.txt"
done
run $R R/r1/summarise.R a3 results/r1/a3_p10 > results/r1/a3_p10/summary.txt
run $R R/r1/summarise.R a3 results/r1/a3_p10 results/r1/a3_p20 results/r1/a3_p50 \
   > results/r1/a3_summary.txt

step "real data: screening and the two variance-model screenings"
run $R R/r1/data_screen.R      > results/r1/data_screen/screen.txt
run $R R/r1/pilot_variance.R   > results/r1/pilot_variance/pilot.txt
run $R R/r1/pilot_variance2.R  > results/r1/pilot_variance2/pilot.txt
run $R revision/biomj_r1/checks/pilot_bodyfat_sensitivity.R >>"$LOG"
run $R revision/biomj_r1/checks/pilot2_abalone_undefined.R  >>"$LOG"

step "checks"
run $R revision/biomj_r1/checks/intercept_check.R             > "$CHK/intercept_check.txt"
run $R revision/biomj_r1/checks/submitted_examples_variance.R \
   > "$CHK/submitted_examples_variance.txt"
run $R revision/biomj_r1/checks/t2_variance_check.R           > "$CHK/t2_variance_check.txt"
run $R revision/biomj_r1/checks/t2prime_variance_check.R      > "$CHK/t2prime_variance_check.txt"
run $R revision/biomj_r1/checks/a3_failed_replicates.R        > "$CHK/a3_failed_replicates.txt"
# The comparison with the EstemPMM package is run only where the package is installed
# (https://github.com/SZabolotnii/EstemPMM); no result of the manuscript depends on it.
if $R -e 'quit(status = !requireNamespace("EstemPMM", quietly = TRUE))' >/dev/null 2>&1; then
  run $R revision/biomj_r1/checks/core_vs_estempmm.R          > "$CHK/core_vs_estempmm.txt"
else
  step "EstemPMM not installed: core_vs_estempmm.R skipped"
fi

step "tables, numbers in the text, Figure 1"
run $R R/r1/make_paper_tables.R >>"$LOG"
run $R R/r1/fig_diagnostics.R   >>"$LOG"
run $R R/r1/export_tables.R     >>"$LOG"
run $R R/r1/session_record.R    > results/r1/session_info.txt

if [ "$fail" -eq 0 ]; then step "done"; else step "done, with failures (see $LOG)"; exit 1; fi
