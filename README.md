# PMM-FP Code Supplement

Reproducibility supplement for:

> **Polynomial Maximization Method with Fractional Polynomial Basis: A Frequentist Bridge to Bayesian Fractional Polynomials**  
> Computational Statistics & Data Analysis submission package.

---

## What this repository contains

| Directory | Contents |
|-----------|----------|
| `lean/` | Lean 4 source (9 files), `lakefile.lean`, `lean-toolchain`, build audit log |
| `R/` | R scripts for figure and table generation from stored results |
| `data/` | Stored Monte Carlo summary (38 KB) and GBSG analysis outputs |
| `results/tables/` | Pre-generated CSV + LaTeX tables for all paper claims |
| `results/figures/` | Pre-generated PDF figures (Fig. 1 and Fig. 2) |
| `session_info.txt` | R session information at submission time |

---

## Quick reproducibility check

```bash
# Regenerate figures and tables from stored data (no special packages beyond mfp):
Rscript --vanilla run_all.R
```

---

## Lean formal verification

The `lean/` directory contains all Lean 4 source files. To verify:

```bash
cd lean
lake build
```

**Requirements:** Lean 4 v4.26.0, Mathlib v4.26.0 (both specified in `lean/lean-toolchain` and `lean/lakefile.lean`). The first build downloads Mathlib (~1 GB cache). Subsequent builds use the cache.

**Audit evidence:** `lean/audit/lake_build_log.txt` records the build at submission time (0 errors, 0 active `sorry`s). The theorem map in `lean/audit/theorem_map.md` links each paper statement to its Lean file.

---

## Regenerating figures

```bash
Rscript --vanilla R/make_submission_figures.R [output_dir]
```

Reads stored data from `results/tables/` and `data/gbsg_20260512/`. No EstemPMM package required. Produces:

- `results/figures/fig_mc_g2.pdf` — Figure 1 (Monte Carlo calibration bar chart)
- `results/figures/fig_gbsg_application.pdf` — Figure 2 (GBSG real-data 4-panel)

---

## Regenerating LaTeX tables

```bash
Rscript --vanilla R/build_matched_tables.R data/mc_matched_summary.csv results/tables
```

Reads the stored Monte Carlo summary and writes `tab_mc_*.{csv,tex}` to `results/tables/`. No EstemPMM package required.

---

## Scope of reproducibility

This repository is a **stored-results reproduction supplement**. It
regenerates the manuscript tables and figures from archived Monte Carlo
summaries and GBSG analysis outputs. It also provides the Lean source and
stored build audit used for theorem cross-referencing.

It is not a full end-to-end rerun bundle for the complete Monte Carlo
study. Full simulation reruns require the development PMM-FP extension of
`EstemPMM`, which is not bundled here.

The Lean layer formalises definitions, signed-parity basis construction,
algebraic identities and conditional theorem structure. It should not be
read as a complete machine proof of all external statistical regularity
theory, such as the full M-estimator CLT.

## Re-running Monte Carlo (optional)

Full Monte Carlo re-runs require the PMM-FP extension of `EstemPMM`.
The EstemPMM base package is available on CRAN, but `pmm_fp()` is not
included in the CRAN release at the time of this supplement. The stored
`data/mc_matched_summary.csv` replicates all paper tables without
re-running the full Monte Carlo grid.

---

## GBSG real-data analysis

The GBSG dataset is public via the R package `mfp`:

```r
install.packages("mfp")
data(GBSG, package = "mfp")
```

The stored outputs in `data/gbsg_20260512/` (predictions, residual summaries, bootstrap g2 estimates) replicate the paper's §5.2 claims. Re-running the full analysis requires `pmm_fp()` (contact the corresponding author).

---

## Not included

| Item | Reason |
|------|--------|
| Hubin et al. fish-nutrition data | No public repository; manuscript makes no replication claim |
| Full PMM-FP Monte Carlo rerun scripts | Require the development `EstemPMM::pmm_fp()` extension |
| `pmm_fp()` extension | Not in the CRAN release at the time of this supplement |

---

## Software versions

- R 4.5.2 (aarch64-apple-darwin24, macOS Tahoe 26.3.1)  
- Lean 4 v4.26.0, Mathlib v4.26.0  
- R packages: `mfp` (GBSG data), `FBMS` (BFP comparison, optional)

See `session_info.txt` for the full R session at submission time.
