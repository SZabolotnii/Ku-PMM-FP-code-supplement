# PMM-FP Reproducibility Supplement

Reproducibility supplement for:

> **Efficient frequentist fractional polynomials for skewed dose-response and
> survival data: a variance-reducing alternative to OLS-FP**

This repository supports the Biometrical Journal manuscript package and the
corresponding arXiv v3 source package. It is a public, stored-results
reproduction bundle: it regenerates manuscript tables and figures from archived
Monte Carlo summaries and public-data analysis outputs without requiring the
development PMM-FP extension of `EstemPMM`.

## What this repository contains

| Directory | Contents |
|-----------|----------|
| `lean/` | Lean 4 source, `lakefile.lean`, `lean-toolchain`, stored build audit log |
| `R/` | R scripts for table and figure generation from stored results |
| `data/` | Stored Monte Carlo summaries plus GBSG and PBC public-data outputs |
| `results/tables/` | Pre-generated CSV and LaTeX tables used by the manuscript |
| `results/figures/` | Pre-generated PDF figures used by the manuscript |
| `session_info.txt` | R session information at submission-package check time |

## Quick Reproducibility Check

From the repository root:

```bash
Rscript --vanilla run_all.R
```

The check regenerates:

- matched-basis Monte Carlo tables from `data/mc_matched_summary.csv`;
- BiomJ head-to-head tables from `data/mc_headtohead_v2/summary.csv`;
- `fig_mc_g2.pdf`, `fig_gbsg_application.pdf`, and `fig_efficiency_vs_n.pdf`;
- `session_info.txt`.

The PBC table is included as a stored public-data output in
`results/tables/tab_pbc.tex`, with bootstrap data in
`data/pbc_fixed_model/bootstrap_bili.csv`. Re-running the PBC estimator fit is
not part of the default quick check because it requires the development
PMM-FP estimator implementation.

## Lean Formal Verification

The `lean/` directory contains all Lean 4 source files. To verify:

```bash
cd lean
lake build
```

Requirements: Lean 4 v4.26.0 and Mathlib v4.26.0, both specified in
`lean/lean-toolchain` and `lean/lakefile.lean`. The first build downloads the
Mathlib cache; later builds reuse it.

Stored audit evidence is in `lean/audit/lake_build_log.txt`. The theorem map in
`lean/audit/theorem_map.md` links manuscript claims to Lean files.

## Direct Script Entrypoints

Regenerate the two original submission figures:

```bash
Rscript --vanilla R/make_submission_figures.R results/figures
```

Regenerate matched-basis Monte Carlo tables:

```bash
Rscript --vanilla R/build_matched_tables.R data/mc_matched_summary.csv results/tables
```

Regenerate BiomJ head-to-head tables and the efficiency-vs-n figure:

```bash
Rscript --vanilla R/build_headtohead.R data/mc_headtohead_v2/summary.csv results/tables
```

Optionally rerun Lean during the full check:

```bash
PMM_FP_RUN_LEAN=1 Rscript --vanilla run_all.R
```

## Scope of Reproducibility

This repository is intentionally not a full end-to-end rerun bundle for the
complete Monte Carlo study. Full simulation reruns require the development
PMM-FP extension of `EstemPMM`, which is not bundled here. The stored summaries
replicate the manuscript tables and figures without rerunning the full grid.

The Lean layer formalises the signed-parity basis construction, algebraic
identities, variance-reduction coefficient, and conditional theorem structure.
It should not be read as a complete machine proof of all external statistical
regularity theory, such as the full M-estimator CLT.

## Public Data

- `mfp::GBSG`: public R package dataset used in the GBSG real-data section.
- `survival::pbc`: public R package dataset used as the second real-data check.
- Synthetic Monte Carlo summaries: generated from project scripts and archived
  here for reproducible table and figure generation.

## Not Included

| Item | Reason |
|------|--------|
| Hubin et al. fish-nutrition data | No public repository; manuscript makes no direct replication claim |
| Full PMM-FP Monte Carlo rerun scripts | Require the development PMM-FP estimator implementation |
| `pmm_fp()` extension | Not in the public CRAN release at the time of this supplement |

## Software Versions

- R 4.5.2 on macOS arm64 at package-preparation time
- Lean 4 v4.26.0, Mathlib v4.26.0
- R packages used in quick checks include base R graphics and, when available,
  `ggplot2` for `fig_efficiency_vs_n.pdf`

See `session_info.txt` for the full R session recorded by the latest quick
check.
