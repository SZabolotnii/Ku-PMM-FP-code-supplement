# Data Manifest

## Included or Regenerable

| Item | Path or Source | Status |
|---|---|---|
| Matched-basis Monte Carlo summary | `data/mc_matched_summary.csv` | stored output, 1000-rep public supplement summary |
| BiomJ head-to-head Monte Carlo summary | `data/mc_headtohead_v2/summary.csv` | stored output |
| GBSG data source | `mfp::GBSG` | public R package data |
| GBSG analysis outputs | `data/gbsg_20260512/`, `data/gbsg_20260522/`, `results/tables/` | stored public-data outputs |
| PBC data source | `survival::pbc` | public R package data |
| PBC bootstrap output | `data/pbc_fixed_model/bootstrap_bili.csv` | stored public-data output |
| Lean source | `lean/` | local source |
| Lean build audit | `lean/audit/lake_build_log.txt` | stored build evidence |

## Not Included

| Item | Reason |
|---|---|
| Hubin et al. fish-nutrition data | no public repository URL is available; manuscript makes no direct replication claim |
| Full Monte Carlo rerun output | too large/slow for the public quick-check bundle and requires development PMM-FP estimator code |
| Development `pmm_fp()` implementation | not in the public CRAN release at the time of this supplement |

## Submission Rule

No manuscript result may depend on private data unless the corresponding data
access statement is added before submission.
