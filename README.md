# PMM-FP code supplement

Programs, data and stored simulation output for

> S. Zabolotnii, "Moment-based efficient estimation and model building for fractional
> polynomial regression with skewed errors", Biometrical Journal, manuscript 2393115
> (first revision). Preprint: arXiv:2605.16846.

The files are those of the Supplementary Information archive of the revision, without the
LaTeX sources of the manuscript. Every table, the figure and every number quoted in the
paper and in its supplement is written by the scripts here; nothing is typed by hand.

## Reproduce

From the top directory, with R 4.5 or 4.6 and the packages `mfp`, `MASS`, `nlme` and `survival`:

```sh
sh revision/biomj_r1/make_outputs_r1.sh                        # from the stored replicates
PMMFP_CORES=8 sh revision/biomj_r1/make_outputs_r1.sh          # the same on 8 cores
sh revision/biomj_r1/run_all_r1.sh 8                           # everything from scratch
PMMFP_CORES=8 Rscript --vanilla R/r1/spot_check.R              # spot check of stored replicates
sh revision/biomj_r1/run_seed_check.sh 8                       # the studies with other seeds
```

The first command takes about twenty minutes on one core. The replicates of Study 1
(43 MB) are not stored; the script recomputes them first from their seeds, and they are
identical to the ones the paper used. It then writes the generated tables and macros into
`paper/biomj/` and Figure 1 into `paper/figs/`. Running from scratch takes about five and
a half hours on 8 cores.

The tables of the paper are also in `results/r1/tables/` as CSV files under their numbers.
Contents, software versions, run times and the map from each table of the paper to its
script are in [`revision/biomj_r1/README.md`](revision/biomj_r1/README.md). That README
also gives the commands that build the manuscript; they need the LaTeX sources, which are
not in this repository.

## Versions

| Tag | Content |
|---|---|
| `v1.1.0` | This content: the first revision (December 2026), archived on Zenodo |
| `v1.0.0` | The same programs and results without Table S5 (F1 and exact recovery in Study 3) |
| `r1` | The same programs and results before the numbered tables, the spot check and the other-seed runs were added (November 2026) |
| `r0` | The supplement of the first submission and of arXiv:2605.16846v3 (Lean 4 files, stored summaries, the censored examples) |

## Licence

The code is under the MIT licence (`LICENSE`). The data keep the terms of their sources,
listed in `data/r1/SOURCE.md`: the Abalone data are under CC BY 4.0 (UCI Machine Learning
Repository, DOI 10.24432/C55C7W); the prostate-specific antigen data are a copy of the
file distributed with Hastie, Tibshirani and Friedman, *The Elements of Statistical
Learning*, whose source page states no licence.
