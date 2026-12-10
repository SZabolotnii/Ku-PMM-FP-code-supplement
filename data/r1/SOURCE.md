# Data used in revision R1

Downloaded 2026-11-19. Files are unmodified copies; checksums are SHA-256.

| File | Source | SHA-256 |
|---|---|---|
| `abalone/abalone.data`, `abalone/abalone.names` | UCI Machine Learning Repository, Abalone (Nash, Sellers, Talbot, Cawthorn and Ford, 1994), `https://archive.ics.uci.edu/static/public/1/abalone.zip`, DOI 10.24432/C55C7W, licence CC BY 4.0 | `de37cdcdcaaa50c309d514f248f7c2302a5f1f88c168905eba23fe2fbc78449f` (`abalone.data`) |
| `prostate/prostate.data` | Stamey et al. (1989) prostate-specific antigen data as distributed with Hastie, Tibshirani and Friedman, *The Elements of Statistical Learning*, `https://hastie.su.domains/ElemStatLearn/datasets/prostate.data`. The file holds log-transformed PSA, cancer volume and prostate weight; the scripts exponentiate them. The source page states no redistribution terms. | `65e3c8581c1a140aa4ad27d857df18e024d3ea7560f6a653417740e783daad71` |

Data taken from R packages, not stored here: `mfp::bodyfat` (Johnson 1996; mfp
1.5.5.1) and `MASS::Boston` (Harrison and Rubinfeld 1978).

The Abalone file has two records with height 0; the scripts drop them
(n = 4175).

## Variables

**Abalone** (4177 rows, no header; the full description is in `abalone/abalone.names`):
sex (M, F, I = infant); length, diameter and height of the shell in mm; whole, shucked,
viscera and shell weight in g (lengths and weights divided by 200 by the donors); rings,
the outcome, a count from which the age is derived.

**Prostate-specific antigen** (97 men; description at
`https://hastie.su.domains/ElemStatLearn/datasets/prostate.info.txt`): lcavol, log cancer
volume; lweight, log prostate weight; age in years; lbph, log amount of benign prostatic
hyperplasia; svi, seminal vesicle invasion (0/1); lcp, log capsular penetration; gleason,
Gleason score; pgg45, percentage of Gleason scores 4 or 5; lpsa, log prostate-specific
antigen; train, the training-set indicator of the book, not used. The outcome is
exp(lpsa); the covariates used are exp(lcavol), exp(lweight), age and svi.

**Data in R packages**: the variables are described in the help pages
`help("bodyfat", package = "mfp")`, `help("GBSG", package = "mfp")`,
`help("Boston", package = "MASS")` and `help("pbc", package = "survival")`. The packages
are distributed under GPL (mfp: GPL >= 2; MASS: GPL-2 or GPL-3) and LGPL >= 2 (survival).
