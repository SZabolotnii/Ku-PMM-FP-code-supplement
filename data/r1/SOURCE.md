# Data used in revision R1

Downloaded 2026-11-19. Files are unmodified copies; checksums are SHA-256.

| File | Source | SHA-256 |
|---|---|---|
| `abalone/abalone.data`, `abalone/abalone.names` | UCI Machine Learning Repository, Abalone (Nash, Sellers, Talbot, Cawthorn and Ford, 1994), `https://archive.ics.uci.edu/static/public/1/abalone.zip`, DOI 10.24432/C55C7W, licence CC BY 4.0 | `de37cdcdcaaa50c309d514f248f7c2302a5f1f88c168905eba23fe2fbc78449f` (`abalone.data`) |
| `prostate/prostate.data` | Stamey et al. (1989) prostate-specific antigen data as distributed with Hastie, Tibshirani and Friedman, *The Elements of Statistical Learning*, `https://hastie.su.domains/ElemStatLearn/datasets/prostate.data`. The file holds log-transformed PSA, cancer volume and prostate weight; the scripts exponentiate them. Redistribution terms are not stated on the source page: check before the file goes into the journal's Supplementary Information, or have the script download it. | `65e3c8581c1a140aa4ad27d857df18e024d3ea7560f6a653417740e783daad71` |

Data taken from R packages, not stored here: `mfp::bodyfat` (Johnson 1996; mfp
1.5.5.1) and `MASS::Boston` (Harrison and Rubinfeld 1978).

The Abalone file has two records with height 0; the scripts drop them
(n = 4175).
