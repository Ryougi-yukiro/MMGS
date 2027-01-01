# Paired PEI and reaction norm validation

Run these commands from the root of the MMGS source tree. The scripts use the bundled data and base R, including the stats package. They need no installed MMGS package. Tested on Windows with R 4.6.1.

```sh
Rscript --vanilla inst/validation/run_tests.R
Rscript --vanilla inst/validation/compare.R
```

The first script checks the explicit interaction design against its kernel implementation, tests ID and weather ordering, perturbs held-out phenotypes and compares MMGP with MMPrdM. One warning about independent blocks on a held-out site is expected. The second runs the paired comparison, checks the two CSV files and writes individual predictions and selected windows to a temporary directory. To retain those objects, source the script interactively and inspect `out` and `bind("fits")`.

## Design

FTgdd has 237 lines, 1,462 markers and seven environments. Each training split selects one of DL, GDD, PTT, PTR and PTS using the highest squared correlation with training environment means over windows of at least seven days within the first 80 days. All models use the same split and selected window. The seed is 20270101.

- RN follows equations 1 and 2 of the [MMGS paper](https://doi.org/10.1093/hr/uhag035). It uses separate genomic REML fits for line intercepts and slopes when predicting new lines. For known lines in a new site, it uses their fitted response curves directly. The benchmark implements RN separately to control the splits and index selection.
- PEI_block uses independent environment blocks of [M, E_j M] as in equation 16, with a fixed intercept and environmental slope. A completely held-out site has no genetic covariance with training sites. Within each fit the prediction is constant there. Within-site accuracy is therefore recorded as NA, including for joint holdout where different folds can have different constants.
- PEI_shared_raw and PEI_shared_z are extensions sharing marker effects across sites. The latter standardizes the index using training environments. These are exploratory alternatives.

## Mean within-environment Pearson correlation

| Holdout | RN | PEI block | Shared raw | Shared standardized |
|---|---:|---:|---:|---:|
| G2, lines, 2 folds x 5 | 0.5103 | 0.5211 | 0.2770 | 0.5188 |
| G10, lines, 10 folds x 5 | 0.6037 | 0.6237 | 0.3542 | 0.5781 |
| E, leave one site out | 0.7239 | NA | 0.4801 | 0.7253 |
| GE2, lines and sites, 2 folds x 5 | 0.4840 | NA | 0.2553 | 0.4781 |

[Summary](summary.csv) and [per-repeat scores](repeats.csv) include site-specific correlations, pooled correlation and RMSE. Correlations use paired observations by line and site. For each repeat, the within-site metric averages correlations equally across sites. The pooled metrics use all observations in that repeat. Summary metrics average repeats. The repeated splits share observations and do not establish statistical significance. These checks cover the bundled example and linear BLUP solvers only.
