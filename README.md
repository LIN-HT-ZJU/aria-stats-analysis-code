# Statistical analysis code

R scripts for:

**Cerebral Amyloid Angiopathy-Related Imaging Markers Predict ARIA During Lecanemab Treatment**

## Data availability

The statistical analysis code for this study is available in this repository.

## Input data

Place the input files in `data/`:

- `data/data.csv`: participant-level dataset
- `data/data_discrete.csv`: person-period survival dataset

See `DATA_DICTIONARY.md`. Each script stops with an error if its input file is missing.

## Scripts

| Script | Analysis |
|---|---|
| `1-ARIAmodels_FirthReg.R` | Firth and MLE logistic regression for ARIA; VIF printed to console |
| `2-Prediction_Firth_b1000_optcorr.R` | Prediction models, 1,000 bootstrap optimism correction (AUC, Brier, calibration), DeLong tests |
| `3-discrete.R` | Discrete-time survival (complementary log-log, cluster-robust covariance) |
| `4-linearReg.R` | Linear regression for absolute and percentage SUVR change |
