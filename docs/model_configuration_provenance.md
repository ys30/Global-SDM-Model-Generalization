# Model configuration and reproducibility provenance

Source audit, 2026-12-01. Manuscript v0.15. Frozen numerical results are unchanged.

| Module | Explicit settings | Source |
|---|---|---|
| Primary PA GLM | binomial, maxit=50; quadratic terms for continuous predictors | scripts/20_corrected_shard.R |
| Primary PA XGBoost | binary:logistic, depth=2, eta=.05, nthread=1, subsample=1, colsample_bytree=1, 100 rounds | scripts/20_corrected_shard.R |
| GAM | binomial, REML, select=TRUE; low-rank cubic spline k=4 per manuscript | scripts/20_corrected_shard.R |
| Historical ridge | alpha=0, lambda=.01, standardize=TRUE; single-value implementation is historical, not final baseline | scripts/20_corrected_shard.R |
| Stable ridge | alpha=0, standardize=TRUE, thresh=1e-12, maxit=1000000; decreasing grid of 100 log-spaced values from max(1,lambda) to min(1e-5,lambda), plus exact target, unique and sorted | scripts/ridge_path.R; scripts/50_pa_secondary.R |
| Nested tuning | ridge .001/.01/.1 per specification; XGB depth 2/4 and rounds 100/250 per manuscript; seed 20261125 | scripts/28_nested_path.R |
| PO MaxEnt | regmult=1, addsamplestobackground=FALSE; clamped link evaluation per manuscript | scripts/34_po_revised.R |
| MaxEnt factorial | feature and multiplier grid; addsamplestobackground=FALSE | scripts/41_maxnet_sensitivity.R |
| Hierarchical | binomial glmer, bobyqa, maxfun=100000, nAGQ=1 | scripts/43_hierarchical_slopes.R |
| Version audit | fixed target .01; default or tight single fit and continuation paths; BFGS maxit=2000, reltol=1e-12 | scripts/58_ridge_version.R |

## Environment

- R 4.5.2 explicitly configured in inspected workflow files.
- disdat source: rspatial/disdat commit 71b878e85ea02764386cfcdbff97816a8f18a8df.
- Historical workflows install sf, xgboost, glmnet, mgcv, maxnet or lme4 as required, generally without package version pins.
- Dedicated ridge version audit installs and asserts the requested glmnet version (4.1-8 or 5.2).
- Exact historical package and system-library versions must be recovered from historical logs or session records; a newly generated lockfile cannot establish the historical environment.
- Primary group fold seed: 20261125 + 100 * region index + group index (R one-based indexing). Nested script seed: 20261125. Do not conflate designs.
- Frozen supplement run 46453185203; numerical audit runs 46698043651, 46703161323, 46707097415.

## Remaining checks

Inspect historical package installation logs; record run-specific versions with evidence or mark unknown. Confirm all model defaults and auxiliary modules against their source. Preserve distinction between explicit parameters, manuscript-derived settings, and implicit package defaults. No claim of bitwise reproducibility or completed historical environment reconstruction.
