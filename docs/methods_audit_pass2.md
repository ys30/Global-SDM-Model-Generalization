# Methods audit pass 2
Sources: 30_buffer_recovery.R, 43_hierarchical_slopes.R, 41_maxnet_sensitivity.R, 46_selection_novelty.R.
- Buffer distances computed against original test locations before category support restriction. Full arm excludes zero distances; 100 km arm excludes <=100 km. Three stratified random draws match positive and negative counts; unsupported arms skipped. Five models only.
- Hierarchical PCA fitted on training long table, not unique sites; nAGQ=1, bobyqa maxfun=100000, independent intercept and two PC slopes; predictions conditional on estimated taxon effects.
- MaxEnt LQHPT adds product and threshold jointly, not separable; 16 configurations are descriptive independent-PA evaluation, not unbiased selection.
- Selector normalized weights, unpenalized intercept, fixed 0.1 penalty; train-region scaling and clipping, first-order tie resolution. Target unlabeled covariates are used and evaluation conditional on common eligible cells.
- Remaining: exact software versions, novelty feature generation and coefficient weighting audit, shared-site sensitivity, reference verification.