# Supporting Information — reconstructed v3.7

This supplement accompanies the reconstructed main text. Numbering below is new, not a claim of correspondence to the unavailable v3.6 tables. All values use the documented conditional populations.

## S1. Population and numerical diagnostics
Table S1: population accounting and regional attrition (CSV); Figure 1 displays the three independent designs. Solver replay diagnostics: 1,760 cell–specification keys, 112 targeted keys, 36 targeted regional taxon units. Full path 112/112 accurate on targeted keys, no base failures; single default and tight 54 failures each. See evidence/solver_prevalence and evidence/solver_mechanism for full diagnostics, thresholds and error codes.

## S2. Core PA and specification contrasts
Table S2: Table_core_evidence.csv (seven core plus five specification contrast definitions, two resampling designs where present). Intervals are descriptive; Holm families overlap and are adjusted separately. Missing deletion ranges are not zero. Fold, taxon and region aggregation is equal-weight at each level. Brier score is mean squared probability error; historical Brier skill ratio not carried forward because its reference definition is unverified.

## S3. Spatial filtering
Table S3: canonical_cross_distance.csv, 96 rows. Table S4: canonical_distance_intervals.csv, 72 rows. Table S5: historical_reconciliation.csv, 72 rows. Table S6: Table_buffer_regional_attrition.csv. Canonical tables replace duplicate presentations in this reconstructed supplement. The paired difference of 200 and 50 km uses common keys; do not subtract marginal confidence limits. The maximum historical point discrepancy was 4.86e−17. Figure 2 displays full and joint NZ/CAN omission scenarios.

## S4. Nested tuning
Table S7: Table_nested_direct.csv, three tuned-XGB contrasts. Nested population 183 taxon units, 832 matched cells; reconstructed eligibility agrees in counts, not established key identity. Historical tuning gains are reported in main text.

## S5. Auxiliary historical analyses
## Auxiliary methods and results retained for SI reconciliation (not main text)

### Historical 2.5. Presence-only validation and MaxEnt factorial design

PO and background data were used for training and PA surveys for evaluation. Exact-coordinate overlaps with PA evaluation locations were removed from training; focal PO coordinates were excluded from background. The MaxEnt implementation used maxnet (Phillips et al., 2017). Nine configurations included four MaxEnt feature sets (L, LQ, LQH, LQHPT), linear and quadratic logistic regression, their ridge-penalized counterparts, and shallow XGBoost. The main PO comparison used 197 common taxa. The MaxEnt sensitivity analysis crossed four feature sets with regularization multipliers 0.5, 1, 2 and 4, retaining 194 common taxa. MaxEnt was fitted with addsamplestobackground=FALSE and evaluated on clamped link scores. Logistic models used treatment-coded predictors and a 50-iteration limit; non-estimable coefficients were set to zero after convergence. Ridge used stable path fitting and link scores. XGBoost used depth 2, learning rate 0.05 and 100 rounds. Independent PA labels were used for evaluation, not parameter selection. Product and threshold features were added together in the LQHPT versus LQH contrast; their separate effects are not identified. All factorial configurations used clamped link scores and addsamplestobackground=FALSE. The full factorial comparison is exploratory; the best-performing configuration on this evaluation is not an unbiased tuned-model estimate. PO scores were not interpreted as calibrated occurrence probabilities.

### Historical 2.8. Novelty and performance heterogeneity

For each PA taxon–fold, geographic novelty was the median distance from test locations to their nearest training location in the local projection. Environmental novelty was the median nearest-neighbor Euclidean distance in training-standardized continuous predictor space, divided by the square root of the number of retained predictors. We also measured the proportion of test observations outside at least one training predictor range. Weighted regressions modeled the AUC difference between each non-linear-baseline configuration and the ordinary linear GLM using training size, training prevalence, geographic and environmental novelty, outside-range proportion, and region fixed effects. Training size was log-transformed, prevalence logit-transformed, and median distances log1p-transformed. Predictors were centered within regions and divided by their pooled weighted within-region standard deviations; weights balanced regions, taxa and folds within taxa. Leave-one-region-out refits retained the original standardized scale. These observational associations do not establish causality.

### Historical 2.9. Held-region model selection and uncertainty

Six fixed-penalty meta-regression strategies predicted model-minus-linear AUC from training size alone, size and prevalence, class counts, size/prevalence plus geographic novelty, size/prevalence plus environmental novelty, and their combined feature set. Training was restricted to five regions, and the sixth region was used for evaluation. The meta-regression penalty was fixed at 0.1 with an unpenalized intercept, weights normalized to sum to one, and equal region/taxon weights. Log training size, logit training prevalence, log class counts, log1p distances and untransformed outside-range fraction formed the specified feature sets. Feature scaling and range clipping were determined from training regions. Ties were resolved by first candidate order. Novelty uses unlabeled target covariates, so these are target-covariate-aware strategies rather than strictly inductive selectors. The selected configuration maximized predicted AUC difference. We evaluated realized selection performance against ordinary linear regression, fixed ridge linear (a strong post-hoc benchmark), a global configuration selected in training regions, and an unattainable test-outcome oracle. Prediction RMSE and MAE were calculated for the five non-reference configurations.

Paired descriptive intervals were obtained using 4,000 within-region taxon bootstrap resamples; all evaluated folds of a sampled taxon were retained for coefficient analyses. Region means were equally weighted. Leave-one-region-out effect summaries assessed sensitivity to individual regions. Because taxa can share survey sites and the experiments include multiple exploratory contrasts, these intervals are not confirmatory independent-site inference and were not adjusted for multiplicity. As a complementary sensitivity analysis, we resampled observed survey-group test blocks within each of 14 survey groups (4,000 replicates), keeping all taxon outcomes within a sampled block together. We recomputed taxon means over sampled folds, then regional and equally weighted overall means. We also deleted each of the 70 observed blocks in turn. This conditional analysis reused fitted-model scores, did not refit models, and allowed taxon coverage to vary.

### Historical 3.4. Independent PA evaluation and MaxEnt complexity

In the 197-taxon PO comparison, LQH MaxEnt achieved a mean AUC of 0.72498, compared with 0.69692 for L and 0.71435 for shallow XGBoost (historical auxiliary analysis). In the separate 194-taxon factorial experiment, LQH at multiplier 1 had the highest nominal mean (0.72746). Adding quadratic and hinge features improved average performance at all four multipliers. Adding product and threshold features together changed AUC by −0.00882 at multiplier 0.5 and +0.00090 at multiplier 4 (historical auxiliary analysis). The direct interaction relative to multiplier 1 was −0.00586 at 0.5 and +0.00385 at 4. These conditional results support an interaction between feature complexity and regularization, not a universal optimal MaxEnt specification.

### Historical 3.6. Environmental novelty and performance heterogeneity

The weighted within-region environmental-distance coefficients were −0.03861 for quadratic regression, −0.03297 for ridge quadratic, and −0.02342 for GAM, with descriptive intervals excluding zero and consistently negative leave-one-region-out coefficients. Geographic-distance intervals included zero for all five configurations. Full regression R-squared ranged from 0.0403 to 0.0778 (historical auxiliary analysis). Measured novelty and training characteristics explained only a limited fraction of observed relative-performance variability. The positive conditional coefficients for outside-range fraction in several models should not be interpreted as a beneficial causal effect of extrapolation.

### Historical 3.7. Limits of cross-region model selection

None of six selectors clearly exceeded the fixed ridge-linear benchmark (mean AUC 0.69210) under the descriptive interval criterion. The sample-size-only selector achieved 0.69537, whereas the combined novelty selector achieved 0.68484. The combined selector nevertheless had lower relative-performance prediction RMSE (0.15713 versus 0.16101). The oracle averaged 0.76573 (historical auxiliary analysis). These findings show a descriptive mismatch between prediction error and realized decision utility in the tested strategies, rather than proving that environmental information cannot improve model selection.


## References — working anchors, not final bibliography

- Norberg et al. (2019). A comprehensive evaluation of predictive performance of 33 species distribution models at species and community levels. https://doi.org/10.1002/ecm.1370
- Valavi et al. (2022). Predictive performance of presence-only species distribution models: a benchmark study with reproducible code. https://doi.org/10.1002/ecm.1486
- Helmstetter et al. (2021). Balancing transferability and complexity of species distribution models for rare species conservation. Diversity and Distributions, 27(1), 95–108. https://doi.org/10.1111/ddi.13174
- Rousseau, J. S., and Betts, M. G. (2022). Factors influencing transferability in species distribution models. Ecography, 2022, e06060. https://doi.org/10.1111/ecog.06060
- Elmachtoub, A. N., and Grigas, P. (2022). Smart “Predict, then Optimize”. Management Science 68(1), 9–26. https://doi.org/10.1287/mnsc.2020.3922
- glmnet reference manual, lambda argument. https://github.com/cran/glmnet/blob/master/man/glmnet.Rd (pin package version before submission)

- Elith et al. (2020). Presence-only and Presence-absence Data for Comparing Species Distribution Modeling Methods. https://doi.org/10.17161/bi.v15i2.13384
- Valavi et al. (2023). Flexible species distribution modelling methods perform well on spatially separated testing data. Global Ecology and Biogeography, 32(3), 369–383. https://doi.org/10.1111/geb.13639
- Roberts et al. (2017). Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. Ecography, 40, 913–929. https://doi.org/10.1111/ecog.02881
- Hijmans (2012). Cross-validation of species distribution models: removing spatial sorting bias and calibration with a null model. Ecology, 93, 679–688. https://doi.org/10.1890/11-0826.1
- Warren and Seifert (2011). Ecological niche modeling in Maxent: the importance of model complexity and the performance of model selection criteria. Ecological Applications, 21(2), 335–342. https://doi.org/10.1890/10-1171.1
- Mesgaran et al. (2014). Here be dragons: a tool for quantifying novelty due to covariate range and correlation change when projecting species distribution models. Diversity and Distributions, 20, 1147–1159. https://doi.org/10.1111/ddi.12209
- Friedman et al. (2010). Regularization Paths for Generalized Linear Models via Coordinate Descent. Journal of Statistical Software, 33(1), 1–22. https://doi.org/10.18637/jss.v033.i01
- Saito and Rehmsmeier (2015). The Precision-Recall Plot Is More Informative than the ROC Plot When Evaluating Binary Classifiers on Imbalanced Datasets. PLOS ONE, 10(3), e0118432. https://doi.org/10.1371/journal.pone.0118432
- Kass et al. (2025). Achieving higher standards in species distribution modeling by leveraging the diversity of available software. Ecography, 2025(2), e07346. https://doi.org/10.1111/ecog.07346

- Cawley, G. C., and Talbot, N. L. C. (2010). On over-fitting in model selection and subsequent selection bias in performance evaluation. Journal of Machine Learning Research, 11, 2079–2107. https://jmlr.org/papers/v11/cawley10a.html
- Varma, S., and Simon, R. (2006). Bias in error estimation when using cross-validation for model selection. BMC Bioinformatics, 7, 91. https://doi.org/10.1186/1471-2105-7-91
- Heinze, G., and Schemper, M. (2002). A solution to the problem of separation in logistic regression. Statistics in Medicine. https://doi.org/10.1002/sim.1047
- Valavi, R., Elith, J., Lahoz-Monfort, J. J., and Guillera-Arroita, G. (2019). blockCV: An R package for generating spatially or environmentally separated folds for k-fold cross-validation of species distribution models. Methods in Ecology and Evolution. https://doi.org/10.1111/2041-210X.13107
- Yates et al. (2018). Outstanding challenges in the transferability of ecological models. Trends in Ecology & Evolution. https://doi.org/10.1016/j.tree.2018.08.001
- Gneiting, T., and Raftery, A. E. (2007). Strictly proper scoring rules, prediction, and estimation. Journal of the American Statistical Association, 102(477), 359–378. https://doi.org/10.1198/016214506000001437

- Boulesteix, A.-L., Lauer, S., and Eugster, M. J. A. (2013). A plea for neutral comparison studies in computational sciences. PLOS ONE. https://pubmed.ncbi.nlm.nih.gov/23637855/
- Lobo, J. M., Jiménez-Valverde, A., and Real, R. (2008). AUC: a misleading measure of the performance of predictive distribution models. Global Ecology and Biogeography, 17, 145–151. https://doi.org/10.1111/j.1466-8238.2007.00358.x
- Guillera-Arroita et al. (2015). Is my species distribution model fit for purpose? Matching data and models to applications. Global Ecology and Biogeography, 24, 276–292. https://doi.org/10.1111/geb.12268
- Wenger, S. J., and Olden, J. D. (2012). Assessing transferability of ecological models: an underappreciated aspect of statistical validation. Methods in Ecology and Evolution, 3, 260–267. https://doi.org/10.1111/j.2041-210X.2011.00170.x
- Wilson, G., Bryan, J., Cranston, K., Kitzes, J., Nederbragt, L., and Teal, T. K. (2017). Good enough practices in scientific computing. PLOS Computational Biology, 13(6), e1005510. https://doi.org/10.1371/journal.pcbi.1005510

- Chen, T., and Guestrin, C. (2016). XGBoost: A scalable tree boosting system. Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining. https://doi.org/10.1145/2939672.2939785
- Wood, S. N. (2011). Fast stable restricted maximum likelihood and marginal likelihood estimation of semiparametric generalized linear models. Journal of the Royal Statistical Society: Series B, 73(1), 3–36. https://doi.org/10.1111/j.1467-9868.2010.00749.x
- Phillips et al. (2017). Opening the black box: an open-source release of Maxent. Ecography. https://doi.org/10.1111/ecog.03049
- Bates, D., Mächler, M., Bolker, B., and Walker, S. (2015). Fitting linear mixed-effects models using lme4. Journal of Statistical Software, 67(1), 1–48. https://doi.org/10.18637/jss.v067.i01
- Pebesma, E. (2018). Simple Features for R: Standardized Support for Spatial Vector Data. The R Journal. https://doi.org/10.32614/RJ-2018-009

