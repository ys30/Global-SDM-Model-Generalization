# Global SDM Model Generalization — Phase II

**Reliability of species distribution model benchmarks: numerical implementation, evaluation design, and spatial generalization**

A six-region computational ecology benchmark investigating when algorithm comparisons are reliable, rather than seeking a universal winning model. This is a separate research phase from the [New South Wales Phase I case study](https://github.com/ys30/Ecological-SDM-XGBoost).

**Status:** Pre-submission research; manuscript prepared for Global Ecology and Biogeography (GEB). No journal acceptance or permanent DOI is claimed.

[Portfolio case study — Phase II](https://ys30.github.io/projects/ecological-sdm-xgboost.html#phase-ii)

## Benchmark at a glance

| Scope | Evaluation population |
|---|---:|
| Benchmark regions | 6 |
| Candidate taxa | 226 |
| Matched presence–absence (PA) benchmark | 198 taxa; 876 taxon–fold cells |
| Nested tuning replay | 183 taxa; 832 common outer cells |
| Presence-only (PO) comparison | 197 taxa |
| Matched buffer experiment | 193 taxa |
| MaxEnt factorial | 194 taxa; 16 configurations |
| Partial-pooling pilot | 112 taxa; 3 regions |
| Cross-version numerical audit | 21,120 attempted fits |

Regions: Australian Wet Tropics, Ontario (Canada), New South Wales, New Zealand, South Africa and Switzerland. PA and PO evaluations have distinct matched populations. Taxon–fold cells and fits are not independent species or replicated experiments.

## Main findings

### 1. Model rankings depend on the evaluation target

In the matched PA benchmark, linear ridge logistic regression achieved a higher region-balanced mean ROC AUC than shallow XGBoost (0.69210 vs 0.67811); XGBoost achieved lower Brier score (0.10377 vs 0.10676). The direct average-precision difference remained unresolved.

| XGBoost minus linear ridge | Paired mean | Descriptive 95% interval |
|---|---:|---:|
| ROC AUC | −0.01400 | [−0.02803, −0.00054] |
| Average precision | +0.00373 | [−0.00996, +0.01702] |
| Brier score | −0.00299 | [−0.00559, −0.00066] |

Lower Brier score is favorable for squared probability error on observed PA outcomes; it does not independently demonstrate calibration or latent occupancy accuracy.

### 2. Numerical implementation can change tuning conclusions

| Configuration | Original tuning gain (ΔAUC) | Stable path replay (ΔAUC) |
|---|---:|---:|
| Linear ridge | +0.01510 | −0.00042 |
| Quadratic ridge | +0.02396 | +0.00011 |
| XGBoost | −0.00335 | −0.00335 |

The 21,120-fit audit compared glmnet 4.1-8 and 5.2, two logistic specifications and six solver configurations. All 14,080 tested path fits succeeded; the maximum absolute AUC discrepancy relative to the independent BFGS reference was 0.000178444 for the tested paths. This does not establish a general package defect or guarantee every penalty is reliable.

![Original manuscript supplementary Figure S2: success fractions and maximum absolute AUC discrepancy by solver configuration](docs/figures/frozen/FigS2.png)

*Frozen manuscript Figure S2: numerical audit. Source: Supplement V3, run 46453185203.*

### 3. Complexity and regularization interact

Across the matched PA benchmark, adding quadratic terms reduced AUC by 0.03129 without regularization; the paired complexity-by-regularization interaction was +0.02523 (descriptive 95% taxon-resampling interval 0.00851–0.04249). Its point estimate was positive in all six regions, not evidence of significance in each region.

![Original manuscript supplementary Figure S3: paired specification contrasts](docs/figures/frozen/FigS3.png)

*Frozen manuscript Figure S3: taxon and test-block resampling sensitivity; exploratory conditional intervals.*

### 4. Spatial validation and partial pooling

![Original manuscript Figure 4: matched buffer mechanism contrasts](docs/figures/frozen/fig04_buffer_mechanisms.png)

*Frozen manuscript Figure 4: sample-size-matched downsampling versus 100-km buffering; 193 taxa. These are descriptive decompositions, not causal distance effects.*

![Original manuscript Figure 6: partial-pooling contrasts](docs/figures/frozen/fig06_hierarchical.png)

*Frozen manuscript Figure 6: three-region pilot, 112 taxa. Random slopes improved on random intercepts (+0.08917 AUC) but remained below independent ridge (−0.05733).*

### 5. Prediction accuracy is not decision utility

Environmental novelty was negatively associated with relative AUC for several nonlinear configurations, but measured features explained only about 4–8% of variability. In six held-region selection tasks, no tested selector clearly exceeded the strong fixed linear ridge comparator under the descriptive interval criterion.

The combined selector reduced relative-performance prediction RMSE (0.15713 vs 0.16101 for size only), yet realized lower selected-model AUC (0.68484 vs 0.69537). The fixed ridge comparator was identified post hoc; a separate training-region baseline is also evaluated.

## Research workflow and reproducibility

- Train-only preprocessing, spatially grouped validation, common eligible evaluation cells and region-balanced metrics.
- Matched PA and PO evaluation, nested tuning, continuation-path solver replay, independent BFGS diagnostics, buffer/downsampling and MaxEnt factorial contrasts.
- Taxon resampling and complementary shared-test-block sensitivity; intervals are exploratory and unadjusted. Training overlap and other dependence remain limitations.
- [Model configurations](docs/model_configuration_provenance.md) · [Historical package evidence](docs/historical_package_evidence.csv) · [Core package pins](docs/core_package_pins.csv)
- [Candidate archive status](docs/candidate_archive_status.md) · [Frozen artifact manifest](docs/frozen_artifact_manifest.json)

Quality control: 173 programmed numerical checks passed (including overlapping claims), 10/10 synthetic environment smoke tests passed, 24 indexed supplementary tables and 11 PNG/PDF figure pairs passed automated integrity checks. These checks do not constitute an independent full benchmark rerun.

## Data and publication notes

Public disdat benchmark, pinned commit `71b878e85ea02764386cfcdbff97816a8f18a8df`; Elith et al. (2020), [DOI: 10.17161/bi.v15i2.13384](https://doi.org/10.17161/bi.v15i2.13384). The resource is an established benchmark, not newly collected global data. Raw-data redistribution requires checking original terms.

The displayed figure assets are the frozen manuscript originals from the archived analysis, not the later local GEB restyling. External NEON validation and exact Phase I replication remain outstanding. No universal algorithm superiority, causal effects, or prospective deployment is claimed.
