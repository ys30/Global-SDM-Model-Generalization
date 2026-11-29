# Preliminary literature and novelty audit — 2026-11-28

This is a targeted literature scan, not a systematic review. No priority or first-ever claims are warranted.

## Closest prior work

| Reference | Established contribution | Implication for Study II |
|---|---|---|
| Valavi et al. (2022), https://doi.org/10.1002/ecm.1486 | PO benchmark on 225 species using the same global data resource | Six-region coverage and algorithm comparison are not novelty. |
| Hijmans (2012), https://pubmed.ncbi.nlm.nih.gov/22624221/ | Spatial sorting bias on 226 species from six regions | Do not claim first spatial audit of this resource; class-specific spatial sorting remains a distinct issue. |
| Warren & Seifert (2011), https://doi.org/10.1890/10-1171.1 | MaxEnt complexity and selection | Factorial results are quantitative extensions. |
| https://doi.org/10.1111/ddi.13211 | Predictor complexity and MaxEnt transferability | Feature complexity is established. |
| https://doi.org/10.1002/ece3.5555 | Collinearity shift and environmental novelty | Novelty is not a new explanatory construct. |
| Norberg et al. (2019), https://doi.org/10.1002/ecm.1370 | 33 SDMs; species-specific AUC averaged across species | Macro AUC is established; focus on decomposition and prevalence baseline. |
| Wenger & Olden (2012), https://doi.org/10.1111/j.2041-210X.2011.00170.x | Transferability and complexity | Spatial transfer is established. |
| https://doi.org/10.1016/j.ecoinf.2025.103521 | Spatial and spatiotemporal validation | Random versus spatial CV is supporting context. |
| https://doi.org/10.1002/ecog.08112 | Small-sample SDMs and independent PA performance | Review direct overlap with small-sample and selection analyses. |
| https://pubmed.ncbi.nlm.nih.gov/42741164/ | Interaction effects do not consistently improve transferability | Recent directly relevant evidence; distinguish product/threshold bundle and explicit regularization contrast. |
| https://github.com/cran/glmnet/blob/master/man/glmnet.Rd | Documentation advises decreasing lambda sequence instead of single value | Do not claim discovery of warm starts; quantify downstream benchmark sensitivity. |
| https://doi.org/10.1111/ddi.13030 | Sample size, prevalence, specialization and evaluation artifacts | Avoid claiming first explanatory regression of SDM performance. |

## Candidate contribution hierarchy

1. Numerical reliability: paired single-lambda/path/BFGS audit, downstream apparent tuning gains and rankings. Package behavior is known; magnitude and ecological interpretation are the contribution candidates.
2. Evaluation estimand: within-fold species AUC versus pooled AUC, cross-species pair decomposition and prevalence-only baseline. Cross-pair proportion is not proportion of skill.
3. Conditional generalization: matched buffer versus class-count downsampling; MaxEnt feature-by-regularization contrasts; partial pooling pilot.
4. Decision utility: held-region meta-selection against fixed ridge and training-region global baselines, oracle regret and prediction-error/selection-utility disconnect. Exploratory six-region results; no claim of universal impossibility.

## Guardrails

- Same public benchmark resource as prior work, not a newly collected independent global dataset.
- PO-to-PA independent survey evaluation is not NEON external dataset validation.
- Within-region observational regression does not identify causal effects.
- Conditional species bootstrap cannot fully resolve shared survey-site dependence; unadjusted multiple contrasts are exploratory.
- Corrected PA ridge AUC is authoritative; AP/Brier in mixed replay output are not yet corrected.
- Study I exact replication archive not yet recovered.
- The 125-row output of run 46189502340 is invalid due to vector indexing; use only the corrected 25-row output after verified success.
- Full bibliographic metadata, wider search, forward/backward citation tracking and direct comparisons are still required.
