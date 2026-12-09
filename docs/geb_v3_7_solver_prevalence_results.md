# GEB v3.7 — empirical solver replay prevalence results

Source: [run 48365908650](https://github.com/ys30/Global-SDM-Model-Generalization/actions/runs/48365908650), successful job log and archived outputs. 13 source artifacts, 5,616 rows, 1,760 cell-specification keys (880 cells × two specifications), 198 regional taxon units. Each of three main methods has 1,760 attempts. Each of three targeted alternatives has 112 attempts; these selected cases must not be pooled with the full cohort. BFGS references passed code=0 and maximum absolute gradient <=1e-5 in all primary method strata.

| Training prevalence | Attempts per method | Default failures | Tight failures | Path failures | Default successful AUC error >0.01 | Tight successful AUC error >0.01 | Path successful AUC error >0.01 |
|---|---:|---:|---:|---:|---:|---:|---:|
| <0.05 |616|41|41|0|47|47|0|
| 0.05–<0.10 |234|13|13|0|8|8|0|
| 0.10–<0.20 |360|0|0|0|2|1|0|
| >=0.20 |550|0|0|0|1|0|0|
| Total |1760|54|54|0|58|56|0|

Maximum absolute AUC error among successful fits: default 0.7874256890650339; tight 0.9927693420101227; path 0.0001784439685940109. These are observed maxima, not paired causal effects. All 54 failures per single-lambda configuration occur below 10% training prevalence; 0/1760 path failures. Failure counts do not establish identical failure keys. Among successful single-lambda fits, errors >0.01 occur in 58/1706 default and 56/1706 tight fits. Path 0/1760. The replay population comprises 880 eligible PA cells, not the 876 final matched benchmark cells or 832 nested cells; exact key overlap requires audit.

Suggested Results wording: Across 1,760 matched cell-specification units, both single-penalty configurations failed in 54 attempts, all with training prevalence below 0.10. Among successful fits, 58 default and 56 tighter-tolerance fits had absolute AUC discrepancies exceeding 0.01 relative to the quality-screened BFGS reference. The 100-point path configuration returned finite predictions in every attempt and its maximum absolute AUC discrepancy was 0.0001785. These descriptive results indicate that tighter numerical settings alone did not eliminate discrepancies in the tested implementation.

Limitations: exploratory prevalence bins, dependent folds/specifications, no causal effect of prevalence, training prevalence is not geographic rarity or conservation status, one replay package version and fixed target penalty. No general glmnet defect is established. Next: inspect jerr/npasses and alternative-method results among matched targeted cases, region/taxon sensitivity, and historical key identity before final manuscript claims.
