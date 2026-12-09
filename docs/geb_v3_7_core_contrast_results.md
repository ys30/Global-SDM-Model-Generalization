# GEB v3.7 — core contrast evidence

Source: successful [run 48386850793](https://github.com/ys30/Global-SDM-Model-Generalization/actions/runs/48386850793). Frozen PA and selection artifacts; 198 regional taxon units, 876 matched cells, 70 observed survey-group test blocks. 10,000 draws per design; seed 20261209. Region-balanced estimates, shared draws across seven contrasts; Holm within each design separately. Null-centered bootstrap probabilities are approximate and exploratory, not confirmatory.

| Contrast | Estimate | Taxon 95% descriptive interval | Taxon approximate p | Taxon Holm p | Block 95% descriptive interval | Block approximate p | Block Holm p |
|---|---:|---|---:|---:|---|---:|---:|
| Ridge L-L AUC | .01422642 | [.00186172,.02721088] | .02599740 | .12998700 | [.00620976,.02600069] | .00949905 | .05699430 |
| Q-L AUC | -.03128846 | [-.05198292,-.01291790] | .00199980 | .01399860 | [-.04153646,-.01512074] | .00049995 | .00349965 |
| XGB-Ridge L AUC | -.01399727 | [-.02755510,-.00040022] | .04339566 | .17358264 | [-.02458597,-.00176069] | .01879812 | .09399060 |
| XGB-Ridge L AP | .00372582 | [-.00949027,.01745355] | .59164084 | .59164084 | [-.00597932,.01110374] | .41495850 | .41495850 |
| XGB-Ridge L Brier | -.00298823 | [-.00549645,-.00063229] | .01609839 | .09659034 | [-.00541042,-.00036715] | .02239776 | .09399060 |
| M1 size selector gain | .00326474 | [-.00168677,.00833331] | .19488051 | .58464154 | [-.00029998,.00603183] | .05269473 | .15808419 |
| M6 combined selector gain | -.00725878 | [-.01976832,.00350164] | .22267773 | .58464154 | [-.01777268,.00243103] | .17138286 | .34276572 |

Four of seven descriptive intervals exclude zero in each design; only Q-L passes exploratory Holm in both. Ridge L versus linear and XGB versus Ridge L AUC and Brier contrasts are descriptive/supportive, not established superiority. AP and selector gains remain unresolved; absence of adjusted support is not equivalence. The fixed ridge comparator and contrast family are post hoc. These are fixed-configuration comparisons; tuned XGB versus ridge remains outstanding. Neither resampling design fully captures shared sites across groups or overlapping training sets. Block bootstrap can change taxon coverage.

Suggested Results wording: Across the seven post hoc core contrasts, the unpenalized quadratic-minus-linear AUC difference (-.03129) retained support under both exploratory Holm-adjusted taxon and shared-test-block bootstrap probabilities (.0140 and .0035). The fixed linear ridge and shallow XGBoost configurations differed descriptively in ROC AUC and Brier score, but neither direct contrast retained adjusted support. Average precision and held-region selector gains remained unresolved. These conditional comparisons do not establish algorithmic equivalence or universal superiority.

Next gates: compare tuned XGB with ridge on the same nested keys; audit specification-interaction contrast family separately; integrate exact current v3.6 source, not the older frozen v0.17 manuscript. No complete manuscript revision claimed.
