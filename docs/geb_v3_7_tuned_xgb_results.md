# GEB v3.7 — matched nested tuned XGB comparison

Source: [successful run 48387545827](https://github.com/ys30/Global-SDM-Model-Generalization/actions/runs/48387545827). Corrected historical nested outer results: 832 complete cells, 183 regional taxon units, six regions, matched model keys and train/test counts. 10,000 stratified paired taxon bootstrap replicates, seed 20261209. Region-balanced estimates.

| XGB tuned comparator | XGB AUC | Comparator AUC | Difference | Lower95 | Upper95 | Approx p | Holm p | LOO min | LOO max |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Ridge L tuned | .69087405 | .69614512 | -.00527107 | -.02144353 | .01295120 | .55324468 | 1 | -.01023995 | -.00176295 |
| Ridge L fixed | .69087405 | .69656727 | -.00569322 | -.01994489 | .00953383 | .45335466 | 1 | -.01199887 | -.00218113 |
| Ridge Q tuned | .69087405 | .69518113 | -.00430708 | -.02146625 | .01280175 | .62513749 | 1 | -.01011633 | .00074090 |

| Region | Taxa | Ridge L fixed | Ridge L tuned | Ridge Q fixed | Ridge Q tuned | XGB fixed | XGB tuned |
|---|---:|---:|---:|---:|---:|---:|---:|
| AWT |39|.69598498|.70417285|.69604132|.70285822|.69155861|.68136115|
| CAN |19|.66639840|.66636579|.67479514|.66989326|.65178891|.65082888|
| NSW |45|.72657436|.72288741|.73904100|.74108816|.71196352|.71154117|
| NZ |43|.67283446|.67909619|.67763255|.67393033|.69616517|.69866949|
| SA |8|.60758544|.59238033|.56797981|.57000471|.59491334|.58433179|
| SWI |29|.81002598|.81196816|.81492942|.81331212|.81892895|.81851181|

Suggested Results: On the 832 matched nested outer-fold cells (183 taxon units), tuned XGBoost had a region-balanced AUC of .69087 versus .69615 for tuned linear ridge (difference -.00527, descriptive 95% interval -.02144 to .01295). Neither this contrast nor comparisons with fixed linear ridge and tuned quadratic ridge retained exploratory Holm-adjusted support (all adjusted approximate p=1). These results do not establish equivalence or universal model superiority. The tested search spaces are finite and need not provide equal optimization opportunities. Differences versus fixed and tuned linear ridge remained negative in every single-region omission; comparison with tuned quadratic ridge could reverse. The tuned XGB point estimate was highest among the three tuned models in NZ and SWI only.

Limitations: post hoc family of three AUC contrasts, conditional fitted models, approximate centered bootstrap probabilities, unadjusted percentile intervals, fixed regions, overlapping training sets and shared sites not fully accounted for. Matched keys and train/test counts do not establish observation identity. No AP/Brier or equivalence claim. No full manuscript update claimed.
