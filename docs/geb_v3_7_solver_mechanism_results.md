# GEB v3.7 — targeted solver mechanism diagnostics

Source: [successful run 48380580409](https://github.com/ys30/Global-SDM-Model-Generalization/actions/runs/48380580409), based on merged metrics from run 48365908650. The targeted cohort comprises 112 cell-specification keys from 36 regional taxon units (42 linear, 70 quadratic). Accuracy requires finite successful prediction, BFGS reference code 0 and maximum absolute gradient <=1e-5, absolute AUC discrepancy <=0.01 and link RMSE <=0.1. All references passed the gate.

| Method | Attempts | Failures | Successful but inaccurate | Accurate | Max absolute AUC discrepancy among successful fits |
|---|---:|---:|---:|---:|---:|
| single_default |112|54|58|0|0.7874256891|
| single_tight |112|54|56|2|0.9927693420|
| explicit_standardization |112|53|57|2|0.8104845974|
| extended_budget |112|53|57|2|0.9927693420|
| two_point |112|24|14|74|0.9421221865|
| path_100 |112|0|0|112|0.0000271370|

The 54 failures in the full cohort were identical by cell-specification key for default and tight settings (intersection 54; symmetric difference 0). All had jerr=-1; median npasses 100001 and 1000001, respectively. All 58 default and 56 tight successful-but-inaccurate targeted fits had jerr=0; median npasses 734.5 and 1161. Extended budget failures had median npasses 2000001 (53 jerr=-1). Two-point failures had jerr=-2 (24). Relative to the 110 inaccurate or failed tight fits, path_100 recovered 110, two_point recovered 72, explicit standardization and extended budget recovered zero; none introduced a problem among the two accurate tight fits. The two-point method was accurate for 25/42 linear and 49/70 quadratic selected units.

Suggested Results wording: In a targeted diagnostic cohort of 112 problematic cell-specification units, explicit standardization and an extended iteration budget each returned accurate predictions for only two units. A two-point penalty path returned accurate predictions for 74 units, and the 100-point path for all 112. The default and tighter single-penalty configurations failed on the same 54 units (jerr=-1), while 58 and 56 additional fits, respectively, passed the solver success gate but exceeded at least one predictive discrepancy threshold. These comparisons support the importance of the tested penalty-path construction rather than attributing discrepancies solely to iteration limits or internal standardization.

Limitations: selected diagnostic subset, exploratory thresholds, dependent cells, fixed lambda and tested implementation. Path length and initialization are not isolated mechanistically; no definitive software defect, universal guarantee, or causal inference is established. Do not interpret targeted-cohort percentages as population failure rates. Distinguish the targeted maximum path AUC discrepancy (0.000027137) from full-cohort maximum (0.000178444). No full manuscript revision is claimed.
