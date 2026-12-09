# Nested eligibility audit — 2026-12-09

Source: [run 48131515128](https://github.com/ys30/Global-SDM-Model-Generalization/actions/runs/48131515128), all six job logs, head f13c0ff9a1c96ca2acf8f8d9e9223bc783c65228. Counts are region/group/taxon units, not necessarily globally unique species.

|Region|Raw units|Initial eligible|Eligible folds without fitting|Insufficient inner folds|Outer ineligible|Total folds|
|---|---:|---:|---:|---:|---:|---:|
|AWT|40|40|184|3|13|200|
|CAN|20|20|90|2|8|100|
|NSW|54|49|191|13|41|245|
|NZ|52|52|197|19|44|260|
|SA|30|14|34|8|28|70|
|SWI|30|30|136|4|10|150|
|Total|226|205|832|49|144|1025|

21 units failed initial prevalence criteria; 193 of 1025 candidate folds failed subsequent checks. SA has the lowest fold eligibility (34/70). These counts do not establish model fitting success or the taxon-level aggregation rule. Do not interpret 205−198 or 198−183 or 198−133 as verified nested attrition without matching exact region/group/species keys and experiment-specific inclusion criteria. The 832 eligible folds are not a count of taxa. Next: merge folds.csv and taxa.csv, reconcile with main, nested tuning and buffer paired-result keys; check duplicate keys, exact fold membership, and missing/nonfinite model results; retain exclusions by stage. No manuscript count change is authorized by this audit alone.
