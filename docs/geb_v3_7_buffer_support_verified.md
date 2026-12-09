# GEB v3.7 — verified buffer common-support population

Source: [successful run 48383988332](https://github.com/ys30/Global-SDM-Model-Generalization/actions/runs/48383988332), reading the frozen buffer reproducibility archive (47469779645). Exact region/group/species/fold/model result keys were audited; observation identity is not established.

| Population | Taxon units | Cells |
|---|---:|---:|
| 50 km |194|837|
| 100 km |193|760|
| 200 km |157|507|
| Intersection of all distance keys |153|489|
| Common support proxy |133|426|

| Region | Shared cells | Retained cells | Shared taxa | Retained taxa |
|---|---:|---:|---:|---:|
| AWT |81|81|32|32|
| CAN |90|90|20|20|
| NSW |77|16|34|14|
| NZ |185|185|42|42|
| SA |42|40|12|12|
| SWI |14|14|13|13|

63 cells excluded: 41 with full-arm AUC and test-count mismatch, 20 with full-arm AUC, test-count and test-presence mismatch, 2 with full-arm AUC mismatch alone. NSW accounts for 61/63 excluded cells, SA for 2/63. This is selective support attrition, not proof of a particular underlying cause. Full-arm AUC and count agreement cannot establish original observation identity; use 'common-support proxy' throughout. Regional sensitivity output was generated but its numerical contrasts have not yet been inspected.

Suggested Methods: Distance-specific matched populations comprised 194, 193 and 157 regional taxon units at 50, 100 and 200 km, respectively. Of 489 cell keys present at every distance, 426 (133 taxon units) satisfied the common-support proxy based on full-arm train/test counts, presence counts and AUC agreement. This subset was used for cross-distance comparisons. These proxy checks did not establish observation-level identity.

Suggested limitation: Support filtering disproportionately removed NSW cells (61 of 63 excluded cells), so the cross-distance analysis pertains to a selectively retained population and should not be generalized to all benchmark taxa or regions. The cause of the discrepancies requires provenance investigation.

Next gates: inspect regional_sensitivity.csv, including NZ/CAN exclusions and NSW attrition; assess the historical preprocessing differences responsible for full-arm mismatch; use matched taxon-level resampling for cross-distance contrasts. No change to manuscript or effect estimates is claimed.
