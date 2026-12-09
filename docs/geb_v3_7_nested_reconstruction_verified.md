# GEB v3.7 — nested eligibility reconstruction

Verified from run [48361637499](https://github.com/ys30/Global-SDM-Model-Generalization/actions/runs/48361637499), consuming six artifacts from run 48131515128. All assertions passed: 226 unique region/group/taxon keys, 205 initial eligible keys, 1,025 unique candidate outer cells, five per eligible key, and 832 eligible outer cells across 183 taxon keys. Histogram of eligible outer folds per initially eligible taxon: 0:22, 1:7, 2:0, 3:10, 4:35, 5:131. The counts match the frozen nested result; exact equality with historical fitted-result keys and row identities is not established by this run.

Primary PA and nested designs differ in random seed/block construction. The Dec 7 v3.6 review records the primary PA flow as 226 -> 205 -> 198 taxa and 1025 -> 880 -> 876 cells, already audited by keys. Nested eligibility follows 226 -> 205 -> 183 taxa and 1025 -> 832 cells, not 198 -> 183.

Buffer population clarification: frozen manuscript v0.17 reports 193 matched taxa for the 100-km experiment. The Dec 7 v3.6 review reports three distance-specific populations (194, 193, 157) and flags the common-support subset as count-proxy based. The previously mentioned 133 figure remains unverified; do not label it a contradiction or replace any distance-specific count without inspecting the actual v3.6 common-support table and key sets.

Suggested manuscript wording: 'The nested spatial design retained 183 of 205 initially eligible regional taxon units, each with at least one eligible outer fold; 832 of 1,025 candidate outer folds passed the data eligibility checks. This reconstruction reproduces the reported aggregate counts, but does not independently establish historical fitted-result or row identity.'

Next gates: compare historical fitted key sets; reconcile exact distance-specific and common-support buffer populations; sensitivity to taxa with one eligible outer fold if historical metrics are available. Do not conflate eligibility with actual fit success. No change to model estimates or manuscript version is claimed.
