# Methods audit pass 1
Sources: scripts/20_corrected_shard.R, 28_nested_path.R, 34_po_revised.R, ridge_path.R.
- PA outer blocks use deterministic group seed 20261125 + region index*100 + group index; nested uses script-level seed instead. Do not claim identical folds across experiments.
- Nested inner folds reuse four remaining spatial blocks; common eligibility across ten candidates; first maximum tie rule.
- PA XGB full row/column sampling; GAM continuous smooth only when >=4 distinct training values; GLM maxit 50.
- PO MaxEnt clamped link, no automatic addition of presence samples to background; ordinary GLM aliased coefficients replaced with zero after convergence; ridge link scoring, PA probability scoring.
- Primary PA metrics use probability scores; PO AUC/AP are not calibrated probability metrics.
- Package versions and the exact recovered shard provenance still require session record audit.
- Next: inspect buffer, hierarchy, novelty and selector scripts; verify original nested row identities if possible.
