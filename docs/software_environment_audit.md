# Software environment audit

Historical installation logs (representative jobs, not a full dependency lock):

- PA run 45854228239 job 140028267850: R 4.5.2, sf 1.1-3, xgboost 3.2.1.1, glmnet 5.2, mgcv 1.9-5.
- PO run 45951414868 job 140347903668: maxnet 0.1.4, glmnet 5.2, xgboost 3.2.1.1.
- Hierarchy run 46168980084 job 141052832530: lme4 2.1-0, sf 1.1-3, glmnet 5.2.
- Novelty run 46173862299 job 141068064650: RANN 2.6.3, sf 1.1-3.
- PA secondary run 46209310708 job 141179175600: sf 1.1-3, glmnet 5.2.
- disdat pinned commit 71b878e85ea02764386cfcdbff97816a8f18a8df.

All listed jobs used R 4.5.2. Transitive dependencies, all shards and system libraries remain to be audited; latest CRAN installation is not a lockfile.
