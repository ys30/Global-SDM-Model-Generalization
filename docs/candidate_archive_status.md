# Candidate archive status — 2026-12-01

Manuscript v0.17; frozen source commit 80c1b68c97f9ccd0a57c019af3d1a7b47bbd2f51.

## Verified outputs

| Output | Run | Artifact | Bytes | SHA-256 (outer GitHub artifact ZIP) |
|---|---|---|---|---|
| Figure review | 46739965360 | 15538266748 | 972829 | 348ad613b6fa629b85645ce82c988c607f6c63e0833d7101f1d6e5d7b2425408 |
| Candidate archive | 46741581980 | 15538571745 | 1770247 | 779cdd0b4eff36a7e49cf2f9cdd47536a3e210132c404b67bea4bdfa5fd505ea |

Both workflows completed successfully. The figure gate decoded and rendered 11 PNG/PDF pairs, checked resolution, nonblank content, page count, aspect ratio and PDF text, and produced a contact sheet. Human visual review has not been completed.

The candidate archive builder verified the eight original artifact ZIP digests and assembled 212 files, including 24 indexed supplemental tables, 11 figure pairs, 173 numerical checks and 10 synthetic environment checks. The outer GitHub artifact expires on 2027-03-01. Its digest is not the inner candidate ZIP digest.

## Download

- https://github.com/ys30/Global-SDM-Model-Generalization/actions/runs/46741581980/artifacts/15538571745
- https://github.com/ys30/Global-SDM-Model-Generalization/actions/runs/46739965360/artifacts/15538266748

## Remaining before publication

- Visually inspect the actual figures and reconcile figure captions and estimands.
- Finish bibliographic metadata, software and data citations, and in-text claim checks.
- Preserve intermediate inputs needed to rerun downstream summaries after artifact expiration; distinguish historical failed/alternative results from the final analysis.
- Obtain author, funding, competing-interest, AI-use, and license confirmation.
- Build final archive with updated manuscript and verification records; obtain permanent DOI only after author approval.

No final release or independent ecological rerun is claimed. The candidate evidence archive is not a complete standalone reproduction package.
