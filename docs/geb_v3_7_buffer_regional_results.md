# GEB v3.7 — cross-distance regional sensitivity

Source: [run 48385040063](https://github.com/ys30/Global-SDM-Model-Generalization/actions/runs/48385040063), successful job log. Common-support proxy: 133 taxon units, 426 cells, six regions. All entries are 200-minus-50 km changes in paired model AUC response, averaged within taxon then region, then equally across retained regions.

| Contrast | Component | All | Omit NZ | Omit CAN | Omit NZ and CAN | Min single omission | Max single omission |
|---|---|---:|---:|---:|---:|---:|---:|
| Ridge L - L | Size | .01043857 | .01256846 | .01148181 | .01440499 | .00511108 | .01256846 |
| Ridge L - L | Spatial | .01656428 | .01742691 | .01996758 | .02189668 | .00707558 | .01996758 |
| Ridge L - L | Total | .02700285 | .02999537 | .03144939 | .03630167 | .01594621 | .03240342 |
| Ridge Q - Q | Size | .02238019 | .02600546 | .02453913 | .02961045 | .00817227 | .02685623 |
| Ridge Q - Q | Spatial | -.00761755 | -.01226333 | -.00835197 | -.01434279 | -.01243328 | .00666829 |
| Ridge Q - Q | Total | .01476264 | .01374214 | .01618716 | .01526766 | .01249171 | .01771517 |
| Q - L | Size | -.01594913 | -.01840325 | -.01760585 | -.02108769 | -.01913895 | -.00539721 |
| Q - L | Spatial | .00423101 | .00484046 | .00486275 | .00578250 | -.00270642 | .00880324 |
| Q - L | Total | -.01171812 | -.01356279 | -.01274310 | -.01530519 | -.02020371 | -.00088840 |
| XGB - L | Size | -.00359685 | -.00440587 | -.00465737 | -.00593378 | -.00487383 | -.00108768 |
| XGB - L | Spatial | .01936093 | .02168272 | .02262365 | .02634156 | .00606096 | .02348839 |
| XGB - L | Total | .01576409 | .01727685 | .01796628 | .02040778 | .00497328 | .02124828 |

All 12 point-estimate signs were retained on joint NZ/CAN omission. Ten retained their sign under every single-region omission; reversals were confined to the Q-L and Ridge Q-Q spatial components. In particular, SWI omission attenuates the ridge size contrasts, while AWT omission reverses Q-L spatial and SWI omission reverses Ridge Q-Q spatial. This is not evidence of statistical significance or a test of region influence on interval width. The original reviewer concern about NZ/CAN driving inferential precision remains open pending paired bootstrap intervals with exclusions. The shared support is a proxy rather than observation identity, with selective NSW attrition. No causal interpretation or generalization beyond the benchmark.

Suggested manuscript wording: All four sample-size and four total-response point contrasts retained their signs under single-region deletion, whereas two spatial contrasts reversed sign. Joint exclusion of NZ and CAN did not reverse any of the 12 contrasts. These sensitivity estimates characterize direction, not inferential robustness; uncertainty and multiplicity require separate analysis.
