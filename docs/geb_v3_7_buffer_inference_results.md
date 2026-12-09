# GEB v3.7 — paired buffer inference

Source: successful [run 48385809420](https://github.com/ys30/Global-SDM-Model-Generalization/actions/runs/48385809420). 133 regional taxon units, 426 common-support proxy cells, 10,000 paired within-region taxon bootstrap draws, seed 20261209. Region-balanced estimates of the 200-minus-50 km difference in paired model responses. Percentile intervals are descriptive and unadjusted. Null-centered bootstrap tail probabilities are approximate, exploratory; Holm correction across 12 contrasts within each scenario, not across all eight scenarios.

| Contrast | Component | Estimate | Lower | Upper | Approximate p | Holm p |
|---|---|---:|---:|---:|---:|---:|
| Ridge L-L | Size | .01043857 | .00293328 | .01828770 | .00879912 | .07919208 |
| Ridge L-L | Spatial | .01656428 | -.00180012 | .03453614 | .07699230 | .53894611 |
| Ridge L-L | Total | .02700285 | .00751997 | .04552603 | .00549945 | .05499450 |
| Ridge Q-Q | Size | .02238019 | .01201300 | .03265839 | .00009999 | .00119988 |
| Ridge Q-Q | Spatial | -.00761755 | -.03204967 | .01677797 | .54324568 | 1 |
| Ridge Q-Q | Total | .01476264 | -.00887970 | .03812082 | .21827817 | .95890411 |
| Q-L | Size | -.01594913 | -.02605101 | -.00589181 | .00209979 | .02309769 |
| Q-L | Spatial | .00423101 | -.01514967 | .02313473 | .67293271 | 1 |
| Q-L | Total | -.01171812 | -.02953303 | .00592149 | .19178082 | .95890411 |
| XGB-L | Size | -.00359685 | -.01632602 | .00887842 | .58254175 | 1 |
| XGB-L | Spatial | .01936093 | -.00120379 | .03975023 | .06469353 | .51754825 |
| XGB-L | Total | .01576409 | -.00439715 | .03537568 | .12318768 | .73912609 |

Four of 12 descriptive intervals exclude zero; only two approximate Holm-adjusted p values <=.05, both size components. Ridge Q-Q size passes under every single-region omission except SWI and under joint NZ/CAN omission (adjusted p=.00239976); Q-L size also fails under SWI omission and narrowly fails joint NZ/CAN omission (p=.05279472). Under SWI omission only Ridge L-L total passes Holm. These are not confirmatory tests or evidence of region-independent effects. The minimum Monte Carlo p is 1/10001, so the smallest adjusted value should be interpreted at the resolution of the resampling procedure.

Suggested Results: In the common-support proxy population, increasing the buffer distance from 50 to 200 km was associated with a more favorable sample-size response of ridge quadratic relative to unpenalized quadratic (difference .02238, descriptive 95% interval .01201 to .03266) and a less favorable response of unpenalized quadratic relative to linear (-.01595, -.02605 to -.00589). Both remained supported by exploratory Holm-adjusted centered-bootstrap probabilities in the six-region analysis. No spatial-only contrast passed this adjustment. The ridge quadratic size contrast retained support after joint exclusion of NZ and CAN, whereas both size contrasts lost adjusted support on omission of SWI. Thus the direction of size responses was stable but inferential evidence depended on regional composition.

Limitations: shared observations and training overlap are not modeled by the taxon bootstrap; common support is a count/AUC proxy, selective NSW attrition, post hoc contrast family, six fixed regions, no causal distance or sample-size interpretation. No manuscript edit or confirmatory inference claimed. Next: update Figure 4 and SI with intervals and omission sensitivity; retrieve exact v3.6 submission source and O3 contrast inputs before final manuscript integration.
