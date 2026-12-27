# Results (2026-12-26). Both rules PASSED with 20 crystals; at 10 crystals the gain on missing parts is small

Mean phase error, degrees (raw: f1-f3.txt). "Standard" = best of model map, 2mFo-DFc and free-atom rounds.
| 20 crystals | placed | standard | placed+electron | refined+electron | refined+scrambled |
|---|---|---|---|---|---|
| pred1 | 47.0 | 27.0 | 24.5 | 20.9 | 44.8 |
| 1okh | 40.9 | 30.8 | 24.0 | 21.3 | 48.5 |
| 2plh | 43.3 | 36.4 | 24.7 | 24.5 | 53.2 |
| 3szs | 48.9 | 39.6 | 25.3 | 24.6 | 52.0 |
| 1okh less 1-15 | 51.0 | 39.4 | 26.6 | 25.4 | 59.3 |
| 1okh less 16-30 | 50.6 | 39.2 | 25.9 | 26.9 | 61.4 |
| 1okh less 31-46 | 48.7 | 40.4 | 25.7 | 26.4 | 61.1 |

Density at deleted atoms: standard best 0.96, 1.03, 0.95; refined+electron 1.60, 1.49, 1.61 (perfect about 2.2).

| 10 crystals | standard | refined+electron |
|---|---|---|
| pred1 | 30.4 | 27.9 |
| 1okh | 31.6 | 28.1 |
| 2plh | 36.7 | 36.2 |
| 3szs | 39.9 | 37.2 |
| 1okh less 1-15, 16-30, 31-46 | 40.8, 40.3, 42.8 | 39.1, 39.8, 41.9 |

Limits: one protein; related models had unmatched side chains cut and standard refinement was not given them back; no automated model building (ARP/wARP, Buccaneer, Phenix not available here); electron route needs our own weights from unmerged data; sigma(F) estimated by us.
