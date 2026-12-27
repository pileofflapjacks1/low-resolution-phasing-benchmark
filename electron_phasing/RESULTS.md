# Results (24 Dec 2026, final)
Input: Zenodo 15858191, 50 raw crambin sweeps of 30 degrees; 42 indexed, 40 used. 2.0 A, 1024 reflections, random starting phases, winner = highest score.

| Run | Crystals | Best score | Scrambled best | Map correlation with 9PIS |
|---|---|---|---|---|
| My software, pre-registered halves | 20 + 20 | 5417 / 5068 | 5598 / 5081 | halves agree 0.10: FAIL |
| Authors' program, same halves | 20 + 20 | 5056 / 5617 | 4486 / 4661 | 0.09 / 0.07: not solved |
| Authors' weights, my search | 40 | 6722 | 4423 | 0.847 (mirror 0.149, scrambled 0.066) |
| My weights v1, my search | 40 | 7943 | 7844 | 0.188: not solved |
| My weights v2, my search | 40 | 6701 | 6119 | 0.840 (mirror 0.137, scrambled 0.072) |

Phase error of the 40-crystal solution (authors' weights) against 9PIS: mean 26.3 deg, median 17.5. Against the independent X-ray model 1EJG: 0.796, mean 32.6 deg.

Crystals needed (authors' weights, random subsets; amplitudes and scales from all 40, so slightly optimistic): 36 solved 1/1, 32 solved 2/2, 28 / 24 / 20 solved 0/2 each.

## Second image set (Zenodo 15849324, 31 crystals kept) and pooled test, software frozen
| Test | Agreement | Scrambled | Against 9PIS | Verdict |
|---|---|---|---|---|
| Set 1 (40) against set 2 (31), each solved alone | 0.782 (807 reflections) | 0.071 | 0.840 / 0.850 | PASS (rule written first) |
| All 71 crystals, random halves of 35 and 36 | 0.674 (912 reflections) | 0.138 | 0.755 / 0.783 | PASS (same rule as the failed 20 + 20 test) |

Set 2 alone: mean phase error 28.9 deg, median 20.2; 0.814 with X-ray 1EJG.
Set 1 phases scored on set 2 data, no structure used: +32.5 sd (mirror -19.5, scrambled -1.2).
Scrambled data can reach a higher best score than real data, so judge by the gap to the other starts and by independent agreement, not by the score itself.
